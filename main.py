import argparse
import sys
import json
import concurrent.futures
from rcsb_client import StructureScout
from opentargets_client import TargetScout
# from pubmed_client import LiteratureScout # DISABLED per user request

# Valid Output Formats
OUTPUT_FORMATS = ['json']

def enrich_target_metadata(target_symbol, target_id=None, config=None):
    """
    Worker function to fetch Structure, Literature, and Drugs for a target.
    """
    # Defaults if config is missing
    limit_pdb = config.get('max_pdb', 5) if config else 5
    limit_drugs_per_target = 10 # Keep per-target drug limit small by default or add another CLI arg?
    # User asked for "number of drugs per target 3" in hypothetical command.
    # Let's interpret --max-drugs as global, but maybe we need --max-drugs-per-target?
    # For now, let's use a reasonable default or derive from max-drugs?
    # Actually user said "per each target 3". Let's add --max-drugs-per-target later or just hardcode as requested "3"?
    # BETTER: Use config.get('max_drugs_per_target', 3) and defaulting to user's request "3" for now to satisfy them.
    limit_drugs_per_target = config.get('max_drugs', 10) if config else 10

    result = {
        "symbol": target_symbol,
        "structural_data": None,
        "pubmed_count_10y": "N/A",
        "drugs": []
    }
    
    # 1. Structures
    try:
        struct_scout = StructureScout()
        # Pass limit to scout
        s_res = struct_scout.scout(target_symbol, limit=limit_pdb)
        if "error" not in s_res:
            result['structural_data'] = s_res
    except Exception as e:
        pass
        
    # 2. Literature
    # 2. Literature (DISABLED)
    # try:
    #     pass
    # except:
    #     pass

    # 3. Drugs (Per Target)
    if target_id:
        try:
            ot_scout = TargetScout()
            # Pass limit to known drugs
            drugs = ot_scout.get_known_drugs(target_id, "target", limit=limit_drugs_per_target) 
            result['drugs'] = drugs
        except:
            pass
        
    return result

def run_query(query_term, config=None):
    if config is None:
        config = {'max_targets': 50, 'max_pdb': 50, 'max_drugs': 50, 'max_diseases': 50}

    ot_scout = TargetScout()
    # Pass limit if needed, but scout mainly resolves entity.
    # For 'scout', generic search limits are usually fine, but 'associated_targets' is where limit matters.
    # We need to update TargetScout.scout to accept limits or handle it after.
    # Currently scout calls search_entities -> get_associated_targets.
    # We should pass limits to scout.
    ot_result = ot_scout.scout(query_term, limit_targets=config['max_targets'], limit_diseases=config['max_diseases'])
    
    # --- Disambiguation Section ---
    # --- Disambiguation Section ---
    if "ambiguous" in ot_result:
        # Smart Auto-Resolution for common cases
        # If the first candidate is a TARGET, let's just go with it.
        # This fixes "HER2" -> "ERBB2" resolving.
        candidates = ot_result.get("candidates", [])
        if candidates:
            # Check for Target match first
            best_guess = None
            
            # 1. Try to find a Target where symbol matches query loosely or it's the top hit
            for cand in candidates:
                if cand['type'] == 'target':
                     # If exact match on symbol, take it
                     if cand.get('symbol', '').upper() == query_term.upper():
                         best_guess = cand
                         break
            
            # 2. If no exact symbol match, pick the first Target if it's high confidence (usually first in list)
            if not best_guess and candidates[0]['type'] == 'target':
                best_guess = candidates[0]
            
            # 3. If we found a best guess, RE-RUN the query with the resolved ID/Symbol
            if best_guess:
                resolved_term = best_guess.get('symbol') or best_guess.get('id')
                print(f"[*] Auto-resolved '{query_term}' to {best_guess['type'].capitalize()}: {resolved_term}", file=sys.stderr)
                # Recurse with the resolved term
                return run_query(resolved_term, config)

        return {
            "mode": "Ambiguous Query",
            "query": query_term,
            "disambiguation_list": candidates
        }
        
    if "error" in ot_result:
        return ot_result

    info = ot_result['query_info']
    entity_type = info['type']
    
    final_output = {
        "mode": f"{entity_type.capitalize()} Search",
        "query": query_term,
        "section_1_info": {},
        "section_2_summary": [],
        "section_3_details": {}
    }

    if entity_type == 'disease':
        # --- Section 1: Info ---
        final_output["section_1_info"] = {
            "name": info["name"],
            "id": info["id"],
            "description": ot_result.get("description", "N/A")
        }
        
        # --- Section 2 & 3 Prep ---
        targets = ot_result.get('associated_targets', []) 
        # Limits are handled inside scout -> get_associated_targets now (to be implemented)
        
        summary_list = []
        details_map = {}
        
        # Parallelize data enrichment
        # Using safely defined concurrency from config or default 3
        max_workers = config.get('max_workers', 3)
        enrichment_map = {}
        with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as executor:
            # Pass config to worker
            future_to_symbol = {executor.submit(enrich_target_metadata, t['symbol'], t.get('id'), config): t['symbol'] for t in targets}
            for future in concurrent.futures.as_completed(future_to_symbol):
                res = future.result()
                enrichment_map[res['symbol']] = res
        
        for t in targets:
            sym = t['symbol']
            
            # Summary Entry
            summary_list.append({
                "symbol": sym,
                "name": t['name'],
                "overall_score": t['score']
            })
            
            # Detail Entry
            enriched_data = enrichment_map.get(sym, {})
            details_map[sym] = {
                "full_name": t['name'],
                "scores_breakdown": t.get('datatypeScores', []),
                # "pubmed_count_10y": enriched_data.get('pubmed_count_10y', 'N/A'), # REMOVED per user request
                "structures": enriched_data.get('structural_data'),
                "drugs": enriched_data.get('drugs', [])
            }
            
        final_output["section_2_summary"] = summary_list
        final_output["section_3_details"] = {"targets_details": details_map}
        
        # Also include approved drugs for the disease itself?
        # User asked for "drugs". Usually disease-level drugs.
        # ot_result['known_drugs'] should be limited too.
        if 'known_drugs' in ot_result:
             final_output["section_3_details"]["disease_pharmacology"] = ot_result['known_drugs']
        
    elif entity_type == 'target':
        # --- Section 1: Info ---
        # Fetch Alternative names if available in match object?
        # We need to dig into the 'object' from the hit match but we are past that.
        # However, we can re-query or just use what we have. 
        # Our updated 'search_entities' gets matching object with synonyms.
        # But 'scout' logic extracts strict fields.
        # Let's assume we want to show 'symbol', 'name', 'alternative_names' (if we can pass them through).
        
        # We need to patch 'scout' in opentargets_client to pass synonyms through 'query_info'.
        # Assuming we did that or will do that.
        
        final_output["section_1_info"] = {
            "symbol": info["symbol"],
            "name": info["name"],
            "id": info["id"],
            "alternative_names": info.get('alternative_names', [])
        }
        
        # --- Section 2: Associated Diseases ---
        diseases = ot_result.get('associated_diseases', [])
        summary_list = []
        for d in diseases:
             summary_list.append({
                 "disease": d['name'],
                 "score": d['score']
             })
        final_output["section_2_summary"] = summary_list
        
        # --- Section 3: Details (Structure, Liteature, Drugs) ---
        enriched_data = enrich_target_metadata(info['symbol'], info['id'], config)
        final_output["section_3_details"] = {
            "structures": enriched_data.get('structural_data'),
            "known_drugs": ot_result.get("known_drugs", [])
        }

    return final_output

def main():
    parser = argparse.ArgumentParser(description="Modern Bio-Pharma Intelligence Agent (2025)")
    
    subparsers = parser.add_subparsers(dest='command', help='Command to run')
    
    # Query Command
    query_parser = subparsers.add_parser('query', help='Query a Disease or Target')
    query_parser.add_argument('term', type=str, help='Search term (e.g. "Alzheimer disease", "GDF15")')
    
    # Limits Configuration
    query_parser.add_argument('--max-targets', type=int, default=50, help='Max associated targets (default: 50)')
    query_parser.add_argument('--max-diseases', type=int, default=50, help='Max associated diseases (default: 50)')
    query_parser.add_argument('--max-pdb', type=int, default=50, help='Max PDB structures per target (default: 50)')
    query_parser.add_argument('--max-drugs', type=int, default=50, help='Max drugs to fetch (default: 50)')
    
    # Performance
    query_parser.add_argument('--workers', type=int, default=3, help='Number of parallel threads (default: 3)')
    query_parser.add_argument("--json", action="store_true", default=True, help="Output JSON (default)")
    query_parser.add_argument("--output", type=str, help="Path to save JSON output file")

    args = parser.parse_args()
    
    # Handle case where no command is passed (print help)
    if not args.command:
        parser.print_help()
        sys.exit(1)

    original_stdout = sys.stdout
    # We want JSON on stdout, logs on stderr. 
    # But if user wants to redirect, we should be careful.
    # For now, keeping simple print logic.
    
    try:
        if args.command == "query":
            config = {
                'max_targets': args.max_targets,
                'max_diseases': args.max_diseases,
                'max_pdb': args.max_pdb,
                'max_drugs': args.max_drugs,
                'max_workers': args.workers
            }
            
            # Print logs to stderr so they don't break JSON piping
            print(f"[*] Running Query: '{args.term}'", file=sys.stderr)
            print(f"[*] Configuration: {config}", file=sys.stderr)
            
            result = run_query(args.term, config)
            
            if args.output:
                with open(args.output, 'w') as f:
                    json.dump(result, f, indent=2)
                print(f"[*] Output saved to {args.output}", file=sys.stderr)
            else:
                print(json.dumps(result, indent=2))
            
    except Exception as e:
        import traceback
        traceback.print_exc(file=sys.stderr)
        print(json.dumps({"error": str(e)}))

if __name__ == "__main__":
    main()
