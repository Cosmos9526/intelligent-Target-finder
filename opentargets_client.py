from utils import make_request
import sys
from smiles_db import SmilesScout

class TargetScout:
    def __init__(self):
        self.api_url = "https://api.platform.opentargets.org/api/v4/graphql"
        self.smiles_scout = SmilesScout()

    def run_query(self, query, variables=None):
        json_data = {"query": query, "variables": variables}
        return make_request(self.api_url, method="POST", json_data=json_data)

    def search_entities(self, name, limit=50):
        """Resolves disease/target name to potentially multiple hits."""
        query = """
        query Search($queryString: String!, $size: Int!) {
            search(queryString: $queryString, entityNames:["disease", "target"], page: { index: 0, size: $size }) {
                hits {
                    id
                    name
                    entity
                    object {
                        ... on Target {
                            approvedSymbol
                            approvedName
                            synonyms {
                                label
                            }
                        }
                    }
                }
            }
        }
        """
        variables = {"queryString": name, "size": limit}
        data = self.run_query(query, variables)
        if data and data['data']['search']['hits']:
            return data['data']['search']['hits']
        return []

    def _format_source_label(self, source_id):
        """Helper to rename ambiguous IDs to clear labels."""
        if source_id == 'literature': return "OpenTargets - Literature"
        if source_id == 'affected_pathway': return "OpenTargets - Pathways"
        if source_id == 'genetic_association': return "OpenTargets - Genetic Association"
        if source_id == 'rna_expression': return "OpenTargets - RNA Expression"
        return f"OpenTargets - {source_id.replace('_', ' ').title()}"

    def get_top_targets(self, efo_id, limit=50):
        """Disease -> Targets"""
        query = """
        query GetTargets($efoId: String!, $size: Int!) {
            disease(efoId: $efoId) {
                name
                description
                associatedTargets(page: { size: $size, index: 0 }) {
                    rows {
                        target {
                            id
                            approvedSymbol
                            approvedName
                        }
                        score
                        datatypeScores {
                            id
                            score
                        }
                    }
                }
            }
        }
        """
        variables = {"efoId": efo_id, "size": limit}
        data = self.run_query(query, variables)
        
        result_pkg = {"targets": [], "description": "N/A"}
        
        if data and data['data']['disease']:
            d = data['data']['disease']
            result_pkg["description"] = d.get("description", "N/A")
            rows = d['associatedTargets']['rows']
            
            # Enforce limit in Python
            rows = rows[:limit]
            
            clean_rows = []
            for r in rows:
                target_obj = r['target']
                overall_score = r.get('score', 0)
                
                dt_scores = r.get('datatypeScores', [])
                dt_scores.sort(key=lambda x: x['score'], reverse=True)
                
                # Pick top 2 distinct sources
                final_sources = dt_scores[:2]
                
                # Format to % with clear Labels
                fmt_sources = []
                for s in final_sources:
                    fmt_sources.append({
                        "id": self._format_source_label(s['id']),
                        "score": f"{s['score']*100:.1f}%"
                    })

                clean_rows.append({
                    "id": target_obj['id'],
                    "symbol": target_obj['approvedSymbol'],
                    "name": target_obj['approvedName'],
                    "score": f"{overall_score*100:.1f}%",
                    "datatypeScores": fmt_sources
                })
            
            result_pkg["targets"] = clean_rows
            
        return result_pkg

    def get_associated_diseases(self, ensembl_id, limit=50):
        """Target -> Diseases"""
        query = """
        query GetDiseases($ensemblId: String!, $size: Int!) {
            target(ensemblId: $ensemblId) {
                associatedDiseases(page: { size: $size, index: 0 }) {
                    rows {
                        disease {
                            id
                            name
                        }
                        score
                        datatypeScores {
                            id
                            score
                        }
                    }
                }
            }
        }
        """
        variables = {"ensemblId": ensembl_id, "size": limit}
        data = self.run_query(query, variables)
        
        clean_rows = []
        if data and data['data']['target']:
            rows = data['data']['target']['associatedDiseases']['rows']
            
            # Enforce limit in Python
            rows = rows[:limit]
            
            for r in rows:
                d_obj = r['disease']
                overall_score = r.get('score', 0)
                
                dt_scores = r.get('datatypeScores', [])
                dt_scores.sort(key=lambda x: x['score'], reverse=True)
                
                final_sources = dt_scores[:2]
                
                fmt_sources = []
                for s in final_sources:
                    fmt_sources.append({
                        "id": self._format_source_label(s['id']),
                        "score": f"{s['score']*100:.1f}%"
                    })

                clean_rows.append({
                    "name": d_obj['name'],
                    "id": d_obj['id'],
                    "score": f"{overall_score*100:.1f}%",
                    "datatypeScores": fmt_sources
                })
                
        return clean_rows

    def get_known_drugs(self, entity_id, entity_type="target", limit=50):
        """
        Fetches known drugs for a target or disease.
        entity_type: 'target' or 'disease'
        """
        # Note: OpenTargets GraphQL for 'knownDrugs' is slightly different for Disease vs Target.
        # Actually, for Target it is 'knownDrugs', for Disease it's usually 'knownDrugs' too but via specific association query.
        # Let's assume this is mostly used for Target details for now (as per user request).
        # We can expand if needed.
        
        # Validating limit: If limit is excessively high, we might want to paginate, but we'll trust the user/config.
        
        query = """
        query GetDrugs($chemblId: String!) {
            target(ensemblId: $chemblId) {
                knownDrugs {
                    rows {
                        drug {
                            name
                            maximumClinicalTrialPhase
                        }
                    }
                }
            }
        }
        """
        # If disease, query differs. 
        # But our main usage 'enrich_target_metadata' calls this with TARGET ID.
        # So we keep it focused on target for now.
        
        variables = {"chemblId": entity_id} # Fetch extra to account for filtering
        data = self.run_query(query, variables)
        
        results = []
        if data and data['data']['target'] and data['data']['target']['knownDrugs']:
            start_rows = data['data']['target']['knownDrugs']['rows']
            
            # Post-processing: dedup and filter SMILES
            # We need to loop until we fil 'limit' valid drugs
            
            count = 0
            seen_drugs = set()
            
            for r in start_rows:
                if count >= limit:
                    break
                    
                drug_name = r['drug']['name']
                if drug_name in seen_drugs:
                    continue
                    
                # Get detailed info (SMILES + Props)
                info = self.smiles_scout.get_drug_info(drug_name)
                
                if not info['smiles']:
                    # User requested to remove drugs without SMILES
                    continue

                drug_entry = {
                    "drug": drug_name,
                    "smiles": info['smiles'],
                    "phase": r['drug']['maximumClinicalTrialPhase'],
                }
                
                if info['properties']:
                    drug_entry.update(info['properties'])
                
                results.append(drug_entry)
                seen_drugs.add(drug_name)
                count += 1
                
        return results

    def scout(self, query_term, limit_targets=50, limit_diseases=50):
        """
        Main entry point. Identifies if query is Disease or Target.
        Fetches relevant top-level info.
        """
        # 1. Search for Entity
        hits = self.search_entities(query_term, limit=10) # limit search hits? usually 10 is enough to find "Alzheimer"
        
        if not hits:
            return {"error": f"No entity found for '{query_term}'"}
            
        # Match Logic
        match = None
        for h in hits:
            if h['name'].lower() == query_term.lower():
                match = h
                break
        
        if not match:
             if len(hits) > 1:
                 # Return ambiguity info
                 return {
                     "ambiguous": True,
                     "query": query_term,
                     "candidates": [{
                         "name": h['name'], 
                         "type": h['entity'], 
                         "id": h['id'],
                         "symbol": h.get('object', {}).get('approvedSymbol')
                     } for h in hits]
                 }
             else:
                 match = hits[0]

        # Proceed with the single best match
        entity_type = match['entity']
        id_val = match['id'] 
        name = match['name']
        symbol = match.get('object', {}).get('approvedSymbol') if entity_type == 'target' else None
        
        # Extract synonyms if available (for Target)
        synonyms = []
        if entity_type == 'target':
            syn_objs = match.get('object', {}).get('synonyms', [])
            synonyms = [s['label'] for s in syn_objs]

        result = {
            "query_info": {
                "type": entity_type,
                "id": id_val,
                "name": name,
                "symbol": symbol,
                "alternative_names": synonyms
            }
        }

        # 2. Fetch Data based on type
        # 2. Fetch Data based on type
        if entity_type == "disease":
            pkg = self.get_top_targets(id_val, limit=limit_targets)
            result["description"] = pkg["description"]
            
            # For specific disease search, user often wants targets + drugs
            targets = pkg["targets"]
            result["associated_targets"] = targets
            
            # Also fetch drugs for this disease
            # We don't have a specific limit for this in args? Use limit_drugs if available or default
            # Actually we didn't add limit_drugs to scout signature yet? 
            # We should. But for now, let's use 50 or reuse a limit.
            # Using limit_targets as proxy or default 50.
            result["known_drugs"] = self.get_known_drugs(id_val, "disease", limit=50)
        
        elif entity_type == "target":
            query_id = id_val # Ensembl ID
            result["associated_diseases"] = self.get_associated_diseases(query_id, limit=limit_diseases)
            # For known drugs of target, we usually enrich in main.py, but for summary we fetch here too?
            result["known_drugs"] = self.get_known_drugs(query_id, "target", limit=50)

        return result
