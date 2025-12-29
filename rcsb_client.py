import requests
import json
import time
from utils import make_request

class StructureScout:
    def __init__(self):
        self.uniprot_api = "https://rest.uniprot.org/uniprotkb/search"
        self.rcsb_search_api = "https://search.rcsb.org/rcsbsearch/v2/query"
        self.alphafold_template = "https://alphafold.ebi.ac.uk/entry/{}"

    def get_uniprot_id(self, gene_name):
        """
        Resolves a gene name to a primary UniProt ID (human preference).
        """
        # Query for Human first, sort by score
        query = f"gene_exact:{gene_name} AND organism_id:9606 AND reviewed:true"
        params = {
            "query": query,
            "fields": "accession,id",
            "format": "json",
            "size": 1
        }
        data = make_request(self.uniprot_api, params=params)
        
        if data and data['results']:
            return data['results'][0]['primaryAccession']
        
        # Fallback: Try without strict organism if human not found
        params["query"] = f"gene_exact:{gene_name} AND reviewed:true"
        data = make_request(self.uniprot_api, params=params)
        if data and data['results']:
            return data['results'][0]['primaryAccession']
            
        print(f"Warning: No UniProt ID found for gene {gene_name}")
        return None

    def get_uniprot_sequence(self, uniprot_id):
        """Fetches the canonical sequence from UniProt."""
        url = f"https://rest.uniprot.org/uniprotkb/{uniprot_id}?fields=sequence"
        data = make_request(url)
        if data and "sequence" in data:
            return data["sequence"]["value"]
        return None

    def get_pdb_sequence(self, pdb_id, entity_id):
        """
        Fetches the sequence for a specific polymer entity (e.g. 5FN5 entity 2).
        """
        try:
            url = f"https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb_id}/{entity_id}"
            data = make_request(url)
            if data and "entity_poly" in data:
                 return data["entity_poly"]["pdbx_seq_one_letter_code"]
        except:
            pass
        return None

    def get_pdbs_from_uniprot(self, uniprot_id):
        """
        Queries RCSB PDB for specific CHAINS linked to this UniProt ID.
        Returns list of tuples: [(pdb_id, entity_id), ...]
        """
        if not uniprot_id:
            return []

        # RCSB Search Query JSON
        query = {
            "query": {
                "type": "terminal",
                "service": "text",
                "parameters": {
                    "attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
                    "operator": "exact_match",
                    "value": uniprot_id
                }
            },
            "return_type": "polymer_entity", # Returns unique entity IDs
            "request_options": {
                "return_all_hits": True
            }
        }

        data = make_request(self.rcsb_search_api, method="POST", json_data=query)
        # Results look like "1ABC_1" (PDBID_EntityID)
        hits = []
        if data and "result_set" in data:
            for res in data["result_set"]:
                identifier = res['identifier'] # e.g. "4UIS_1"
                if '_' in identifier:
                    parts = identifier.split('_')
                    hits.append((parts[0], parts[1]))
        return hits

    def get_structure_info(self, pdb_entries):
        """
        Fetches summary info for a list of PDB Entry IDs.
        """
        if not pdb_entries:
            return []
        
        # Batch GraphQL Query
        # We need "rcsb_id" (ID), "struct.title" (Title), "exptl.method" (Method), 
        # "rcsb_entry_info.resolution_combined" (Resolution)
        
        print(f"[*] Batch fetching info for {len(pdb_entries)} PDBs via GraphQL...", end=" ", flush=True)
        
        # Join IDs for query, e.g. ["1ABC","2DEF"]
        ids_json = json.dumps(pdb_entries)
        
        query = """
        query GetStructures($ids: [String!]!) {
          entries(entry_ids: $ids) {
            rcsb_id
            struct {
              title
            }
            exptl {
              method
            }
            rcsb_entry_info {
              resolution_combined
            }
          }
        }
        """
        
        # RCSB GraphQL Endpoint
        gql_url = "https://data.rcsb.org/graphql"
        
        try:
            data = make_request(gql_url, method="POST", json_data={"query": query, "variables": {"ids": pdb_entries}})
            
            results = []
            if data and 'data' in data and 'entries' in data['data']:
                for entry in data['data']['entries']:
                    if not entry: continue
                    
                    pid = entry['rcsb_id']
                    title = entry.get('struct', {}).get('title', "N/A")
                    
                    methods = entry.get('exptl', [])
                    method = methods[0]['method'] if methods else "N/A"
                    
                    resolution = -1
                    res_info = entry.get('rcsb_entry_info', {})
                    if res_info and res_info.get('resolution_combined'):
                         resolution = res_info['resolution_combined'][0]
                    
                    results.append({
                        "id": pid,
                        "title": title,
                        "method": method,
                        "resolution": resolution
                    })
            print("Done.")
            return results
            
        except Exception as e:
            print(f"Error in batch GraphQL: {e}")
            return []

    def scout(self, gene_name, limit=50):
        print(f"[*] Resolving Gene '{gene_name}' to UniProt...")
        uniprot = self.get_uniprot_id(gene_name)
        if not uniprot:
            return {"error": f"Could not resolve gene '{gene_name}' to UniProt ID"}

        print(f"[*] Found UniProt ID: {uniprot}")
        print(f"[*] Searching RCSB PDB for structures...")
        
        # Get list of (pdb_id, entity_id) tuples
        entity_hits = self.get_pdbs_from_uniprot(uniprot)
        
        # 1. Select Candidates (Top N * 3 for variety)
        # Strategy: Fetch more than needed, inspect sequences, sort by length (coverage) and resolution, then pick best.
        pool_limit = limit * 3
        
        selected_pdbs = [] # List of pdb_id
        selected_map = {}  # pdb_id -> entity_id (first occurrence)
        
        for pid, eid in entity_hits:
            if pid not in selected_map:
                selected_map[pid] = eid
                selected_pdbs.append(pid)
                if len(selected_pdbs) >= pool_limit:
                    break
        
        print(f"[*] Fetched {len(selected_pdbs)} candidate structures (Pool Limit {pool_limit}). sorting by quality...")

        # 2. Fetch Structure Summary & Sequences for POOL
        # Note: This increases API calls but ensures quality.
        # We fetch info first.
        pool_details = self.get_structure_info(selected_pdbs)
        
        # We also need sequences to determine length
        pool_sequences = {}
        for pid in selected_pdbs:
            eid = selected_map[pid]
            # time.sleep(0.01) # Small delay
            seq = self.get_pdb_sequence(pid, eid)
            if seq and "(UNK)" not in seq:
                pool_sequences[pid] = seq
        
        # 3. Smart Sort
        # Scoring function: Tuple (Sequence Length Descending, Resolution Ascending/None last)
        def quality_score(pdb_entry):
            pid = pdb_entry['id']
            seq = pool_sequences.get(pid, "")
            seq_len = len(seq)
            
            res = pdb_entry.get('resolution')
            # Handle resolution: None/-1 -> High number (worst)
            if res is None or res <= 0:
                res_val = 999.0
            else:
                res_val = float(res)
                
            # Tuples are compared element by element.
            # We want Max Length, then Min Resolution.
            # So (-Length, Resolution) will sort Ascending to give us what we want?
            # No, sort key should make "Best" come first? 
            # If we limit to top N, we want Best at index 0.
            # Python sort is stable.
            # Let's sort list in place.
            # Primary: Length (Descending) -> -Length
            # Secondary: Resolution (Ascending) -> res_val
            return (-seq_len, res_val)

        # Sort the details list based on the score
        pool_details.sort(key=quality_score)
        
        # 4. Final Selection (Top Limit)
        final_details = pool_details[:limit]
        final_pdb_ids = [entry['id'] for entry in final_details]
        
        print(f"[*] Selected top {len(final_details)} structures after analyzing {len(selected_pdbs)} candidates.")

        # 5. Build Final Sequence Dict
        # Only include sequences for the selected ones
        final_sequences = {}
        uniprot_seq = self.get_uniprot_sequence(uniprot)
        if uniprot_seq:
            final_sequences["uniprot"] = uniprot_seq
            
        final_sequences["pdb"] = {}
        for pid in final_pdb_ids:
            if pid in pool_sequences:
                final_sequences["pdb"][pid] = pool_sequences[pid]
            
        alphafold_url = self.alphafold_template.format(uniprot)

        return {
            "type": "target",
            "symbol": gene_name,
            "gene": gene_name,
            "uniprot_id": uniprot,
            "pdb_count": len(set(p[0] for p in entity_hits)), # Total count available
            "structures": final_details, # The sorted best ones
            "sequences": final_sequences,          # Matching sequences
            "alphafold_url": alphafold_url
        }
