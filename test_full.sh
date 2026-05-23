#!/bin/bash
# Full integration test: new target + new disease + verify all params
set -e

API="http://127.0.0.1:8002"
OUT="/home/milad95p/00Milad-folder/pharma_target_engine1703/output"

echo "🧬 [1/3] Running TARGET query: TP53 (max_drugs=5)..."
curl -s -X POST "$API/query" -H 'Content-Type: application/json' \
  -d '{"term":"TP53","max_targets":3,"max_drugs":5,"max_pdb":2}' > /dev/null 2>&1

echo "🦠 [2/3] Running DISEASE query: diabetes (max_drugs=5)..."
curl -s -X POST "$API/query" -H 'Content-Type: application/json' \
  -d '{"term":"diabetes","max_targets":3,"max_drugs":5,"max_pdb":2}' > /dev/null 2>&1

echo "📊 [3/3] Analyzing results..."
python3 << 'PYEOF'
import json, os

BASE = "/home/milad95p/00Milad-folder/pharma_target_engine1703/output"
FIELDS = ["drug","drug_type","category","smiles","phase","description","source","lipinski","admet","toxicity"]
LIP_FIELDS = ["mw","logp","hbd","hba","lipinski_violations","pass_lipinski"]
ADMET_FIELDS = ["tpsa","gi_absorption","bbb_permeant","num_rotatable_bonds","drug_score"]
TOX_FIELDS = ["pains_alerts","brenk_alerts","herg_risk","ames_risk","risk_level"]

for name in ["tp53", "diabetes"]:
    path = f"{BASE}/{name}/drugs.json"
    if not os.path.exists(path):
        print(f"\n❌ {name}: NO drugs.json found!")
        continue
    d = json.load(open(path))
    total = sum(len(v) for v in d.values())
    print(f"\n{'='*50}")
    print(f"  {name.upper()} — {total} drugs")
    print(f"{'='*50}")
    for cat, items in d.items():
        print(f"  [{cat}] {len(items)} drugs")
    
    # Check completeness of first small molecule with SMILES
    sm = d.get("small_molecules", [])
    found_complete = None
    for drug in sm:
        if drug.get("smiles") and drug.get("lipinski"):
            found_complete = drug
            break
    
    if found_complete:
        dr = found_complete
        lip = dr.get("lipinski", {})
        adm = dr.get("admet", {})
        tox = dr.get("toxicity", {})
        print(f"\n  🔬 Sample drug: {dr['drug']}")
        print(f"     phase={dr.get('phase')} | type={dr.get('drug_type')} | cat={dr.get('category')}")
        print(f"     SMILES: {'✅' if dr.get('smiles') else '❌'} ({dr.get('source','')})")
        print(f"     Lipinski: MW={lip.get('mw')} LogP={lip.get('logp')} HBD={lip.get('hbd')} HBA={lip.get('hba')} pass={lip.get('pass_lipinski')}")
        print(f"     ADMET: GI={adm.get('gi_absorption')} BBB={adm.get('bbb_permeant')} TPSA={adm.get('tpsa')} score={adm.get('drug_score')}")
        print(f"     Toxicity: risk={tox.get('risk_level')} PAINS={tox.get('pains_alerts')} hERG={tox.get('herg_risk')} AMES={tox.get('ames_risk')}")
        
        # Verify all fields present
        missing = [f for f in FIELDS if f not in dr]
        lip_missing = [f for f in LIP_FIELDS if f not in lip] if lip else LIP_FIELDS
        adm_missing = [f for f in ADMET_FIELDS if f not in adm] if adm else ADMET_FIELDS
        tox_missing = [f for f in TOX_FIELDS if f not in tox] if tox else TOX_FIELDS
        
        if missing or lip_missing or adm_missing or tox_missing:
            print(f"     ⚠️  Missing: drug={missing} lip={lip_missing} admet={adm_missing} tox={tox_missing}")
        else:
            print(f"     ✅ ALL FIELDS PRESENT!")
    else:
        print(f"  ⚠️  No complete small molecule found")

print(f"\n{'='*50}")
print("  DONE ✅")
print(f"{'='*50}")
PYEOF
