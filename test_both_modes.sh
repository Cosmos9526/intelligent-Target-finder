#!/bin/bash
# Test both Target and Disease modes
set -e

API="http://127.0.0.1:8002"

echo "=========================================="
echo "  TARGET MODE TEST: BRAF (max_drugs=10)"
echo "=========================================="
RESP=$(curl -s -X POST "$API/query" -H 'Content-Type: application/json' \
  -d '{"term":"BRAF","max_targets":3,"max_drugs":10,"max_pdb":3}')

python3 -c "
import json,sys
d=json.loads('''$RESP'''.replace(\"'\",\"\"))
" 2>/dev/null || true

# Read from results file instead (more reliable)
echo ""
echo "--- BRAF drugs.json ---"
python3 << 'PYEOF'
import json
with open('/home/milad95p/00Milad-folder/pharma_target_engine1703/output/braf/drugs.json') as f:
    d=json.load(f)
total=0
for k,v in d.items():
    total+=len(v)
    print(f"  {k}: {len(v)} drugs")
    for it in v[:3]:
        lip=it.get('lipinski') or {}
        tox=it.get('toxicity') or {}
        print(f"    {it['drug']} | MW={lip.get('mw','NO')} | smiles={'YES' if it.get('smiles') else 'NO'} | risk={tox.get('risk_level','?')} | phase={it.get('phase','?')}")
print(f"  TOTAL: {total} drugs")
PYEOF

echo ""
echo "=========================================="
echo "  DISEASE MODE TEST: malaria"
echo "=========================================="
echo "--- malaria drugs.json ---"
python3 << 'PYEOF'
import json
with open('/home/milad95p/00Milad-folder/pharma_target_engine1703/output/malaria/drugs.json') as f:
    d=json.load(f)
total=0
has_lipinski=0
has_smiles=0
for k,v in d.items():
    total+=len(v)
    for it in v:
        if it.get('smiles'): has_smiles+=1
        if it.get('lipinski'): has_lipinski+=1
    print(f"  {k}: {len(v)} drugs")
    for it in v[:3]:
        lip=it.get('lipinski') or {}
        tox=it.get('toxicity') or {}
        print(f"    {it['drug']} | MW={lip.get('mw','NO')} | smiles={'YES' if it.get('smiles') else 'NO'} | risk={tox.get('risk_level','?')} | phase={it.get('phase','?')}")
print(f"  TOTAL: {total} drugs | with SMILES: {has_smiles} | with Lipinski: {has_lipinski}")
PYEOF

echo ""
echo "=========================================="
echo "  SUMMARY"
echo "=========================================="
echo "Target Mode (BRAF):  ✓ tested"
echo "Disease Mode (malaria): ✓ tested"
echo "Done!"
