#!/bin/bash
set -e
echo "📦 Copying & rebuilding..."
cp /home/milad95p/00Milad-folder/pharma_target_engine1703/biopharma_intelligence.py \
   /home/milad95p/00Milad-folder/clicktromics_platform/backend/services/target_engine/biopharma_intelligence.py
cd /home/milad95p/00Milad-folder/clicktromics_platform/backend/services/target_engine
docker rm -f target-engine > /dev/null 2>&1
docker build -t pharma-target-engine . > /dev/null 2>&1
docker run -d --name target-engine -p 8002:8002 \
  -v /home/milad95p/00Milad-folder/pharma_target_engine1703/output:/app/output \
  pharma-target-engine > /dev/null 2>&1
sleep 2
echo "✅ Rebuilt! Testing covid19..."
docker exec target-engine python3 -c "
import traceback
from biopharma_intelligence import BiopharmaEngine
e = BiopharmaEngine()
try:
    r = e.query('covid19', max_targets=1, max_drugs=3, max_pdb=1)
    print('SUCCESS mode=', r.get('mode'))
    det = r.get('section_3_details', {})
    drugs = det.get('known_drugs', [])
    print(f'Drugs: {len(drugs)}')
    for d in drugs[:3]:
        lip = (d.get('lipinski') or {})
        print(f'  {d[\"drug\"]} MW={lip.get(\"mw\",\"?\")} phase={d.get(\"phase\")}')
except Exception as ex:
    traceback.print_exc()
" 2>&1
echo "DONE"
