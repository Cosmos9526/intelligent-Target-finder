#!/bin/bash
docker exec target-engine python3 -c "
import traceback
from biopharma_intelligence import BiopharmaEngine
e = BiopharmaEngine()
try:
    r = e.query('covid19', max_targets=1, max_drugs=3, max_pdb=1)
    print('SUCCESS mode=', r.get('mode'))
except Exception as ex:
    traceback.print_exc()
" 2>&1 | tail -30 > /home/milad95p/00Milad-folder/pharma_target_engine1703/covid_test_output.txt 2>&1
echo "DONE"
