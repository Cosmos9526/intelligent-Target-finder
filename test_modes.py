import json, os

BASE = "/home/milad95p/00Milad-folder/pharma_target_engine1703/output"

for name in ["braf", "malaria", "liver_cancer"]:
    path = f"{BASE}/{name}/drugs.json"
    if not os.path.exists(path):
        print(f"\n❌ {name}: NO drugs.json")
        continue
    d = json.load(open(path))
    total = sum(len(v) for v in d.values())
    has_smiles = sum(1 for v in d.values() for it in v if it.get("smiles"))
    has_lip = sum(1 for v in d.values() for it in v if it.get("lipinski"))
    print(f"\n✅ {name.upper()}: {total} drugs | SMILES: {has_smiles} | Lipinski: {has_lip}")
    for k, v in d.items():
        print(f"  {k}: {len(v)}")
        for it in v[:2]:
            lip = it.get("lipinski") or {}
            print(f"    {it['drug']} MW={lip.get('mw','—')} phase={it.get('phase','—')}")
