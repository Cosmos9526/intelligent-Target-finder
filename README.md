# Pharma Target Engine v3.4

Automated drug target discovery engine — from disease or pathogen name to actionable drug targets, structures, and compounds.

## Install

```bash
pip install requests pydantic tqdm rdkit
```

## Query Modes

| Mode | Input | What It Does |
|------|-------|-------------|
| **Disease** | `"liver cancer"`, `"malaria"` | Finds human gene targets → PDB structures → approved drugs → ClinVar/GWAS variants |
| **Target** | `"EGFR"`, `"TP53"` | Finds associated diseases → PDB structures → drugs → ClinVar/GWAS variants |
| **Pathogen** | `"mpox"`, `"H5N1"` | Finds viral/bacterial proteins → PDB structures → antiviral compounds from ChEMBL |
| **Dual** | `"Ebola virus"`, `"Zika virus"` | **Disease + Pathogen combined** — human targets AND viral proteins in one run |

### How Dual Mode Works

When you search an infectious disease name (e.g. `"Ebola virus"`):
1. OpenTargets recognizes it as a disease → fetches **human gene targets** (host factors)
2. Then automatically triggers **pathogen pipeline** → fetches **viral proteins** + **antiviral compounds**
3. If `--country` is set → adds **geographic sequences** from NCBI + **population variants** from UniProt

All data is merged into unified `proteins.json` and `drugs.json` files with `source_type` tags.

## Examples

### Disease
```bash
python3 biopharma_intelligence.py query "liver cancer" --max-targets 5 --max-pdb 3 --max-drugs 5 --output results/liver_cancer
python3 biopharma_intelligence.py query "Alzheimer disease" --max-targets 5 --max-pdb 3 --max-drugs 5 --output results/alzheimer
python3 biopharma_intelligence.py query "malaria" --max-targets 5 --max-pdb 3 --max-drugs 5 --output results/malaria
```

### Target
```bash
python3 biopharma_intelligence.py query "EGFR" --max-diseases 5 --max-pdb 3 --max-drugs 5 --output results/egfr
python3 biopharma_intelligence.py query "TP53" --max-diseases 5 --max-pdb 3 --max-drugs 5 --output results/tp53
python3 biopharma_intelligence.py query "BRAF" --max-diseases 5 --max-pdb 3 --max-drugs 5 --output results/braf
```

### Pathogen
```bash
python3 biopharma_intelligence.py query "mpox" --max-targets 5 --max-pdb 3 --max-drugs 5 --output results/mpox
python3 biopharma_intelligence.py query "H5N1" --max-targets 5 --max-pdb 3 --max-drugs 5 --output results/h5n1
python3 biopharma_intelligence.py query "Hendra virus" --max-targets 5 --max-pdb 3 --max-drugs 5 --output results/hendra
```

### Pathogen + Country
```bash
python3 biopharma_intelligence.py query "Oropouche" --country Brazil --output results/oropouche_brazil
python3 biopharma_intelligence.py query "Ebola virus" --country "Democratic Republic of the Congo" --output results/ebola_congo
python3 biopharma_intelligence.py query "Marburg virus" --country Uganda --output results/marburg_uganda
python3 biopharma_intelligence.py query "Nipah virus" --country India --output results/nipah_india
python3 biopharma_intelligence.py query "MERS" --country "Saudi Arabia" --output results/mers_saudi
python3 biopharma_intelligence.py query "H5N1" --country China --output results/h5n1_china
python3 biopharma_intelligence.py query "West Nile virus" --country USA --output results/westnile_usa
python3 biopharma_intelligence.py query "Chikungunya" --country France --output results/chikungunya_france
python3 biopharma_intelligence.py query "Hendra virus" --country Australia --output results/hendra_australia
python3 biopharma_intelligence.py query "Zika virus" --country Peru --output results/zika_peru
```

### Disease + Country
```bash
python3 biopharma_intelligence.py query "hepatitis B" --country "United Kingdom" --output results/hepb_uk
python3 biopharma_intelligence.py query "liver cancer" --country USA --output results/liver_usa
```

### Batch
```bash
python3 biopharma_intelligence.py batch --mode targets --items BCMA CD30 HER2 CD19
python3 biopharma_intelligence.py batch --mode diseases --items "Lung adenocarcinoma" "Sarcoma"
```

## Flags

| Flag | Default | Description |
|------|---------|-------------|
| `--max-targets` | 15 | Max human gene targets (filtered by relevance score ≥ 0.2%) |
| `--max-diseases` | 50 | Max associated diseases |
| `--max-pdb` | 50 | Max PDB structures per target |
| `--max-drugs` | 50 | Max drugs/compounds |
| `--workers` | 3 | Parallel threads |
| `--output` | stdout | Output folder path |
| `--country` | — | Country filter for geographic sequences (see `countries.json`) |

## Output Files

| Mode | Files |
|------|-------|
| **Disease** | `info` `targets_summary` `proteins` `drugs` `summary` |
| **Target** | `info` `diseases` `proteins` `drugs` `summary` |
| **Pathogen** | `info` `proteins` `drugs` `sequences` `summary` |
| **Dual** | `info` `targets_summary` `proteins` `drugs` `pathogen_info` `sequences` `summary` |

> All files are `.json`. In dual mode:
> - `proteins.json` merges human targets (`source_type: human_target`) and viral proteins (`source_type: pathogen_protein`)
> - `drugs.json` merges approved drugs (`source_type: host_drug`) and antiviral compounds (`source_type: antiviral_compound`)

## Data Sources

| Source | What It Provides |
|--------|-----------------|
| OpenTargets | Disease-target associations, approved drugs |
| UniProt | Protein sequences, taxonomy |
| RCSB PDB | 3D protein structures |
| ChEMBL | Bioactive compounds, activity data |
| PubChem | SMILES chemical structures |
| NCBI E-Utils | Taxonomy, nucleotide sequences by country |
| AlphaFold | Predicted structure URLs |