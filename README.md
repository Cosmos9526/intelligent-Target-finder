![Intelligent Target Finder Hero](intelligent-target-finder-hero.svg)
# Modern Biopharma Intelligence Tool

A powerful, modular Python-based backend for retrieving and enriching biomedical data. This tool integrates data from **OpenTargets**, **PubChem**, **UniProt**, and **RCSB PDB** to provide comprehensive intelligence on diseases and drug targets.

## Features

- **Disease Analysis**: Retrieves associated targets, overall association scores, and approved drugs.
- **Target Analysis**: Fetches detailed metadata, structural data (PDB & AlphaFold), sequences, and pharmacology.
- **Data Enrichment**:
  - **Structures**: Automatically fetches top unique PDB structures (configurable limit) and their sequences.
  - **Pharmacology**: Retrieves chemical data using **CheMBL (Primary)** and **PubChem (Failover)**.
  - **Clean Output**: Automatically handles biological drugs by suppressing irrelevant chemical errors (clean logs).
  - **Performance**: Configurable multi-threaded downloading for maximum speed.

## Installation

1. **Clone the repository:**
   ```bash
   git clone <repository_url>
   cd modern_biopharma_intelligence
   ```

2. **Install dependencies:**
   This tool requires Python 3.8+ and the following packages:
   ```bash
   pip install requests rdkit
   ```
   *(Note: `rdkit` is used for calculating physicochemical properties like Lipinski's rules.)*

## Usage

The tool is accessible via a robust Command Line Interface (CLI) using `main.py`.

### 1. Basic Query (Default Limits)
Retrieve a summary and metadata with default settings (50 targets/diseases, 50 limits on other details).

```bash
python3 main.py query "Alzheimer disease"
```

### 2. Controller Mode (Turbo Speed) 🏎️
Manually control the scope of the analysis to increase speed and avoid API rate limits. You can specify:
- Number of targets/diseases
- Number of PDB structures per target
- Number of drugs per target
- Number of parallel worker threads

```bash
# Example: 10 Targets, 2 PDBs/target, 3 Drugs/target, output to file
python3 main.py query "Heart failure" \
    --max-targets 10 \
    --max-pdb 2 \
    --max-drugs 3 \
    --workers 5 \
    --output results.json
```

**Arguments:**
- `--max-targets`: Max associated targets to fetch (Default: 50).
- `--max-diseases`: Max associated diseases to fetch (for Target query).
- `--max-pdb`: Max PDB structures to retrieve per target (Default: 50).
- `--max-drugs`: Max drugs to retrieve per target (Default: 50).
- `--workers`: Number of parallel download threads (Default: 3).
- `--output`: Path to save the final JSON output.

### 3. Analyze a Specific Target
Retrieve details for a single gene/protein.

```bash
python3 main.py query "GDF15" --max-diseases 5 --output gdf15.json
```

## Project Structure

- **`main.py`**: Entry point. Orchestrates the query flow.
- **`opentargets_client.py`**: Handles GraphQL queries to OpenTargets (Targets, Diseases, Drugs).
- **`rcsb_client.py`**: Fetches structural data (PDB metadata, Sequences) from RCSB and UniProt.
- **`smiles_db.py`**: Resolves drug names to SMILES using PubChem and calculates Lipinski properties using RDKit.
- **`utils.py`**: Shared utilities for HTTP requests with robust retry logic.

## Verified Examples

Here are two tested examples you can run immediately:

### 1. Heart Failure Analysis (Clean & Fast)
```bash
python3 main.py query "Heart failure" \
    --max-targets 3 \
    --max-pdb 2 \
    --max-drugs 3 \
    --output heart_failure.json
```

### 2. GDF15 Target Analysis
```bash
python3 main.py query "GDF15" \
    --max-diseases 5 \
    --max-pdb 2 \
    --max-drugs 3 \
    --output gdf15.json
```

## License
[MIT License](LICENSE)
