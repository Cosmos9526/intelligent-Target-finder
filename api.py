"""
SHIELD Module 02/03 — Pharma Target Engine API
FastAPI server for automated drug target discovery.

Query Modes:
  - disease: "liver cancer", "malaria" → human gene targets → PDB → drugs
  - target: "EGFR", "TP53" → associated diseases → PDB → drugs
  - pathogen: "mpox", "H5N1" → viral proteins → PDB → antiviral compounds
  - dual: auto-detected for infectious diseases → host + pathogen combined

Endpoints:
  GET  /health   → Health check
  POST /query    → Run a query (disease, target, pathogen, or dual)
  POST /batch    → Batch query multiple items
  GET  /results  → Get latest results
  GET  /results/{name} → Get specific result set
"""

import json
import os
import time
import glob
from pathlib import Path
from typing import Optional, List

from fastapi import FastAPI, HTTPException
from fastapi.middleware.cors import CORSMiddleware
from pydantic import BaseModel

from biopharma_intelligence import BiopharmaEngine, _write_split_output

app = FastAPI(
    title="SHIELD Pharma Target Engine",
    description="Module 02/03: Automated drug target discovery from disease/target/pathogen queries",
    version="3.4.0",
)

app.add_middleware(
    CORSMiddleware,
    allow_origins=["*"],
    allow_methods=["*"],
    allow_headers=["*"],
)

# ── Paths ──
OUTPUT_DIR = Path(os.getenv("OUTPUT_DIR", "/app/output"))
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

# ── Engine (singleton) ──
engine = BiopharmaEngine()


# ── Models ──
class QueryRequest(BaseModel):
    term: str                           # e.g. "liver cancer", "EGFR", "mpox"
    max_targets: int = 5
    max_diseases: int = 5
    max_pdb: int = 3
    max_drugs: int = 5
    workers: int = 3
    country: str = ""                   # e.g. "Iran", "USA", "Brazil"


class BatchRequest(BaseModel):
    items: List[str]                    # e.g. ["EGFR", "TP53", "BRAF"]
    mode: str = "targets"               # "targets" or "diseases"
    max_targets: int = 5
    max_diseases: int = 5
    max_pdb: int = 2
    max_drugs: int = 3


# ── Endpoints ──

@app.get("/health")
def health():
    """Health check."""
    # Count existing result sets
    result_dirs = [d for d in OUTPUT_DIR.iterdir() if d.is_dir()] if OUTPUT_DIR.exists() else []
    return {
        "status": "healthy",
        "module": "02_03_pharma_target_engine",
        "version": "3.4.0",
        "query_modes": ["disease", "target", "pathogen", "dual"],
        "result_sets": len(result_dirs),
        "output_dir": str(OUTPUT_DIR),
    }


@app.post("/query")
def run_query(req: QueryRequest):
    """
    Run a drug target discovery query.

    The engine auto-detects the query type:
    - Disease names → disease mode (+ dual if infectious)
    - Gene symbols → target mode
    - Pathogen names → pathogen mode
    """
    t0 = time.time()

    # Create output directory named after query
    query_slug = req.term.lower().replace(" ", "_").replace("/", "_")
    if req.country:
        query_slug += f"_{req.country.lower().replace(' ', '_')}"
    out_dir = str(OUTPUT_DIR / query_slug)

    try:
        result = engine.query(
            req.term,
            max_targets=req.max_targets,
            max_diseases=req.max_diseases,
            max_pdb=req.max_pdb,
            max_drugs=req.max_drugs,
            max_workers=req.workers,
            country=req.country,
        )
    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))

    # Write split output files
    _write_split_output(result, out_dir, req.term)

    elapsed = time.time() - t0
    mode = result.get("mode", "Unknown")

    # Count output files
    out_path = Path(out_dir)
    files = {}
    if out_path.exists():
        for f in out_path.iterdir():
            if f.is_file():
                files[f.name] = f"{round(f.stat().st_size / 1024, 1)} KB"

    return {
        "status": "success",
        "mode": mode,
        "query": req.term,
        "country": req.country or None,
        "elapsed_seconds": round(elapsed, 2),
        "output_dir": query_slug,
        "output_files": files,
        "result": result,
    }


@app.post("/batch")
def run_batch(req: BatchRequest):
    """Batch query multiple items."""
    t0 = time.time()
    results = []

    for item in req.items:
        query_slug = item.lower().replace(" ", "_").replace("/", "_")
        out_dir = str(OUTPUT_DIR / query_slug)

        try:
            result = engine.query(
                item,
                max_targets=req.max_targets,
                max_diseases=req.max_diseases,
                max_pdb=req.max_pdb,
                max_drugs=req.max_drugs,
            )
            _write_split_output(result, out_dir, item)
            results.append({
                "item": item,
                "status": "success",
                "mode": result.get("mode", "Unknown"),
                "output_dir": query_slug,
            })
        except Exception as e:
            results.append({
                "item": item,
                "status": "error",
                "error": str(e),
            })

    elapsed = time.time() - t0
    return {
        "status": "success",
        "total": len(req.items),
        "elapsed_seconds": round(elapsed, 2),
        "results": results,
    }


@app.get("/results")
def list_results():
    """List all available result sets."""
    result_sets = []
    if OUTPUT_DIR.exists():
        for d in sorted(OUTPUT_DIR.iterdir()):
            if d.is_dir() and not d.name.startswith("."):
                files = [f.name for f in d.iterdir() if f.is_file()]
                # Read summary if exists
                summary_path = d / "summary.json"
                summary = {}
                if summary_path.exists():
                    with open(summary_path) as f:
                        summary = json.load(f)
                result_sets.append({
                    "name": d.name,
                    "mode": summary.get("mode", "Unknown"),
                    "files": files,
                    "total_files": len(files),
                })
    return {"result_sets": result_sets}


@app.get("/results/{name}")
def get_result(name: str):
    """Get all files for a specific result set."""
    result_dir = OUTPUT_DIR / name
    if not result_dir.exists():
        raise HTTPException(status_code=404, detail=f"Result set '{name}' not found")

    data = {}
    for f in result_dir.iterdir():
        if f.is_file() and f.suffix == ".json":
            with open(f) as fh:
                data[f.stem] = json.load(fh)
    return data


if __name__ == "__main__":
    import uvicorn
    uvicorn.run(app, host="0.0.0.0", port=8002)
