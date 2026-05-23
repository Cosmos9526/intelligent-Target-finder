#!/usr/bin/env python3
"""
Biopharma Intelligence Engine
==============================
A professional, single-file backend for retrieving and enriching biomedical
data from OpenTargets, ChEMBL, PubChem, UniProt, RCSB PDB, and AlphaFold.

Features:
    • Pydantic-validated data models
    • Resilient HTTP layer with retries & exponential backoff
    • PubChem fallback for SMILES resolution
    • tqdm progress bars for interactive use

Usage:
    python3 biopharma_intelligence.py query "Alzheimer disease"
    python3 biopharma_intelligence.py query "GDF15" --max-diseases 5 --output gdf15.json
    python3 biopharma_intelligence.py batch --mode targets --items BCMA CD30 HER2
    python3 biopharma_intelligence.py batch --mode diseases --items "Lung adenocarcinoma" "Sarcoma"

Author : Biopharma Intelligence Team
Version: 3.4.0
"""

from __future__ import annotations

import argparse
import os

import json
import logging
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import requests
from pydantic import BaseModel, Field
from tqdm import tqdm

# ---------------------------------------------------------------------------
#  Optional dependencies (graceful degradation)
# ---------------------------------------------------------------------------
try:
    from rdkit import Chem
    from rdkit.Chem import Descriptors, Crippen, Lipinski
    from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams
    _HAS_RDKIT = True
except ImportError:
    _HAS_RDKIT = False



# ---------------------------------------------------------------------------
#  Logging
# ---------------------------------------------------------------------------
logging.basicConfig(
    stream=sys.stderr,
    level=logging.INFO,
    format="%(asctime)s  %(levelname)-8s  %(message)s",
    datefmt="%H:%M:%S",
)
log = logging.getLogger("biopharma")

# ---------------------------------------------------------------------------
#  Constants
# ---------------------------------------------------------------------------
VERSION = "3.4.0"

OPENTARGETS_API    = "https://api.platform.opentargets.org/api/v4/graphql"
CHEMBL_MOLECULE_API = "https://www.ebi.ac.uk/chembl/api/data/molecule"
PUBCHEM_REST_API   = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
UNIPROT_SEARCH_API = "https://rest.uniprot.org/uniprotkb/search"
UNIPROT_ENTRY_API  = "https://rest.uniprot.org/uniprotkb"
RCSB_SEARCH_API    = "https://search.rcsb.org/rcsbsearch/v2/query"
RCSB_GRAPHQL_API   = "https://data.rcsb.org/graphql"
RCSB_ENTITY_API    = "https://data.rcsb.org/rest/v1/core/polymer_entity"
ALPHAFOLD_URL_TPL  = "https://alphafold.ebi.ac.uk/entry/{}"
UNIPROT_TAX_API    = "https://rest.uniprot.org/taxonomy/search"
CHEMBL_TARGET_API  = "https://www.ebi.ac.uk/chembl/api/data/target/search"
CHEMBL_ACTIVITY_API = "https://www.ebi.ac.uk/chembl/api/data/activity"
UNIPROT_VARIATION_API = "https://www.ebi.ac.uk/proteins/api/variation"
NCBI_VIRUS_API     = "https://api.ncbi.nlm.nih.gov/datasets/v2/virus"
NCBI_EUTILS_BASE   = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
GWAS_CATALOG_API   = "https://www.ebi.ac.uk/gwas/rest/api"

USER_AGENT = f"BiopharmaIntelligenceEngine/{VERSION} (mailto:admin@example.com)"



_SOURCE_LABELS: Dict[str, str] = {
    "literature":          "OpenTargets - Literature",
    "affected_pathway":    "OpenTargets - Pathways",
    "genetic_association": "OpenTargets - Genetic Association",
    "rna_expression":      "OpenTargets - RNA Expression",
}

_SALT_SUFFIXES: Tuple[str, ...] = (
    "HYDROCHLORIDE", "HYDROBROMIDE", "SODIUM", "POTASSIUM",
    "CALCIUM", "SULFATE", "PHOSPHATE", "ACETATE", "CITRATE",
)

# Keywords that indicate the query is about a pathogen / infectious agent
_PATHOGEN_HINTS: Tuple[str, ...] = (
    "virus", "viral", "fever", "pox", "influenza", "ebola", "marburg",
    "zika", "dengue", "chikungunya", "nipah", "hendra", "lassa",
    "rift valley", "hantavirus", "norovirus", "rotavirus", "rabies",
    "measles", "mumps", "rubella", "hepatitis", "hiv", "sars", "mers",
    "coronavirus", "covid", "mpox", "monkeypox", "smallpox", "h5n1",
    "h1n1", "h7n9", "avian", "west nile", "yellow fever", "oropouche",
    "bacterium", "mycobacterium", "plasmodium", "malaria", "tuberculosis",
    "cholera", "typhoid", "leishmania", "trypanosoma", "schistosoma",
)

# ── Drug Category Classification ──────────────────────────────────────────
DRUG_CATEGORIES = ("small_molecules", "peptides", "supplements", "antibodies_nanobodies", "vaccines")

# OpenTargets drugType → category
_DRUGTYPE_MAP: Dict[str, str] = {
    "small molecule": "small_molecules",
    "protein": "peptides",
    "enzyme": "peptides",
    "gene": "peptides",
    "oligonucleotide": "small_molecules",
    "oligosaccharide": "small_molecules",
    "antibody": "antibodies_nanobodies",
    "cell": "vaccines",   # cell-based therapies often vaccine-like
}

# Name suffix rules (case-insensitive, checked as endswith)
_SUFFIX_RULES: List[Tuple[str, str]] = [
    # Antibodies / nanobodies
    ("mab", "antibodies_nanobodies"),
    ("nab", "antibodies_nanobodies"),
    ("umab", "antibodies_nanobodies"),
    ("zumab", "antibodies_nanobodies"),
    ("ximab", "antibodies_nanobodies"),
    ("tucumab", "antibodies_nanobodies"),
    # Small molecule suffixes
    ("nib", "small_molecules"),
    ("tinib", "small_molecules"),
    ("ciclib", "small_molecules"),
    ("rafenib", "small_molecules"),
    ("vir", "small_molecules"),
    ("navir", "small_molecules"),
    ("prazole", "small_molecules"),
    ("statin", "small_molecules"),
    ("sartan", "small_molecules"),
    ("pril", "small_molecules"),
    ("olol", "small_molecules"),
    ("oxacin", "small_molecules"),
    ("cillin", "small_molecules"),
    ("mycin", "small_molecules"),
    ("cycline", "small_molecules"),
    # Peptides
    ("tide", "peptides"),
    ("reotide", "peptides"),
    ("pressin", "peptides"),
    ("relin", "peptides"),
]

# Keyword rules (checked as substring in drug name or description)
_KEYWORD_RULES: List[Tuple[str, str]] = [
    ("vaccine", "vaccines"),
    ("immunization", "vaccines"),
    ("adjuvant", "vaccines"),
    ("mrna-", "vaccines"),
    ("vitamin", "supplements"),
    ("supplement", "supplements"),
    ("extract", "supplements"),
    ("herbal", "supplements"),
    ("probiotic", "supplements"),
    ("omega-3", "supplements"),
    ("mineral", "supplements"),
    ("nanobody", "antibodies_nanobodies"),
    ("bispecific", "antibodies_nanobodies"),
    ("adc", "antibodies_nanobodies"),
    ("antibody-drug", "antibodies_nanobodies"),
    ("peptide", "peptides"),
    ("insulin", "peptides"),
    ("glucagon", "peptides"),
    ("interferon", "peptides"),
    ("interleukin", "peptides"),
    ("erythropoietin", "peptides"),
    ("cytokine", "peptides"),
]

# Gemini API config
GEMINI_API_KEY = os.getenv("GEMINI_API_KEY", "AIzaSyDlLgFR78BjzV6IxyKuLVA6gED_uKnBLqM")
GEMINI_MODEL = os.getenv("GEMINI_MODEL", "gemini-2.5-flash")
GEMINI_URL = f"https://generativelanguage.googleapis.com/v1beta/models/{GEMINI_MODEL}:generateContent"


def classify_drug_category(drug_name: str, drug_type: str = "", description: str = "",
                           smiles: str = None, use_gemini: bool = True) -> str:
    """Classify a drug into one of 5 categories.

    Order: rule-based (fast) → Gemini API (smart fallback).
    Returns one of: small_molecules, peptides, supplements, antibodies_nanobodies, vaccines
    """
    name_lower = drug_name.lower().strip()
    type_lower = drug_type.lower().strip()
    desc_lower = (description or "").lower()

    # 1) OpenTargets drugType mapping
    if type_lower in _DRUGTYPE_MAP:
        return _DRUGTYPE_MAP[type_lower]

    # 2) Name suffix rules (longest suffix first for specificity)
    for suffix, cat in _SUFFIX_RULES:
        if name_lower.endswith(suffix):
            return cat

    # 3) Keyword rules in name or description
    combined = f"{name_lower} {desc_lower}"
    for keyword, cat in _KEYWORD_RULES:
        if keyword in combined:
            return cat

    # 4) If has SMILES → likely small molecule
    if smiles and len(smiles) > 5:
        return "small_molecules"

    # 5) Gemini API fallback for truly unknown drugs
    if use_gemini and GEMINI_API_KEY:
        category = _classify_with_gemini(drug_name, drug_type, description)
        if category:
            return category

    # Default
    return "small_molecules"


def _classify_with_gemini(drug_name: str, drug_type: str, description: str) -> Optional[str]:
    """Use Gemini 2.5 Flash to classify a drug into one of 5 categories."""
    prompt = f"""Classify this drug into exactly ONE category. Reply with ONLY the category name, nothing else.

Categories:
- small_molecules (chemical compounds, kinase inhibitors, antivirals, antibiotics)
- peptides (proteins, enzymes, peptide drugs, biologics like interferons, insulins)
- supplements (vitamins, herbal extracts, minerals, probiotics, nutraceuticals)
- antibodies_nanobodies (monoclonal antibodies, nanobodies, ADCs, bispecifics)
- vaccines (mRNA vaccines, recombinant vaccines, attenuated vaccines, adjuvants)

Drug: {drug_name}
Type: {drug_type or 'unknown'}
Description: {description[:200] if description else 'N/A'}

Category:"""

    try:
        resp = requests.post(
            f"{GEMINI_URL}?key={GEMINI_API_KEY}",
            json={"contents": [{"parts": [{"text": prompt}]}]},
            timeout=10,
        )
        if resp.status_code == 200:
            data = resp.json()
            text = data.get("candidates", [{}])[0].get("content", {}).get("parts", [{}])[0].get("text", "").strip().lower()
            # Extract category from response
            for cat in DRUG_CATEGORIES:
                if cat in text:
                    return cat
    except Exception as e:
        log.debug("Gemini classification failed for '%s': %s", drug_name, e)

    return None


def _discover_drugs_multi_source(disease_or_target: str, mode: str = "disease") -> Dict[str, List[Dict[str, Any]]]:
    """Discover drugs across all 5 categories using REAL APIs (adapted from CLI repo).

    Sources:
    1. ClinicalTrials.gov API v2 — finds BIOLOGICAL interventions (antibodies, vaccines, peptides)
    2. OpenTargets GraphQL — knownDrugs with drugType (Antibody, Protein, etc.)
    3. Gemini 2.5 Flash — only for supplements (no good API for this)
    """
    result: Dict[str, List[Dict[str, Any]]] = {}

    # ─────────────────────────────────────────────────────────────────
    # Source 1: ClinicalTrials.gov API v2  (copied from cli/clinical.py trial_search)
    # ─────────────────────────────────────────────────────────────────
    try:
        ct_url = "https://clinicaltrials.gov/api/v2/studies"
        ct_params = {"query.term": disease_or_target, "pageSize": "50"}
        ct_resp = requests.get(ct_url, params=ct_params, timeout=15)
        ct_data = ct_resp.json() if ct_resp.status_code == 200 else {}

        if ct_data and "studies" in ct_data:
            seen_names: set = set()
            for study in ct_data["studies"]:
                proto = study.get("protocolSection", {})
                ident = proto.get("identificationModule", {})
                nct_id = ident.get("nctId", "")
                trial_title = ident.get("briefTitle", "")

                # Skip trials unrelated to the query (target contamination filter)
                _query_words = [w.lower() for w in disease_or_target.split() if len(w) > 2]
                _title_lower = trial_title.lower()
                if _query_words and not any(qw in _title_lower for qw in _query_words):
                    continue
                arms = proto.get("armsInterventionsModule", {})
                status_mod = proto.get("statusModule", {})
                design = proto.get("designModule", {})
                phases = design.get("phases", [])

                # Extract phase number
                phase_num = None
                for p in phases:
                    for digit in p:
                        if digit.isdigit():
                            phase_num = int(digit)
                            break

                for iv in arms.get("interventions", []):
                    iv_type = (iv.get("type", "") or "").upper()
                    iv_name = (iv.get("name", "") or "").strip()
                    iv_desc = (iv.get("description", "") or "").strip()

                    if not iv_name or iv_name.upper() in seen_names:
                        continue

                    # Filter out placebo / control arms
                    import re as _re
                    _placebo_pat = _re.compile(r'(?i)\b(placebo|saline|sham|no\s+intervention|standard\s+of\s+care|usual\s+care|observation)\b')
                    if _placebo_pat.search(iv_name) or _placebo_pat.search(iv_desc):
                        continue

                    # BIOLOGICAL = antibodies, vaccines, peptides, proteins
                    if iv_type == "BIOLOGICAL":
                        cat = classify_drug_category(iv_name, "biological", iv_desc)
                        seen_names.add(iv_name.upper())
                        drug_entry = {
                            "drug": iv_name.upper(),
                            "drug_type": "biological",
                            "category": cat,
                            "description": iv_desc[:200] if iv_desc else f"Biological intervention in clinical trial",
                            "phase": phase_num,
                            "smiles": None,
                            "source": "clinicaltrials.gov",
                            "source_type": "clinical_trial",
                            "trial_status": status_mod.get("overallStatus", ""),
                            "references": {
                                "nct_id": nct_id,
                                "clinicaltrials_url": f"https://clinicaltrials.gov/study/{nct_id}" if nct_id else None,
                                "trial_title": trial_title,
                            },
                        }
                        if cat not in result:
                            result[cat] = []
                        if len(result.get(cat, [])) < 5:
                            result[cat].append(drug_entry)

                    # DRUG type but check for peptides/supplements in name
                    elif iv_type == "DRUG":
                        name_lower = iv_name.lower()
                        # Check if it's a supplement or peptide disguised as "DRUG"
                        if any(kw in name_lower for kw in ("vitamin", "supplement", "extract", "curcumin",
                                                           "resveratrol", "omega", "probiotic", "herbal")):
                            seen_names.add(iv_name.upper())
                            entry = {
                                "drug": iv_name.upper(),
                                "drug_type": "supplement",
                                "category": "supplements",
                                "description": iv_desc[:200] if iv_desc else "Supplement in clinical trial",
                                "phase": phase_num,
                                "smiles": None,
                                "source": "clinicaltrials.gov",
                                "source_type": "clinical_trial",
                                "references": {
                                    "nct_id": nct_id,
                                    "clinicaltrials_url": f"https://clinicaltrials.gov/study/{nct_id}" if nct_id else None,
                                    "trial_title": trial_title,
                                    "pubmed_search": f"https://pubmed.ncbi.nlm.nih.gov/?term={iv_name.replace(' ', '+')}+{disease_or_target.replace(' ', '+')}",
                                },
                            }
                            if "supplements" not in result:
                                result["supplements"] = []
                            if len(result.get("supplements", [])) < 5:
                                result["supplements"].append(entry)

        log.info("ClinicalTrials.gov found: %s", {k: len(v) for k, v in result.items()})
    except Exception as e:
        log.warning("ClinicalTrials.gov search failed: %s", e)

    # ─────────────────────────────────────────────────────────────────
    # Source 2: OpenTargets GraphQL knownDrugs  (copied from cli/clinical.py competitive_landscape)
    # ─────────────────────────────────────────────────────────────────
    try:
        ot_url = "https://api.platform.opentargets.org/api/v4/graphql"

        # First: search for disease/target to get ID
        if mode == "disease":
            search_query = """
            query searchDisease($q: String!) {
              search(queryString: $q, entityNames: ["disease"], page: {size: 3, index: 0}) {
                hits { id name entity }
              }
            }
            """
        else:
            search_query = """
            query searchTarget($q: String!) {
              search(queryString: $q, entityNames: ["target"], page: {size: 3, index: 0}) {
                hits { id name entity }
              }
            }
            """

        search_resp = requests.post(ot_url, json={"query": search_query, "variables": {"q": disease_or_target}}, timeout=10)
        if search_resp.status_code == 200:
            hits = search_resp.json().get("data", {}).get("search", {}).get("hits", [])
            entity_id = hits[0]["id"] if hits else None

            if entity_id:
                # Fetch knownDrugs for this entity
                if mode == "disease":
                    drugs_gql = """
                    query knownDrugs($efoId: String!) {
                      disease(efoId: $efoId) {
                        knownDrugs(size: 50) {
                          rows {
                            drug { id name drugType maximumClinicalTrialPhase mechanismOfAction description }
                            phase
                          }
                        }
                      }
                    }
                    """
                    var_key = "efoId"
                    data_path = ["data", "disease", "knownDrugs", "rows"]
                else:
                    drugs_gql = """
                    query knownDrugs($ensemblId: String!) {
                      target(ensemblId: $ensemblId) {
                        knownDrugs(size: 50) {
                          rows {
                            drug { id name drugType maximumClinicalTrialPhase mechanismOfAction description }
                            phase
                          }
                        }
                      }
                    }
                    """
                    var_key = "ensemblId"
                    data_path = ["data", "target", "knownDrugs", "rows"]

                drugs_resp = requests.post(ot_url, json={"query": drugs_gql, "variables": {var_key: entity_id}}, timeout=15)
                if drugs_resp.status_code == 200:
                    rows_data = drugs_resp.json()
                    for key in data_path:
                        rows_data = rows_data.get(key, {}) if isinstance(rows_data, dict) else rows_data
                    if isinstance(rows_data, list):
                        seen_ot: set = set()
                        for row in rows_data:
                            drug = row.get("drug", {})
                            name = (drug.get("name") or "").upper()
                            drug_type = (drug.get("drugType") or "").lower().replace("_", " ")
                            desc = drug.get("description") or ""
                            moa = drug.get("mechanismOfAction") or ""
                            phase = drug.get("maximumClinicalTrialPhase")

                            if not name or name in seen_ot:
                                continue

                            # Only pick non-small-molecule types
                            cat = classify_drug_category(name, drug_type, f"{desc} {moa}")
                            if cat == "small_molecules":
                                continue

                            seen_ot.add(name)
                            drug_id = drug.get("id", "")
                            entry = {
                                "drug": name,
                                "drug_type": drug_type,
                                "category": cat,
                                "description": (desc or moa)[:200],
                                "phase": phase,
                                "smiles": None,
                                "source": "opentargets",
                                "source_type": "known_drug",
                                "mechanism": moa,
                                "references": {
                                    "opentargets_id": drug_id,
                                    "opentargets_url": f"https://platform.opentargets.org/drug/{drug_id}" if drug_id else None,
                                },
                            }
                            if cat not in result:
                                result[cat] = []
                            # De-duplicate with ClinicalTrials data
                            existing_names = {d["drug"] for d in result.get(cat, [])}
                            if name not in existing_names and len(result.get(cat, [])) < 5:
                                result[cat].append(entry)

        log.info("OpenTargets added: %s", {k: len(v) for k, v in result.items()})
    except Exception as e:
        log.warning("OpenTargets drug discovery failed: %s", e)

    # ─────────────────────────────────────────────────────────────────
    # Source 3: Gemini 2.5 Flash — ONLY for supplements (no good API)
    # ─────────────────────────────────────────────────────────────────
    if "supplements" not in result and GEMINI_API_KEY:
        try:
            prompt = f"""You are a pharmaceutical expert. For the condition "{disease_or_target}", list 3-5 REAL supplements/nutraceuticals with clinical evidence. Return ONLY valid JSON array, no markdown.

Each item: {{"drug": "NAME", "description": "1 sentence with evidence", "phase": null}}

Rules:
- Only supplements with published clinical studies
- Include vitamins, herbal extracts, minerals with evidence
- Return ONLY the JSON array"""

            resp = requests.post(
                f"{GEMINI_URL}?key={GEMINI_API_KEY}",
                json={"contents": [{"parts": [{"text": prompt}]}],
                      "generationConfig": {"temperature": 0.1, "maxOutputTokens": 2048}},
                timeout=15,
            )
            if resp.status_code == 200:
                text = resp.json().get("candidates", [{}])[0].get("content", {}).get("parts", [{}])[0].get("text", "").strip()
                if text.startswith("```"):
                    text = text.split("\n", 1)[1] if "\n" in text else text[3:]
                if text.endswith("```"):
                    text = text[:-3].strip()
                if text.startswith("json"):
                    text = text[4:].strip()

                items = json.loads(text)
                if isinstance(items, list):
                    supplements = []
                    for item in items[:5]:
                        if isinstance(item, dict) and item.get("drug"):
                            drug_name = item["drug"].upper()
                            item["drug"] = drug_name
                            item["category"] = "supplements"
                            item["drug_type"] = "supplement"
                            item["source"] = "gemini"
                            item["source_type"] = "ai_discovered"
                            item["smiles"] = None
                            item["references"] = {
                                "pubmed_search": f"https://pubmed.ncbi.nlm.nih.gov/?term={drug_name.replace(' ', '+')}+{disease_or_target.replace(' ', '+')}",
                                "pubchem_search": f"https://pubchem.ncbi.nlm.nih.gov/#query={drug_name.replace(' ', '+')}",
                            }
                            supplements.append(item)
                    if supplements:
                        result["supplements"] = supplements
                        log.info("Gemini found %d supplements", len(supplements))
        except Exception as e:
            log.warning("Gemini supplement discovery failed: %s", e)

    return result


def _enrich_discovered_drugs(drugs: List[Dict[str, Any]], smiles_resolver) -> List[Dict[str, Any]]:
    """Try to resolve SMILES, compute properties, and add PubChem references for discovered drugs.

    Uses PubChem PUG REST API (pattern from cli/chemistry.py pubchem_lookup)
    to get CID and add verifiable reference URLs.
    """
    import urllib.parse
    pug_base = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"

    enriched = []
    for d in drugs:
        name = d.get("drug", "")
        if not name:
            continue

        # Try to resolve SMILES via PubChem/ChEMBL — but NOT for biologics
        _biologic_keywords = ('vaccine', 'plasma', 'antibod', 'serum', 'cell', 'virus',
                              'immunoglobulin', 'interferon', 'antitoxin', 'blood',
                              'flulaval', 'fluzone', 'flublok', 'inactivated')
        _is_biologic = d.get("drug_type") in ("biological", "vaccine") or \
                       d.get("category") in ("vaccines", "antibodies_nanobodies") or \
                       any(kw in name.lower() for kw in _biologic_keywords)

        if not d.get("smiles") and smiles_resolver and not _is_biologic:
            try:
                info = smiles_resolver.resolve_drug(name)
                if info and info.smiles:
                    d["smiles"] = info.smiles
                    if info.lipinski:
                        d["lipinski"] = info.lipinski.model_dump()
                    if info.admet:
                        d["admet"] = info.admet.model_dump()
                    if info.toxicity:
                        d["toxicity"] = info.toxicity.model_dump()
            except Exception:
                pass

        # Strip false-positive SMILES from biologics
        if _is_biologic and d.get("smiles"):
            d["smiles"] = None
            d["lipinski"] = None
            d["admet"] = None
            d["toxicity"] = None

        # Resolve PubChem CID and add references (from cli/chemistry.py pubchem_lookup)
        refs = d.get("references", {}) or {}
        if "pubchem_cid" not in refs:
            try:
                encoded = urllib.parse.quote(name, safe="")
                cid_resp = requests.get(
                    f"{pug_base}/compound/name/{encoded}/cids/JSON",
                    timeout=5,
                )
                if cid_resp.status_code == 200:
                    cids = cid_resp.json().get("IdentifierList", {}).get("CID", [])
                    if cids:
                        cid = cids[0]
                        refs["pubchem_cid"] = cid
                        refs["pubchem_url"] = f"https://pubchem.ncbi.nlm.nih.gov/compound/{cid}"
            except Exception:
                pass

        # Add ChEMBL search URL
        if "chembl_url" not in refs:
            refs["chembl_search"] = f"https://www.ebi.ac.uk/chembl/g/#search_results/all/query={name.replace(' ', '+')}"

        # Add DrugBank search URL
        if "drugbank_search" not in refs:
            refs["drugbank_search"] = f"https://go.drugbank.com/unearth/q?query={name.replace(' ', '+')}"

        d["references"] = refs

        if "lipinski" not in d:
            d["lipinski"] = None
        if "admet" not in d:
            d["admet"] = None
        if "toxicity" not in d:
            d["toxicity"] = None

        enriched.append(d)
    return enriched


# ═══════════════════════════════════════════════════════════════════════════
#  Pydantic Models
# ═══════════════════════════════════════════════════════════════════════════
class LipinskiResult(BaseModel):
    """Lipinski Rule-of-Five properties."""
    mw: float = Field(..., description="Molecular weight (Da)")
    logp: float = Field(..., description="Partition coefficient")
    hbd: int = Field(..., description="Hydrogen bond donors")
    hba: int = Field(..., description="Hydrogen bond acceptors")
    lipinski_violations: int = Field(..., description="Number of Lipinski violations (0-4)")
    pass_lipinski: bool = Field(..., description="True if violations ≤ 1")


class ADMETProperties(BaseModel):
    """ADMET (Absorption, Distribution, Metabolism, Excretion, Toxicity) predicted properties."""
    # ── Absorption ─────────────────
    tpsa: float = Field(..., description="Topological Polar Surface Area (Å²)")
    gi_absorption: str = Field(..., description="GI absorption prediction (High/Low)")
    # ── Distribution ───────────────
    bbb_permeant: bool = Field(..., description="Blood-Brain Barrier permeation (Egan model)")
    # ── Metabolism ─────────────────
    num_rotatable_bonds: int = Field(..., description="Number of rotatable bonds")
    fraction_csp3: float = Field(..., description="Fraction of sp3 carbons (saturation index)")
    num_aromatic_rings: int = Field(..., description="Number of aromatic rings")
    # ── Excretion / Size ───────────
    heavy_atom_count: int = Field(..., description="Number of non-hydrogen atoms")
    molar_refractivity: float = Field(..., description="Molar refractivity (cm³/mol)")
    # ── Drug-likeness Rules ────────
    veber_compliant: bool = Field(..., description="Veber rule: RotBonds ≤ 10 AND TPSA ≤ 140")
    egan_compliant: bool = Field(..., description="Egan rule: TPSA ≤ 131.6 AND LogP ≤ 5.88")
    ghose_compliant: bool = Field(..., description="Ghose filter: MW 160-480, LogP -0.4–5.6, atoms 20-70, MR 40-130")
    muegge_compliant: bool = Field(..., description="Muegge filter: MW 200-600, LogP -2–5, TPSA ≤ 150, rings ≤ 7, HBA ≤ 10, HBD ≤ 5, RotBonds ≤ 15")
    drug_score: str = Field(..., description="Drug-likeness score: rules passed / 5 (Lipinski+Veber+Egan+Ghose+Muegge)")


class ToxicityAlert(BaseModel):
    """Individual structural toxicity alert."""
    filter_type: str = Field(..., description="Alert category (PAINS / Brenk / Rule-based)")
    name: str = Field(..., description="Alert name or pattern identifier")
    description: str = Field("", description="Human-readable alert description")


class ToxicityResult(BaseModel):
    """Tox21-style toxicity screening result (structural alerts + rule-based flags)."""
    pains_alerts: int = Field(0, description="Number of PAINS filter hits")
    brenk_alerts: int = Field(0, description="Number of Brenk unwanted substructure hits")
    herg_risk: bool = Field(False, description="hERG liability flag (LogP > 3.7 AND MW > 350)")
    ames_risk: bool = Field(False, description="AMES mutagenicity risk flag (aromatic amines / nitro groups)")
    alerts: List[ToxicityAlert] = Field(default_factory=list, description="Detailed alert list")
    risk_level: str = Field("Low", description="Overall risk: Low / Medium / High")
    is_clean: bool = Field(True, description="True if no structural alerts found")


class DrugInfo(BaseModel):
    """Enriched drug entry with full chemical intelligence."""
    drug: str = Field(..., description="Drug name")
    drug_type: str = Field("unknown", description="Drug type: small molecule, antibody, vaccine, enzyme, oligonucleotide, etc.")
    category: str = Field("small_molecules", description="Drug category: small_molecules, peptides, supplements, antibodies_nanobodies, vaccines")
    smiles: Optional[str] = Field(None, description="Canonical SMILES string (None for biologics)")
    phase: Optional[str] = Field(None, description="Maximum clinical trial phase / stage")
    description: str = Field("", description="Drug description / mechanism")
    source: str = Field("unknown", description="SMILES source (chembl / pubchem / opentargets)")
    lipinski: Optional[LipinskiResult] = Field(None, description="Lipinski properties")
    admet: Optional[ADMETProperties] = Field(None, description="ADMET predicted properties")
    toxicity: Optional[ToxicityResult] = Field(None, description="Tox21-style toxicity screening")


class PDBStructure(BaseModel):
    """Summary of a PDB structure."""
    id: str = Field(..., description="PDB ID (e.g. 5FN5)")
    title: str = Field("N/A", description="Structure title")
    method: str = Field("N/A", description="Experimental method")
    resolution: float = Field(-1.0, description="Resolution in Å (-1 = unknown)")


class DatatypeScore(BaseModel):
    """OpenTargets datatype score."""
    id: str = Field(..., description="Score source label")
    score: str = Field(..., description="Score as percentage string")


class TargetSummary(BaseModel):
    """Summary entry for a disease-associated target."""
    id: str
    symbol: str
    name: str
    score: str
    datatypeScores: List[DatatypeScore] = []


class DiseaseSummary(BaseModel):
    """Summary entry for a target-associated disease."""
    name: str
    id: str
    score: str
    datatypeScores: List[DatatypeScore] = []


class StructuralData(BaseModel):
    """Full structural analysis result for a gene/target."""
    type: str = "target"
    symbol: str
    gene: str
    uniprot_id: str
    pdb_count: int = 0
    structures: List[PDBStructure] = []
    sequences: Dict[str, Any] = {}
    alphafold_url: str = ""


class QueryInfo(BaseModel):
    """Metadata about the resolved query entity."""
    type: str
    id: str
    name: str
    symbol: Optional[str] = None
    unique_id: str
    alternative_names: List[str] = []


class PathogenProtein(BaseModel):
    """Key protein from a pathogen organism."""
    accession: str = Field(..., description="UniProt accession")
    gene: str = Field("N/A", description="Gene name")
    protein_name: str = Field("N/A", description="Protein name")
    length: int = Field(0, description="Amino acid length")
    sequence: str = Field("", description="Amino acid sequence")
    alphafold_url: str = Field("", description="AlphaFold structure prediction URL")
    pdb_structures: List[PDBStructure] = Field(default_factory=list, description="Associated PDB structures")
    pdb_count: int = Field(0, description="Total PDB hits")
    pdb_sequences: Optional[Dict[str, str]] = Field(None, description="PDB entity sequences keyed by PDB ID")


class PathogenResult(BaseModel):
    """Full pathogen analysis result."""
    mode: str = "Pathogen Search"
    query: str
    organism: str = Field(..., description="Scientific name")
    common_name: str = Field("", description="Common name")
    taxonomy_id: int = Field(..., description="NCBI Taxonomy ID")
    lineage: List[str] = Field(default_factory=list, description="Taxonomic lineage")
    total_reviewed_proteins: int = Field(0, description="Swiss-Prot reviewed protein count")
    key_proteins: List[PathogenProtein] = Field(default_factory=list)
    known_compounds: List[DrugInfo] = Field(default_factory=list, description="Compounds with activity against pathogen targets")
    geographic_sequences: Optional[Dict[str, Any]] = Field(None, description="Country-specific sequence data")
    protein_alignments: Optional[List[Dict[str, Any]]] = Field(None, description="Protein variant alignments vs reference")
    variant_analysis: Optional[Dict[str, Any]] = Field(None, description="Country-specific protein variant analysis with mutation impact")
    host_targets: Optional[List[Dict[str, Any]]] = Field(None, description="Human host proteins involved in pathogen entry/replication")


class ProteinVariant(BaseModel):
    """A single protein variant with optional population data."""
    position: int = Field(..., description="Amino acid position")
    wild_type: str = Field(..., description="Wild-type residue")
    alternative: str = Field("", description="Alternative residue")
    consequence: str = Field("", description="Variant consequence")
    clinical: List[str] = Field(default_factory=list, description="Clinical significance")
    populations: List[Dict[str, Any]] = Field(default_factory=list, description="Population frequency data")
    source_id: str = Field("", description="dbSNP / ClinVar / GWAS identifier")
    source: str = Field("uniprot", description="Data source: uniprot / clinvar / gwas")
    disease_associations: List[str] = Field(default_factory=list, description="Associated diseases/traits")


class VariantReport(BaseModel):
    """Country/population-specific variant report for a protein."""
    uniprot_id: str
    gene: str = ""
    country: str = Field("", description="Country filter applied")
    total_variants: int = 0
    clinically_significant: int = 0
    clinvar_pathogenic: int = Field(0, description="ClinVar pathogenic/likely pathogenic count")
    gwas_associations: int = Field(0, description="GWAS Catalog association count")
    variants: List[ProteinVariant] = Field(default_factory=list)
    sources: List[str] = Field(default_factory=list, description="Data sources used")





# ═══════════════════════════════════════════════════════════════════════════
#  HTTP Client
# ═══════════════════════════════════════════════════════════════════════════
class HttpClient:
    """Thread-safe HTTP client with retries and exponential backoff."""

    _RETRYABLE = frozenset({429, 500, 502, 503, 504})

    def __init__(self, timeout: float = 10.0, retries: int = 5, backoff: float = 2.0) -> None:
        self._timeout = timeout
        self._retries = retries
        self._backoff = backoff
        self._session = requests.Session()
        self._session.headers.update({"User-Agent": USER_AGENT})

    def get(
        self, url: str, params: Optional[Dict[str, Any]] = None, *,
        retries: Optional[int] = None, timeout: Optional[float] = None,
    ) -> Optional[Any]:
        """GET request with retries."""
        return self._do("GET", url, params=params, retries=retries, timeout=timeout)

    def post(
        self, url: str, json_data: Optional[Dict[str, Any]] = None, *,
        retries: Optional[int] = None, timeout: Optional[float] = None,
    ) -> Optional[Any]:
        """POST request with retries."""
        return self._do("POST", url, json_data=json_data, retries=retries, timeout=timeout)

    def _do(
        self, method: str, url: str, *,
        params: Optional[Dict[str, Any]] = None,
        json_data: Optional[Dict[str, Any]] = None,
        retries: Optional[int] = None,
        timeout: Optional[float] = None,
    ) -> Optional[Any]:
        max_r = retries if retries is not None else self._retries
        tout = timeout if timeout is not None else self._timeout

        for attempt in range(max_r):
            try:
                if method == "GET":
                    resp = self._session.get(url, params=params, timeout=tout)
                else:
                    resp = self._session.post(url, json=json_data, timeout=tout)
                if resp.status_code == 204:
                    return None
                resp.raise_for_status()
                return resp.json()
            except requests.exceptions.RequestException as exc:
                status = getattr(getattr(exc, "response", None), "status_code", None)
                if attempt < max_r - 1 and status in self._RETRYABLE:
                    time.sleep(self._backoff * (2 ** attempt))
                    continue
                log.warning("Request failed: %s → %s", url, exc)
                return None
            except Exception as exc:
                log.error("Unexpected error for %s: %s", url, exc)
                return None
        return None

    def get_text(self, url: str, params: Optional[Dict[str, Any]] = None, *,
                 timeout: Optional[float] = None) -> Optional[str]:
        """GET returning raw text (for FASTA etc.)."""
        tout = timeout or self._timeout
        try:
            resp = self._session.get(url, params=params, timeout=tout)
            resp.raise_for_status()
            return resp.text
        except Exception as exc:
            log.warning("Text request failed: %s → %s", url, exc)
            return None


_http = HttpClient()


# ═══════════════════════════════════════════════════════════════════════════
#  SMILES Resolver (ChEMBL + PubChem)
# ═══════════════════════════════════════════════════════════════════════════
class SmilesResolver:
    """Resolves drug names to SMILES via ChEMBL (primary) → PubChem (fallback)."""

    @staticmethod
    def clean_drug_name(name: str) -> str:
        """Strip common salt suffixes."""
        cleaned = name.upper()
        for suffix in _SALT_SUFFIXES:
            cleaned = cleaned.replace(suffix, "").strip()
        return cleaned

    def get_smiles(self, drug_name: str) -> Tuple[Optional[str], str]:
        """Return ``(smiles, source)`` where source is 'chembl', 'pubchem', or 'none'."""
        if not drug_name:
            return None, "none"

        cleaned = self.clean_drug_name(drug_name)

        # 1) ChEMBL
        smiles = self._from_chembl(cleaned)
        if smiles:
            return (smiles, "chembl")

        # 2) PubChem fallback
        smiles = self._from_pubchem(cleaned)
        if smiles:
            return (smiles, "pubchem")

        return None, "none"

    @staticmethod
    def _from_chembl(name: str) -> Optional[str]:
        url = f"{CHEMBL_MOLECULE_API}/search?q={name}&format=json"
        data = _http.get(url, retries=1, timeout=5.0)
        if data and "molecules" in data and data["molecules"]:
            structs = data["molecules"][0].get("molecule_structures")
            if structs:
                return structs.get("canonical_smiles")
        return None

    @staticmethod
    def _from_pubchem(name: str) -> Optional[str]:
        """Query PubChem REST API for canonical SMILES by drug name."""
        url = f"{PUBCHEM_REST_API}/compound/name/{name}/property/CanonicalSMILES/JSON"
        data = _http.get(url, retries=1, timeout=5.0)
        if data and "PropertyTable" in data:
            props = data["PropertyTable"].get("Properties", [])
            if props:
                return props[0].get("CanonicalSMILES") or props[0].get("ConnectivitySMILES")
        return None

    @staticmethod
    def calculate_lipinski(smiles: str) -> Optional[LipinskiResult]:
        """Compute Lipinski Rule-of-Five properties via RDKit."""
        if not _HAS_RDKIT or not smiles:
            return None
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return None

        mw = Descriptors.MolWt(mol)
        logp = Descriptors.MolLogP(mol)
        hbd = Descriptors.NumHDonors(mol)
        hba = Descriptors.NumHAcceptors(mol)
        violations = sum([mw > 500, logp > 5, hbd > 5, hba > 10])

        return LipinskiResult(
            mw=round(mw, 2), logp=round(logp, 2),
            hbd=hbd, hba=hba,
            lipinski_violations=violations,
            pass_lipinski=violations <= 1,
        )

    @staticmethod
    def calculate_admet(smiles: str, lipinski: Optional[LipinskiResult] = None) -> Optional[ADMETProperties]:
        """Compute ADMET-related molecular descriptors and drug-likeness rule compliance.

        Rules implemented:
            - **Veber**: RotBonds ≤ 10, TPSA ≤ 140
            - **Egan**: TPSA ≤ 131.6, LogP ≤ 5.88 (GI absorption / BBB model)
            - **Ghose**: MW 160-480, LogP -0.4–5.6, atoms 20-70, MR 40-130
            - **Muegge**: MW 200-600, LogP -2–5, TPSA ≤ 150, rings ≤ 7, etc.
        """
        if not _HAS_RDKIT or not smiles:
            return None
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return None

        # Core descriptors
        mw = lipinski.mw if lipinski else round(Descriptors.MolWt(mol), 2)
        logp = lipinski.logp if lipinski else round(Descriptors.MolLogP(mol), 2)
        hbd = lipinski.hbd if lipinski else Descriptors.NumHDonors(mol)
        hba = lipinski.hba if lipinski else Descriptors.NumHAcceptors(mol)
        tpsa = round(Descriptors.TPSA(mol), 2)
        rot_bonds = Descriptors.NumRotatableBonds(mol)
        frac_csp3 = round(Descriptors.FractionCSP3(mol), 3)
        arom_rings = Descriptors.NumAromaticRings(mol)
        heavy_atoms = Lipinski.HeavyAtomCount(mol)
        mr = round(Crippen.MolMR(mol), 2)
        ring_count = Descriptors.RingCount(mol)

        # Absorption: Egan egg model (BOILED-Egg)
        gi_high = tpsa <= 131.6 and logp <= 5.88
        bbb = tpsa <= 79.0 and logp <= 3.0  # simplified BBB model

        # Drug-likeness rules
        veber = rot_bonds <= 10 and tpsa <= 140
        egan = tpsa <= 131.6 and logp <= 5.88
        ghose = 160 <= mw <= 480 and -0.4 <= logp <= 5.6 and 20 <= heavy_atoms <= 70 and 40 <= mr <= 130
        muegge = (200 <= mw <= 600 and -2 <= logp <= 5 and tpsa <= 150
                  and ring_count <= 7 and hba <= 10 and hbd <= 5 and rot_bonds <= 15)
        lipinski_pass = lipinski.pass_lipinski if lipinski else True

        rules_passed = sum([lipinski_pass, veber, egan, ghose, muegge])

        return ADMETProperties(
            tpsa=tpsa,
            gi_absorption="High" if gi_high else "Low",
            bbb_permeant=bbb,
            num_rotatable_bonds=rot_bonds,
            fraction_csp3=frac_csp3,
            num_aromatic_rings=arom_rings,
            heavy_atom_count=heavy_atoms,
            molar_refractivity=mr,
            veber_compliant=veber,
            egan_compliant=egan,
            ghose_compliant=ghose,
            muegge_compliant=muegge,
            drug_score=f"{rules_passed}/5",
        )

    @staticmethod
    def screen_toxicity(smiles: str) -> Optional[ToxicityResult]:
        """Run Tox21-style structural alert screening using RDKit's FilterCatalog.

        Screens for:
            - **PAINS** (Pan Assay Interference Compounds) — 480 substructure filters
            - **Brenk** — 105 unwanted substructure alerts
            - **hERG liability** — rule-based (LogP > 3.7 AND MW > 350)
            - **AMES mutagenicity** — aromatic amine / nitro group substructure check
        """
        if not _HAS_RDKIT or not smiles:
            return None
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return None

        alerts: List[ToxicityAlert] = []

        # ── PAINS Filter ──────────────────────────────────────────────────
        params_pains = FilterCatalogParams()
        params_pains.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
        cat_pains = FilterCatalog(params_pains)

        pains_count = 0
        for match in cat_pains.GetMatches(mol):
            pains_count += 1
            alerts.append(ToxicityAlert(
                filter_type="PAINS",
                name=match.GetDescription(),
                description="Pan-assay interference compound — may cause false positives in HTS",
            ))

        # ── Brenk Filter ──────────────────────────────────────────────────
        params_brenk = FilterCatalogParams()
        params_brenk.AddCatalog(FilterCatalogParams.FilterCatalogs.BRENK)
        cat_brenk = FilterCatalog(params_brenk)

        brenk_count = 0
        for match in cat_brenk.GetMatches(mol):
            brenk_count += 1
            alerts.append(ToxicityAlert(
                filter_type="Brenk",
                name=match.GetDescription(),
                description="Unwanted substructure for drug development (Brenk et al.)",
            ))

        # ── hERG Liability (Rule-based) ───────────────────────────────────
        mw = Descriptors.MolWt(mol)
        logp = Descriptors.MolLogP(mol)
        herg = logp > 3.7 and mw > 350
        if herg:
            alerts.append(ToxicityAlert(
                filter_type="Rule-based",
                name="hERG_liability",
                description=f"Potential hERG channel inhibition risk (LogP={logp:.1f} > 3.7, MW={mw:.0f} > 350)",
            ))

        # ── AMES Mutagenicity (Substructure-based) ────────────────────────
        ames_patterns = [
            ("[NH2]c1ccccc1", "Aromatic primary amine"),
            ("[NH]c1ccccc1", "Aromatic secondary amine"),
            ("[N+](=O)[O-]", "Nitro group"),
            ("[NH2]c1ccncc1", "Aminopyridine"),
        ]
        ames_risk = False
        for sma, label in ames_patterns:
            pattern = Chem.MolFromSmarts(sma)
            if pattern and mol.HasSubstructMatch(pattern):
                ames_risk = True
                alerts.append(ToxicityAlert(
                    filter_type="Rule-based",
                    name=f"AMES_{label.replace(' ', '_')}",
                    description=f"Potential AMES mutagenicity: {label} detected",
                ))

        # ── Risk level ────────────────────────────────────────────────────
        total_alerts = len(alerts)
        if total_alerts == 0:
            risk = "Low"
        elif total_alerts <= 2:
            risk = "Medium"
        else:
            risk = "High"

        return ToxicityResult(
            pains_alerts=pains_count,
            brenk_alerts=brenk_count,
            herg_risk=herg,
            ames_risk=ames_risk,
            alerts=alerts,
            risk_level=risk,
            is_clean=total_alerts == 0,
        )

    def resolve_drug(self, drug_name: str) -> Optional[DrugInfo]:
        """Full resolution: name → SMILES → Lipinski → ADMET → Toxicity.

        Returns None if no SMILES can be resolved.
        """
        smiles, source = self.get_smiles(drug_name)
        if not smiles:
            return None
        lipinski = self.calculate_lipinski(smiles)
        admet = self.calculate_admet(smiles, lipinski)
        toxicity = self.screen_toxicity(smiles)
        return DrugInfo(drug=drug_name, smiles=smiles, source=source,
                        lipinski=lipinski, admet=admet, toxicity=toxicity)


# ═══════════════════════════════════════════════════════════════════════════
#  Structure Client
# ═══════════════════════════════════════════════════════════════════════════
class StructureClient:
    """Protein structural data from UniProt, RCSB PDB, and AlphaFold."""

    @staticmethod
    def resolve_uniprot(gene_name: str) -> Optional[str]:
        """Resolve gene symbol → human UniProt accession."""
        for q in (
            f"gene_exact:{gene_name} AND organism_id:9606 AND reviewed:true",
            f"gene_exact:{gene_name} AND reviewed:true",
        ):
            data = _http.get(UNIPROT_SEARCH_API, params={"query": q, "fields": "accession,id", "format": "json", "size": 1})
            if data and data.get("results"):
                return data["results"][0]["primaryAccession"]

        log.warning("No UniProt ID for gene %s", gene_name)
        return None

    @staticmethod
    def fetch_uniprot_sequence(uniprot_id: str) -> Optional[str]:
        """Fetch canonical sequence."""
        data = _http.get(f"{UNIPROT_ENTRY_API}/{uniprot_id}?fields=sequence")
        if data and "sequence" in data:
            return data["sequence"]["value"]
        return None

    @staticmethod
    def search_pdb_entities(uniprot_id: str) -> List[Tuple[str, str]]:
        """Return [(pdb_id, entity_id), ...] linked to UniProt accession."""
        if not uniprot_id:
            return []
        query_body = {
            "query": {
                "type": "terminal", "service": "text",
                "parameters": {
                    "attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
                    "operator": "exact_match", "value": uniprot_id,
                },
            },
            "return_type": "polymer_entity",
            "request_options": {"return_all_hits": True},
        }
        hits: List[Tuple[str, str]] = []
        data = _http.post(RCSB_SEARCH_API, json_data=query_body)
        if data and "result_set" in data:
            for entry in data["result_set"]:
                ident = entry["identifier"]
                if "_" in ident:
                    pid, eid = ident.split("_", 1)
                    hits.append((pid, eid))
        return hits

    @staticmethod
    def fetch_pdb_sequence(pdb_id: str, entity_id: str) -> Optional[str]:
        """Fetch polymer entity sequence."""
        data = _http.get(f"{RCSB_ENTITY_API}/{pdb_id}/{entity_id}")
        if data and "entity_poly" in data:
            return data["entity_poly"].get("pdbx_seq_one_letter_code")
        return None

    @staticmethod
    def fetch_structure_metadata(pdb_ids: List[str]) -> List[PDBStructure]:
        """Batch GraphQL to get PDB metadata."""
        if not pdb_ids:
            return []
        gql = """
        query GetStructures($ids: [String!]!) {
          entries(entry_ids: $ids) {
            rcsb_id
            struct { title }
            exptl { method }
            rcsb_entry_info { resolution_combined }
          }
        }
        """
        results: List[PDBStructure] = []
        data = _http.post(RCSB_GRAPHQL_API, json_data={"query": gql, "variables": {"ids": pdb_ids}})
        if data and "data" in data and "entries" in data["data"]:
            for entry in data["data"]["entries"]:
                if not entry:
                    continue
                methods = entry.get("exptl") or []
                res_info = entry.get("rcsb_entry_info") or {}
                resolution = res_info["resolution_combined"][0] if res_info.get("resolution_combined") else -1.0
                results.append(PDBStructure(
                    id=entry["rcsb_id"],
                    title=(entry.get("struct") or {}).get("title", "N/A"),
                    method=methods[0]["method"] if methods else "N/A",
                    resolution=resolution,
                ))
        return results

    def analyze(self, gene_name: str, limit: int = 50) -> Optional[StructuralData]:
        """Full pipeline: gene → UniProt → PDB → rank → StructuralData."""
        log.info("Resolving gene '%s' → UniProt …", gene_name)
        uniprot_id = self.resolve_uniprot(gene_name)
        if not uniprot_id:
            return None

        log.info("UniProt %s — searching RCSB PDB …", uniprot_id)
        entity_hits = self.search_pdb_entities(uniprot_id)

        # Build candidate pool (3× limit)
        pool_limit = limit * 3
        pdb_map: Dict[str, str] = {}
        for pid, eid in entity_hits:
            if pid not in pdb_map:
                pdb_map[pid] = eid
                if len(pdb_map) >= pool_limit:
                    break

        candidate_ids = list(pdb_map.keys())
        log.info("Fetched %d candidates (pool %d). Ranking …", len(candidate_ids), pool_limit)

        pool_details = self.fetch_structure_metadata(candidate_ids)

        pool_seqs: Dict[str, str] = {}
        for pid in candidate_ids:
            seq = self.fetch_pdb_sequence(pid, pdb_map[pid])
            if seq and "(UNK)" not in seq:
                pool_seqs[pid] = seq

        # Rank: longest coverage first, best resolution second
        def _key(s: PDBStructure) -> Tuple[int, float]:
            sl = len(pool_seqs.get(s.id, ""))
            rv = float(s.resolution) if s.resolution > 0 else 999.0
            return (-sl, rv)

        pool_details.sort(key=_key)
        final = pool_details[:limit]
        final_ids = {s.id for s in final}

        log.info("Selected top %d from %d candidates.", len(final), len(candidate_ids))

        sequences: Dict[str, Any] = {"pdb": {pid: pool_seqs[pid] for pid in final_ids if pid in pool_seqs}}
        uniprot_seq = self.fetch_uniprot_sequence(uniprot_id)
        if uniprot_seq:
            sequences["uniprot"] = uniprot_seq

        return StructuralData(
            symbol=gene_name, gene=gene_name, uniprot_id=uniprot_id,
            pdb_count=len({h[0] for h in entity_hits}),
            structures=final, sequences=sequences,
            alphafold_url=ALPHAFOLD_URL_TPL.format(uniprot_id),
        )


# ═══════════════════════════════════════════════════════════════════════════
#  OpenTargets Client
# ═══════════════════════════════════════════════════════════════════════════
class OpenTargetsClient:
    """Interface to the OpenTargets Platform GraphQL API."""

    def __init__(self) -> None:
        self._smiles = SmilesResolver()

    @staticmethod
    def _src_label(sid: str) -> str:
        return _SOURCE_LABELS.get(sid, f"OpenTargets - {sid.replace('_', ' ').title()}")

    def _gql(self, query: str, variables: Optional[Dict[str, Any]] = None) -> Optional[Any]:
        return _http.post(OPENTARGETS_API, json_data={"query": query, "variables": variables})

    def _fmt_scores(self, raw: List[Dict[str, Any]], top_n: int = 2) -> List[DatatypeScore]:
        s = sorted(raw, key=lambda x: x["score"], reverse=True)[:top_n]
        return [DatatypeScore(id=self._src_label(x["id"]), score=f"{x['score']*100:.1f}%") for x in s]

    # ── Search ────────────────────────────────────────────────────────────
    def search(self, name: str, limit: int = 10) -> List[Dict[str, Any]]:
        """Search OpenTargets for disease/target entities."""
        q = """
        query Search($q: String!, $size: Int!) {
            search(queryString: $q, entityNames:["disease","target"], page:{index:0,size:$size}) {
                hits { id name entity object { ... on Target { approvedSymbol approvedName synonyms { label } } } }
            }
        }
        """
        log.info("Searching OpenTargets for '%s' …", name)
        data = self._gql(q, {"q": name, "size": limit})
        if data:
            return (data.get("data") or {}).get("search", {}).get("hits", [])
        return []

    # ── Disease → Targets ─────────────────────────────────────────────────
    def get_targets(self, efo_id: str, limit: int = 50) -> Tuple[List[TargetSummary], str]:
        """Fetch disease-associated targets. Returns (targets, description)."""
        q = """
        query GetTargets($efoId: String!, $size: Int!) {
            disease(efoId: $efoId) {
                name description
                associatedTargets(page:{size:$size,index:0}) {
                    rows { target { id approvedSymbol approvedName } score datatypeScores { id score } }
                }
            }
        }
        """
        data = self._gql(q, {"efoId": efo_id, "size": limit})
        if not data or not (data.get("data") or {}).get("disease"):
            return [], "N/A"

        disease = data["data"]["disease"]
        desc = disease.get("description", "N/A")
        targets = []
        for row in disease["associatedTargets"]["rows"][:limit]:
            t = row["target"]
            targets.append(TargetSummary(
                id=t["id"], symbol=t["approvedSymbol"], name=t["approvedName"],
                score=f"{row.get('score',0)*100:.1f}%",
                datatypeScores=self._fmt_scores(row.get("datatypeScores", [])),
            ))
        return targets, desc

    # ── Target → Diseases ─────────────────────────────────────────────────
    def get_diseases(self, ensembl_id: str, limit: int = 50) -> List[DiseaseSummary]:
        """Fetch target-associated diseases."""
        q = """
        query GetDiseases($eid: String!, $size: Int!) {
            target(ensemblId: $eid) {
                associatedDiseases(page:{size:$size,index:0}) {
                    rows { disease { id name } score datatypeScores { id score } }
                }
            }
        }
        """
        data = self._gql(q, {"eid": ensembl_id, "size": limit})
        if not data or not (data.get("data") or {}).get("target"):
            return []
        results = []
        for row in data["data"]["target"]["associatedDiseases"]["rows"][:limit]:
            d = row["disease"]
            results.append(DiseaseSummary(
                name=d["name"], id=d["id"],
                score=f"{row.get('score',0)*100:.1f}%",
                datatypeScores=self._fmt_scores(row.get("datatypeScores", [])),
            ))
        return results

    # ── Known drugs ───────────────────────────────────────────────────────
    def get_drugs(self, entity_id: str, limit: int = 50, show_progress: bool = False) -> List[DrugInfo]:
        """Fetch known drugs enriched with SMILES + Lipinski (ChEMBL → PubChem).

        Updated for OpenTargets API 26.03+: knownDrugs removed,
        replaced by drugAndClinicalCandidates / maximumClinicalStage.
        """
        q = """
        query GetDrugs($eid: String!) {
            target(ensemblId: $eid) {
                drugAndClinicalCandidates { count rows { maxClinicalStage drug { name drugType description maximumClinicalStage } } }
            }
        }
        """
        data = self._gql(q, {"eid": entity_id})
        if not data or not (data.get("data") or {}).get("target"):
            return []

        known = (data["data"]["target"].get("drugAndClinicalCandidates") or {}).get("rows", [])

        # De-duplicate
        seen: set[str] = set()
        unique: List[Dict[str, Any]] = []
        for row in known:
            n = row["drug"]["name"]
            if n not in seen:
                seen.add(n)
                unique.append(row)

        candidates = unique[:int(limit * 1.5)] if len(unique) > limit else unique

        def _enrich(row: Dict[str, Any]) -> Optional[DrugInfo]:
            name = row["drug"]["name"]
            drug_type = (row["drug"].get("drugType") or "unknown").lower().replace("_", " ")
            description = row["drug"].get("description") or ""
            # Use maxClinicalStage from row level (preferred) or drug level
            phase = row.get("maxClinicalStage") or row["drug"].get("maximumClinicalStage")

            try:
                info = self._smiles.resolve_drug(name)
            except Exception:
                info = None
            if info:
                info.phase = phase
                info.drug_type = drug_type
                info.description = description
                info.category = classify_drug_category(name, drug_type, description, info.smiles)
                return info

            # Even without SMILES, include the drug with its type info
            cat = classify_drug_category(name, drug_type, description)
            return DrugInfo(
                drug=name, drug_type=drug_type, category=cat, smiles=None,
                phase=phase, description=description, source="opentargets",
            )

        results: List[DrugInfo] = []
        pbar = tqdm(total=min(limit, len(candidates)), desc="    💊 Drugs", leave=False, disable=not show_progress)
        with ThreadPoolExecutor(max_workers=5) as pool:
            futs = {pool.submit(_enrich, r): r["drug"]["name"] for r in candidates}
            for fut in as_completed(futs):
                try:
                    res = fut.result()
                    if res:
                        results.append(res)
                        pbar.update(1)
                        if len(results) >= limit:
                            pool.shutdown(wait=False, cancel_futures=True)
                            break
                except Exception as exc:
                    log.debug("Drug enrichment error: %s", exc)
        pbar.close()
        return results

    # ── Scout ─────────────────────────────────────────────────────────────
    def scout(self, query_term: str, limit_targets: int = 50, limit_diseases: int = 50) -> Dict[str, Any]:
        """Resolve query → fetch entity data."""
        hits = self.search(query_term, limit=10)
        if not hits:
            return {"error": f"No entity found for '{query_term}'"}

        match: Optional[Dict[str, Any]] = None
        for h in hits:
            if h["name"].lower() == query_term.lower():
                match = h
                break
        if not match:
            for h in hits:
                sym = (h.get("object") or {}).get("approvedSymbol")
                if sym and sym.upper() == query_term.upper():
                    match = h
                    break
        if not match:
            if len(hits) > 1:
                return {
                    "ambiguous": True, "query": query_term,
                    "candidates": [{"name": h["name"], "type": h["entity"], "id": h["id"],
                                    "symbol": (h.get("object") or {}).get("approvedSymbol")} for h in hits],
                }
            match = hits[0]

        etype = match["entity"]
        eid = match["id"]
        sym = (match.get("object") or {}).get("approvedSymbol") if etype == "target" else None
        synonyms = [s["label"] for s in (match.get("object") or {}).get("synonyms", [])] if etype == "target" else []

        result: Dict[str, Any] = {
            "query_info": QueryInfo(type=etype, id=eid, name=match["name"], symbol=sym, unique_id=eid, alternative_names=synonyms).model_dump(),
        }

        if etype == "disease":
            targets, desc = self.get_targets(eid, limit=limit_targets)
            result["description"] = desc
            result["associated_targets"] = [t.model_dump() for t in targets]
            result["known_drugs"] = [d.model_dump() for d in self.get_drugs(eid, limit=50)]
        elif etype == "target":
            result["associated_diseases"] = [d.model_dump() for d in self.get_diseases(eid, limit=limit_diseases)]
            result["known_drugs"] = [d.model_dump() for d in self.get_drugs(eid, limit=50)]

        return result


# ═══════════════════════════════════════════════════════════════════════════
#  Variant Client (UniProt + ClinVar + GWAS Catalog + NCBI Virus)
# ═══════════════════════════════════════════════════════════════════════════
class VariantClient:
    """Fetches protein variants and geographic pathogen sequence data.

    Sources:
        - UniProt Proteins API — human protein variants with population frequencies
        - ClinVar (NCBI) — pathogenic / likely pathogenic clinical variants
        - GWAS Catalog (EBI) — genome-wide association study hits
        - NCBI Datasets Virus API — pathogen sequences filtered by country
    """



    def get_variants(
        self, uniprot_id: str, *, gene: str = "", country: str = "", limit: int = 50,
    ) -> Optional[VariantReport]:
        """Fetch protein variants from UniProt Proteins API.

        If *country* is specified, filter by population frequencies relevant
        to that geographic region.
        """
        log.info("🧬 Fetching variants for %s%s …", uniprot_id, f" (country={country})" if country else "")

        data = _http.get(
            f"{UNIPROT_VARIATION_API}/{uniprot_id}",
        )
        if not data or "features" not in data:
            return None

        all_feats = data["features"]


        variants: List[ProteinVariant] = []
        clinical_count = 0

        for feat in all_feats:
            if feat.get("type") != "VARIANT":
                continue

            pop_freqs = feat.get("populationFrequencies", [])
            clin_sigs = [cs.get("type", "") for cs in feat.get("clinicalSignificances", [])]

            # Filter population data to relevant ones
            filtered_pops = []
            for pf in pop_freqs:
                pop_name = pf.get("populationName", "")
                filtered_pops.append({
                    "population": pop_name,
                    "frequency": pf.get("frequency"),
                    "source": pf.get("source", ""),
                })

            if clin_sigs:
                clinical_count += 1

            xrefs = feat.get("xrefs", [])
            src_id = xrefs[0].get("id", "") if xrefs else ""

            variants.append(ProteinVariant(
                position=int(feat.get("begin", 0)),
                wild_type=feat.get("wildType", ""),
                alternative=feat.get("alternativeSequence", ""),
                consequence=feat.get("consequenceType", ""),
                clinical=clin_sigs,
                populations=filtered_pops,
                source_id=src_id,
            ))

            if len(variants) >= limit:
                break

        # Sort: clinical variants first, then by position
        variants.sort(key=lambda v: (0 if v.clinical else 1, v.position))

        # ── ClinVar: pathogenic / likely pathogenic ──────────────────
        clinvar_variants = self._get_clinvar_pathogenic(gene or uniprot_id, limit=20)
        clinvar_count = len(clinvar_variants)
        variants.extend(clinvar_variants)

        # ── GWAS Catalog ──────────────────────────────────────────
        gwas_variants = self._get_gwas_associations(gene or uniprot_id, limit=15)
        gwas_count = len(gwas_variants)
        variants.extend(gwas_variants)

        sources_used = ["UniProt"]
        if clinvar_count:
            sources_used.append("ClinVar")
        if gwas_count:
            sources_used.append("GWAS Catalog")

        return VariantReport(
            uniprot_id=uniprot_id, gene=gene, country=country,
            total_variants=len(all_feats),
            clinically_significant=clinical_count,
            clinvar_pathogenic=clinvar_count,
            gwas_associations=gwas_count,
            variants=variants[:limit],
            sources=sources_used,
        )

    # ── ClinVar (NCBI E-Utilities) ───────────────────────────────────────
    def _get_clinvar_pathogenic(self, gene: str, limit: int = 20) -> List[ProteinVariant]:
        """Fetch pathogenic / likely pathogenic variants from ClinVar."""
        log.info("🏥 Fetching ClinVar pathogenic variants for %s …", gene)

        # Step 1: Search for pathogenic variant IDs
        search_data = _http.get(
            f"{NCBI_EUTILS_BASE}/esearch.fcgi",
            params={
                "db": "clinvar",
                "term": f"{gene}[gene] AND (pathogenic[clinical_significance] OR likely_pathogenic[clinical_significance])",
                "retmax": limit, "retmode": "json",
            },
        )
        if not search_data:
            return []

        ids = (search_data.get("esearchresult") or {}).get("idlist", [])
        if not ids:
            return []

        # Step 2: Fetch summaries
        summ_data = _http.get(
            f"{NCBI_EUTILS_BASE}/esummary.fcgi",
            params={"db": "clinvar", "id": ",".join(ids), "retmode": "json"},
        )
        if not summ_data or "result" not in summ_data:
            return []

        results: List[ProteinVariant] = []
        for uid in ids:
            entry = summ_data["result"].get(uid, {})
            if not entry or isinstance(entry, str):
                continue

            title = entry.get("title", "")
            clin_sig = (entry.get("clinical_significance") or {}).get("description", "")

            # Only keep pathogenic / likely pathogenic
            sig_lower = clin_sig.lower()
            if "pathogenic" not in sig_lower:
                continue

            # Extract position and change from title: e.g. "NM_005228.5(EGFR):c.2573T>G (p.Leu858Arg)"
            pos = 0
            wt, alt = "", ""
            if "(p." in title:
                prot_change = title.split("(p.")[-1].rstrip(")")
                # e.g. "Leu858Arg"
                if len(prot_change) > 3:
                    wt = prot_change[:3]
                    alt = prot_change[-3:] if len(prot_change) >= 6 else prot_change[3:]
                    # Try to extract position number
                    digits = "".join(c for c in prot_change[3:] if c.isdigit())
                    pos = int(digits) if digits else 0

            # Disease traits
            traits = [t.get("trait_name", "") for t in entry.get("trait_set", []) if t.get("trait_name")]

            results.append(ProteinVariant(
                position=pos, wild_type=wt, alternative=alt,
                consequence="pathogenic",
                clinical=[clin_sig],
                source_id=f"ClinVar:{uid}",
                source="clinvar",
                disease_associations=traits,
            ))

        log.info("  ClinVar: %d pathogenic variants found", len(results))
        return results

    # ── GWAS Catalog (EBI REST) ────────────────────────────────────────
    def _get_gwas_associations(self, gene: str, limit: int = 15) -> List[ProteinVariant]:
        """Fetch GWAS Catalog SNPs associated with a gene."""
        log.info("🧬 Fetching GWAS associations for %s …", gene)

        data = _http.get(
            f"{GWAS_CATALOG_API}/singleNucleotidePolymorphisms/search/findByGene",
            params={"geneName": gene},
        )
        if not data:
            return []

        snps = (data.get("_embedded") or {}).get("singleNucleotidePolymorphisms", [])
        if not snps:
            return []

        results: List[ProteinVariant] = []
        seen_rs: set[str] = set()

        for snp in snps[:limit * 2]:  # fetch extra, deduplicate
            rsid = snp.get("rsId", "")
            if not rsid or rsid in seen_rs:
                continue
            seen_rs.add(rsid)

            # Genomic position
            locs = snp.get("locations", [])
            pos = int(locs[0].get("chromosomePosition", 0)) if locs else 0

            # Risk allele and trait from genomicContexts
            func = snp.get("functionalClass", "")

            # Get associated traits from linked associations
            traits: List[str] = []
            risk_allele = ""
            for link in snp.get("_links", {}).values():
                if isinstance(link, dict) and "associations" in str(link.get("href", "")):
                    # Too slow to follow links; use top-level data
                    pass

            results.append(ProteinVariant(
                position=pos, wild_type="", alternative=risk_allele,
                consequence=func or "GWAS association",
                source_id=rsid,
                source="gwas",
                disease_associations=traits,
            ))

            if len(results) >= limit:
                break

        log.info("  GWAS: %d SNP associations found", len(results))
        return results

    def get_pathogen_sequences_by_country(
        self, taxonomy_id: int, country: str, limit: int = 5,
    ) -> Optional[Dict[str, Any]]:
        """Query NCBI Nucleotide (Entrez) for pathogen sequences from a specific country."""
        if not country:
            return None

        log.info("🌍 Searching NCBI Nucleotide for taxid=%d sequences from %s …", taxonomy_id, country)

        # Step 1: Search for sequence IDs
        search_data = _http.get(
            f"{NCBI_EUTILS_BASE}/esearch.fcgi",
            params={
                "db": "nucleotide",
                "term": f"txid{taxonomy_id}[Organism] AND {country}[country]",
                "retmax": limit, "retmode": "json",
            },
        )
        if not search_data:
            return {"country": country, "sequences_found": 0, "sequences": []}

        es_result = search_data.get("esearchresult", {})
        total_count = int(es_result.get("count", 0))
        ids = es_result.get("idlist", [])
        if not ids:
            return {"country": country, "sequences_found": 0, "total_available": total_count, "sequences": []}

        # Step 2: Fetch summaries
        summ_data = _http.get(
            f"{NCBI_EUTILS_BASE}/esummary.fcgi",
            params={"db": "nucleotide", "id": ",".join(ids[:limit]), "retmode": "json"},
        )
        if not summ_data or "result" not in summ_data:
            return {"country": country, "sequences_found": len(ids), "total_available": total_count, "sequences": []}

        sequences = []
        for uid in ids[:limit]:
            entry = summ_data["result"].get(uid, {})
            if not entry or isinstance(entry, str):
                continue
            sequences.append({
                "accession": entry.get("caption", ""),
                "title": entry.get("title", ""),
                "length": entry.get("slen", 0),
                "create_date": entry.get("createdate", ""),
                "update_date": entry.get("updatedate", ""),
                "organism": entry.get("organism", ""),
                "strain": entry.get("strain", ""),
            })

        return {
            "country": country,
            "sequences_found": len(sequences),
            "total_available": total_count,
            "sequences": sequences,
        }


# ═══════════════════════════════════════════════════════════════════════════
#  Pathogen Client (UniProt Taxonomy + Proteome)
# ═══════════════════════════════════════════════════════════════════════════
class PathogenClient:
    """Identifies and profiles pathogens via UniProt taxonomy and proteome data."""

    def __init__(self, struct_client: StructureClient, smiles_resolver: SmilesResolver, variant_client: VariantClient) -> None:
        self._struct = struct_client
        self._smiles = smiles_resolver
        self._variant = variant_client

    def search_taxonomy(self, query: str, limit: int = 5) -> List[Dict[str, Any]]:
        """Search UniProt taxonomy for organisms matching the query.

        Results are ranked by relevance:
          1. Scientific name starts with the query
          2. Common name matches the query
          3. Shorter scientific names (more specific) preferred
          4. Names with strain/isolate info ranked lower
        """
        data = _http.get(
            UNIPROT_TAX_API,
            params={"query": query, "fields": "id,scientific_name,common_name,lineage", "size": max(limit, 10), "format": "json"},
        )
        if not data or "results" not in data:
            return []

        results = data["results"]
        ql = query.lower().strip()

        # Known vector genera — these carry pathogens but are NOT the causative organisms
        _VECTOR_GENERA = (
            "anopheles", "aedes", "culex", "ixodes", "dermacentor",
            "amblyomma", "rhipicephalus", "phlebotomus", "lutzomyia",
            "simulium", "glossina", "triatoma",  # mosquitoes, ticks, sandflies, tsetse, kissing bugs
        )
        _VECTOR_LINEAGE_KEYWORDS = (
            "insecta", "arthropoda", "arachnida", "diptera", "ixodida",
            "hemiptera", "siphonaptera",  # fleas
        )

        def _relevance(org: Dict[str, Any]) -> Tuple[int, int, int]:
            """Lower score = better match."""
            sci = org.get("scientificName", "").lower().strip()
            common = org.get("commonName", "").lower().strip()
            lineage_names = [l.get("scientificName", "").lower() for l in org.get("lineage", [])]
            lineage_str = " ".join(lineage_names)

            # Priority 1: scientific name starts with query (e.g., "Marburg" → "Marburg marburgvirus")
            starts = 0 if sci.startswith(ql) or ql.startswith(sci.split("(")[0].strip()) else 1

            # Priority 2: common name match
            common_match = 0 if ql in common else 1

            # Priority 3: prefer shorter names (more specific, less strain info)
            # Penalize names containing "(strain", "(isolate", "(A/" which are substrains
            length_penalty = len(sci)
            if "(" in sci:
                length_penalty += 200  # penalize strain-specific entries
            if "paramecium" in sci or "influenza a virus (a/" in sci:
                length_penalty += 500  # penalize unrelated viruses named after locations

            # CRITICAL: Penalize vectors (mosquitoes, ticks, etc.) — they carry disease but are NOT the pathogen
            genus = sci.split()[0] if sci else ""
            if genus in _VECTOR_GENERA:
                length_penalty += 10000  # massive penalty
            if any(vl in lineage_str for vl in _VECTOR_LINEAGE_KEYWORDS):
                length_penalty += 10000

            # Boost actual pathogens (viruses, bacteria, parasites)
            _PATHOGEN_LINEAGE = ("viruses", "bacteria", "apicomplexa", "fungi", "kinetoplastea",
                                 "plasmodium", "leishmania", "trypanosoma", "schistosoma")
            if any(pl in lineage_str for pl in _PATHOGEN_LINEAGE):
                length_penalty -= 500  # boost

            return (starts, common_match, length_penalty)

        results.sort(key=_relevance)
        return results[:limit]

    def get_proteome(self, taxonomy_id: int, limit: int = 15, reviewed_only: bool = True) -> Tuple[List[Dict[str, Any]], str]:
        """Fetch proteins for an organism.

        Returns ``(proteins, review_status)`` where *review_status* is
        ``'reviewed'`` or ``'unreviewed'``.

        When *reviewed_only* is True (default), tries Swiss-Prot first.
        If zero reviewed proteins are found, automatically falls back to
        unreviewed (TrEMBL) entries so that emerging pathogens still
        return protein sequences.
        """
        # 1) Try reviewed (Swiss-Prot)
        data = _http.get(
            UNIPROT_SEARCH_API,
            params={
                "query": f"organism_id:{taxonomy_id} AND reviewed:true",
                "fields": "accession,gene_names,protein_name,length,sequence",
                "size": limit, "format": "json",
            },
        )
        if data and data.get("results"):
            return data["results"], "reviewed"

        # 2) Fallback: unreviewed (TrEMBL) — ensures emerging pathogens still return sequences
        if reviewed_only:
            log.info("No reviewed proteins for taxid=%d — falling back to unreviewed …", taxonomy_id)
            data = _http.get(
                UNIPROT_SEARCH_API,
                params={
                    "query": f"organism_id:{taxonomy_id}",
                    "fields": "accession,gene_names,protein_name,length,sequence",
                    "size": limit, "format": "json",
                },
            )
            if data and data.get("results"):
                return data["results"], "unreviewed"

        return [], "none"

    def _search_chembl_compounds(self, organism_name: str, limit: int = 10) -> List[DrugInfo]:
        """Search ChEMBL for compounds with activity against the pathogen."""
        # Search for ChEMBL targets matching the organism
        url = f"{CHEMBL_TARGET_API}?q={organism_name}&format=json&limit=5"
        data = _http.get(url, retries=1, timeout=8.0)
        if not data or "targets" not in data:
            return []

        # Collect ChEMBL target IDs for the pathogen
        chembl_ids = []
        for t in data["targets"]:
            if t.get("target_chembl_id"):
                chembl_ids.append(t["target_chembl_id"])

        if not chembl_ids:
            return []

        # Fetch activities for those targets (pChEMBL ≥ 5 = active)
        drugs: List[DrugInfo] = []
        seen_names: set[str] = set()
        for cid in chembl_ids[:3]:  # limit to top-3 targets
            act_url = f"{CHEMBL_ACTIVITY_API}?target_chembl_id={cid}&pchembl_value__gte=5&format=json&limit=10"
            act_data = _http.get(act_url, retries=1, timeout=8.0)
            if not act_data or "activities" not in act_data:
                continue
            for act in act_data["activities"]:
                name = act.get("molecule_pref_name") or act.get("molecule_chembl_id", "Unknown")
                smiles = act.get("canonical_smiles")
                if not smiles or name in seen_names:
                    continue
                seen_names.add(name)
                lipinski = self._smiles.calculate_lipinski(smiles)
                admet = self._smiles.calculate_admet(smiles, lipinski)
                toxicity = self._smiles.screen_toxicity(smiles)
                drugs.append(DrugInfo(
                    drug=name, smiles=smiles, source="chembl",
                    category=classify_drug_category(name, "small molecule", "", smiles),
                    phase=None, lipinski=lipinski, admet=admet, toxicity=toxicity,
                ))
                if len(drugs) >= limit:
                    return drugs
        return drugs

    @staticmethod
    def _parse_fasta(text: str) -> List[Tuple[str, str]]:
        """Parse FASTA text → [(header, sequence), ...]."""
        entries: List[Tuple[str, str]] = []
        header, seqlines = "", []
        for line in text.strip().splitlines():
            if line.startswith(">"):
                if header:
                    entries.append((header, "".join(seqlines)))
                header = line[1:].strip()
                seqlines = []
            else:
                seqlines.append(line.strip())
        if header:
            entries.append((header, "".join(seqlines)))
        return entries

    def _compare_protein_variants(
        self, tax_id: int, proteins: List, country: str,
    ) -> List[Dict[str, Any]]:
        """For each protein, fetch curated pathogenic/disease variants from UniProt Variation API.

        Returns: for each protein with variants:
          - wild_type_sequence (full)
          - list of pathogenic variants, each with position, mutation, clinical significance,
            and the full mutant_sequence (wild-type with that mutation applied).
        """
        results: List[Dict[str, Any]] = []

        for prot in proteins[:5]:
            gene = prot.gene if hasattr(prot, 'gene') else prot.get("gene", "")
            ref_seq = prot.sequence if hasattr(prot, 'sequence') else prot.get("sequence", "")
            acc = prot.accession if hasattr(prot, 'accession') else prot.get("accession", "")
            pname = prot.protein_name if hasattr(prot, 'protein_name') else prot.get("protein_name", "")

            if not ref_seq or not acc:
                continue

            # Query UniProt Variation API for curated variants
            var_data = _http.get(f"{UNIPROT_VARIATION_API}/{acc}", timeout=15.0)
            if not var_data or "features" not in var_data:
                continue

            # Filter for pathogenic / disease / dangerous variants
            _PATHOGENIC_KEYWORDS = {
                "pathogenic", "likely pathogenic", "disease", "drug resistance",
                "loss of function", "gain of function", "deleterious",
            }
            dangerous_variants = []

            for feat in var_data["features"]:
                clin_sigs = feat.get("clinicalSignificances") or []
                descriptions = feat.get("descriptions") or []
                association = feat.get("association") or []

                # Check if any clinical significance is pathogenic/disease
                is_pathogenic = False
                sig_label = ""
                for cs in clin_sigs:
                    sig_text = (cs.get("type") or "").lower()
                    if any(kw in sig_text for kw in _PATHOGENIC_KEYWORDS):
                        is_pathogenic = True
                        sig_label = cs.get("type", "")
                        break

                # Also check disease associations
                disease_name = ""
                for assoc in association:
                    dname = assoc.get("name", "")
                    if dname:
                        is_pathogenic = True
                        disease_name = dname
                        break

                # Also check description for "pathogenic" keywords
                desc_text = ""
                for d in descriptions:
                    val = d.get("value", "")
                    if val:
                        desc_text = val
                        if any(kw in val.lower() for kw in _PATHOGENIC_KEYWORDS):
                            is_pathogenic = True

                if not is_pathogenic:
                    continue

                # Extract position and mutation
                begin = feat.get("begin")
                end = feat.get("end")
                wild = feat.get("wildType", "")
                alt = feat.get("alternativeSequence", "")

                if not begin or not wild:
                    continue

                pos = int(begin)

                # Generate mutant sequence
                mutant_seq = ""
                if alt and pos <= len(ref_seq):
                    seq_list = list(ref_seq)
                    # For single-position substitutions
                    if begin == end and len(alt) == 1:
                        seq_list[pos - 1] = alt
                    mutant_seq = "".join(seq_list)

                dangerous_variants.append({
                    "position": pos,
                    "wild_type_aa": wild,
                    "mutant_aa": alt or "deleted",
                    "change": f"{wild}{pos}{alt}" if alt else f"{wild}{pos}del",
                    "clinical_significance": sig_label or "Disease-associated",
                    "disease": disease_name,
                    "description": desc_text,
                    "mutant_sequence": mutant_seq,
                })

            if dangerous_variants:
                results.append({
                    "gene": gene,
                    "protein_name": pname,
                    "accession": acc,
                    "wild_type_sequence": ref_seq,
                    "total_pathogenic_variants": len(dangerous_variants),
                    "pathogenic_variants": dangerous_variants,
                })

        return results


# ─────────────────────────────────────────────────────────────────────────
#  Country-Specific Pathogen Variant Analysis  (NEW)
# ─────────────────────────────────────────────────────────────────────────
def _get_validated_drug_targets(
    pathogen_name: str, taxonomy_id: int,
) -> List[Dict[str, Any]]:
    """Identify TOP validated drug targets for a pathogen using REAL APIs only.

    Sources (in order):
    1. ChEMBL Target API — finds targets with validated bioactive compounds
    2. UniProt reviewed proteins — key enzymes/proteins for the pathogen
    3. RCSB PDB — finds structures with bound ligands/inhibitors

    NO Gemini dependency. Returns list of dicts with accession, gene, protein_name.
    """
    validated_targets = []
    seen_accessions: set = set()

    # ── Source 1: ChEMBL — find SINGLE PROTEIN targets ────────────────
    log.info("🔬 Searching ChEMBL for drug targets of %s …", pathogen_name)
    chembl_genes: set = set()
    try:
        # Search ChEMBL with multiple terms to find protein-level targets
        search_terms = [pathogen_name]
        # Add genus name for broader search (e.g. "Plasmodium" from "Plasmodium falciparum")
        parts = pathogen_name.split()
        if len(parts) >= 2:
            search_terms.append(parts[0])  # genus

        for search_term in search_terms:
            url = f"{CHEMBL_TARGET_API}?q={search_term}&format=json&limit=50"
            data = _http.get(url, retries=2, timeout=15.0)
            if not data or "targets" not in data:
                continue
            for t in data["targets"]:
                target_type = (t.get("target_type") or "").upper()
                organism = (t.get("organism") or "").lower()

                # Accept SINGLE PROTEIN targets from this organism
                if target_type != "SINGLE PROTEIN":
                    continue
                # Check organism relevance: at least genus must match
                genus = pathogen_name.split()[0].lower() if pathogen_name else ""
                if genus and genus not in organism:
                    continue

                pref_name = t.get("pref_name", "")
                chembl_id = t.get("target_chembl_id", "")

                # Get UniProt components
                components = t.get("target_components", [])
                for comp in components:
                    acc = comp.get("accession", "")
                    if not acc or acc in seen_accessions:
                        continue

                    seen_accessions.add(acc)
                    gene_syns = comp.get("target_component_synonyms", [])
                    gene = ""
                    for syn in gene_syns:
                        if syn.get("syn_type") == "GENE_SYMBOL":
                            gene = syn.get("component_synonym", "")
                            break
                    if not gene:
                        gene = pref_name.split()[0] if pref_name else acc

                    chembl_genes.add(gene.upper())
                    validated_targets.append({
                        "accession": acc,
                        "gene": gene,
                        "protein_name": pref_name,
                        "length": 0,
                        "sequence": "",
                        "source": "chembl",
                        "chembl_id": chembl_id,
                        "drug_target_relevance": "High",
                    })
                    log.info("  ✓ ChEMBL target: %s (%s) — %s", gene, acc, pref_name)

        log.info("ChEMBL found %d validated targets for %s", len(validated_targets), pathogen_name)
    except Exception as e:
        log.warning("ChEMBL target search failed: %s", e)

    # ── Source 2: UniProt reviewed proteins (key enzymes) ─────────────
    log.info("🧬 Searching UniProt for key enzyme targets of %s …", pathogen_name)
    try:
        # Search for reviewed (Swiss-Prot) enzyme proteins
        search_data = _http.get(
            UNIPROT_SEARCH_API,
            params={
                "query": f"taxonomy_id:{taxonomy_id} AND reviewed:true AND ec:*",
                "fields": "accession,gene_names,protein_name,length,sequence,ec",
                "size": "15", "format": "json",
            },
        )
        if search_data and search_data.get("results"):
            for p in search_data["results"]:
                acc = p.get("primaryAccession", "")
                if acc in seen_accessions:
                    continue

                genes = p.get("genes", [{}])
                gene = genes[0].get("geneName", {}).get("value", "N/A") if genes else "N/A"
                if gene.upper() in chembl_genes:
                    continue  # Already found via ChEMBL

                pname_obj = p.get("proteinDescription", {})
                rec = pname_obj.get("recommendedName", {})
                sub = pname_obj.get("submissionNames", [{}])
                pname = rec.get("fullName", {}).get("value") or \
                        (sub[0].get("fullName", {}).get("value") if sub else "N/A") or "N/A"

                seq_obj = p.get("sequence", {})
                seen_accessions.add(acc)
                validated_targets.append({
                    "accession": acc,
                    "gene": gene,
                    "protein_name": pname,
                    "length": seq_obj.get("length", 0),
                    "sequence": seq_obj.get("value", ""),
                    "source": "uniprot_enzyme",
                    "drug_target_relevance": "Medium",
                })
                log.info("  ✓ UniProt enzyme: %s (%s) — %s", gene, acc, pname)
        log.info("UniProt found %d enzyme targets for taxID %d", len(validated_targets), taxonomy_id)
    except Exception as e:
        log.warning("UniProt enzyme search failed: %s", e)

    # ── Source 3: If still few targets, get all reviewed proteins ─────
    if len(validated_targets) < 3:
        log.info("🧬 Fetching all reviewed proteins for %s …", pathogen_name)
        try:
            search_data = _http.get(
                UNIPROT_SEARCH_API,
                params={
                    "query": f"taxonomy_id:{taxonomy_id} AND reviewed:true",
                    "fields": "accession,gene_names,protein_name,length,sequence",
                    "size": "15", "format": "json",
                },
            )
            if search_data and search_data.get("results"):
                for p in search_data["results"]:
                    acc = p.get("primaryAccession", "")
                    if acc in seen_accessions:
                        continue

                    genes = p.get("genes", [{}])
                    gene = genes[0].get("geneName", {}).get("value", "N/A") if genes else "N/A"

                    pname_obj = p.get("proteinDescription", {})
                    rec = pname_obj.get("recommendedName", {})
                    sub = pname_obj.get("submissionNames", [{}])
                    pname = rec.get("fullName", {}).get("value") or \
                            (sub[0].get("fullName", {}).get("value") if sub else "N/A") or "N/A"

                    seq_obj = p.get("sequence", {})
                    seen_accessions.add(acc)
                    validated_targets.append({
                        "accession": acc,
                        "gene": gene,
                        "protein_name": pname,
                        "length": seq_obj.get("length", 0),
                        "sequence": seq_obj.get("value", ""),
                        "source": "uniprot_reviewed",
                        "drug_target_relevance": "Medium",
                    })
        except Exception as e:
            log.warning("UniProt reviewed search failed: %s", e)

    # ── Enrich all targets with PDB structure info ────────────────────
    for target in validated_targets:
        acc = target.get("accession", "")
        if not acc:
            continue
        try:
            # Search PDB by accession
            pdb_query = {
                "query": {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
                        "operator": "exact_match",
                        "value": acc,
                    },
                },
                "return_type": "entry",
                "request_options": {"results_content_type": ["experimental"], "return_all_hits": False, "paginate": {"start": 0, "rows": 5}},
            }
            resp = requests.post(RCSB_SEARCH_API, json=pdb_query, timeout=8)
            if resp.status_code == 200:
                pdb_results = resp.json().get("result_set", [])
                pdb_ids = [r.get("identifier", "") for r in pdb_results if r.get("identifier")]
                target["pdb_ids"] = pdb_ids[:5]
                if pdb_ids:
                    log.info("  📦 PDB structures for %s: %s", target.get("gene", acc), pdb_ids[:5])
            else:
                target["pdb_ids"] = []
        except Exception:
            target["pdb_ids"] = []

    log.info("✓ Found %d validated drug targets for %s (ChEMBL + UniProt + PDB)", len(validated_targets), pathogen_name)
    return validated_targets


def _analyze_pathogen_key_proteins(
    pathogen_name: str, proteins: List,
) -> List[Dict[str, Any]]:
    """Use Gemini to explain key pathogen proteins and their drug-target relevance."""
    if not GEMINI_API_KEY or not proteins:
        return []

    protein_list = []
    for p in proteins[:8]:
        gene = p.gene if hasattr(p, 'gene') else p.get('gene', '')
        pname = p.protein_name if hasattr(p, 'protein_name') else p.get('protein_name', '')
        protein_list.append(f"- {gene}: {pname}")

    prompt = f"""You are a medicinal chemistry expert specializing in drug design. For the pathogen "{pathogen_name}", evaluate these proteins STRICTLY as small molecule drug design targets. Return ONLY valid JSON array, no markdown.

Proteins:
{chr(10).join(protein_list)}

For each protein return:
{{
  "gene": "gene name",
  "role": "biological role in pathogen lifecycle (1-2 sentences)",
  "drug_target_relevance": "High/Medium/Low",
  "drug_target_explanation": "why this is/isn't suitable for small molecule drug design",
  "known_inhibitors": ["list of known drugs or compound classes"],
  "mutation_sensitivity": "High/Medium/Low"
}}

STRICT drug design criteria:
- High = has enzymatic activity + defined binding pocket + essential for survival + known inhibitors exist
- Medium = has catalytic activity or defined binding site + essential + few/no known inhibitors
- Low = surface antigen, structural protein without catalytic site, immune evasion protein, highly polymorphic, or no suitable binding pocket for small molecules

Do NOT rate as High/Medium:
- Surface antigens (e.g. S-antigen, CSP, MSP)
- Structural proteins without enzymatic activity
- Proteins with high genetic polymorphism
- Vaccine targets (only drug design targets)

Return ONLY the JSON array"""

    try:
        resp = requests.post(
            f"{GEMINI_URL}?key={GEMINI_API_KEY}",
            json={"contents": [{"parts": [{"text": prompt}]}],
                  "generationConfig": {"temperature": 0.1, "maxOutputTokens": 4096}},
            timeout=60,
        )
        if resp.status_code == 200:
            text = resp.json().get("candidates", [{}])[0].get("content", {}).get("parts", [{}])[0].get("text", "").strip()
            if text.startswith("```"):
                text = text.split("\n", 1)[1] if "\n" in text else text[3:]
            if text.endswith("```"):
                text = text[:-3].strip()
            if text.startswith("json"):
                text = text[4:].strip()
            result = json.loads(text)
            if isinstance(result, list):
                log.info("Gemini analyzed %d proteins as drug targets", len(result))
                return result
    except Exception as e:
        log.warning("Gemini protein analysis failed: %s", e)
    return []


def _gemini_json_call(prompt: str, timeout: int = 60) -> Any:
    """Helper: call Gemini and parse JSON response."""
    if not GEMINI_API_KEY:
        return None
    try:
        resp = requests.post(
            f"{GEMINI_URL}?key={GEMINI_API_KEY}",
            json={"contents": [{"parts": [{"text": prompt}]}],
                  "generationConfig": {"temperature": 0.1, "maxOutputTokens": 8192}},
            timeout=timeout,
        )
        if resp.status_code != 200:
            return None
        text = resp.json().get("candidates", [{}])[0].get("content", {}).get("parts", [{}])[0].get("text", "").strip()
        if text.startswith("```"):
            text = text.split("\n", 1)[1] if "\n" in text else text[3:]
        if text.endswith("```"):
            text = text[:-3].strip()
        if text.startswith("json"):
            text = text[4:].strip()
        return json.loads(text)
    except Exception as e:
        log.warning("Gemini JSON call failed: %s", e)
        return None


def _identify_causative_organism(disease_name: str, description: str = "") -> Optional[Dict[str, Any]]:
    """Use Gemini to identify the actual causative pathogen for a disease.

    This is critical for diseases where the taxonomy search returns vectors
    (e.g. "malaria" → Anopheles mosquito) instead of the actual pathogen
    (Plasmodium falciparum).

    Returns: {"scientific_name": ..., "search_terms": [...]} or None
    """
    prompt = f"""You are an infectious disease expert. For the disease "{disease_name}", identify the causative pathogen organism.

Context: {description[:300] if description else 'N/A'}

Return ONLY valid JSON, no markdown:
{{
  "scientific_name": "the main causative organism scientific name (e.g., Plasmodium falciparum)",
  "common_name": "common name if any",
  "search_terms": ["list of 2-3 alternative search terms to find this organism in UniProt taxonomy"],
  "organism_type": "virus/bacterium/parasite/fungus"
}}

Rules:
- Return the ACTUAL pathogen, NOT the vector (not mosquitoes, ticks, etc.)
- For malaria → Plasmodium falciparum (NOT Anopheles)
- For dengue → Dengue virus (NOT Aedes aegypti)
- For Lyme disease → Borrelia burgdorferi (NOT Ixodes tick)
- Be specific about species
- Return ONLY JSON"""

    result = _gemini_json_call(prompt, timeout=15)
    if isinstance(result, dict) and result.get("scientific_name"):
        log.info("🧠 Gemini identified causative organism: %s", result["scientific_name"])
        return result
    return None


def _identify_pathogen_host_targets(
    pathogen_name: str, organism_name: str,
) -> List[Dict[str, Any]]:
    """Use Gemini to identify the correct human host proteins involved in pathogen entry/replication.

    Returns verified host targets with UniProt IDs, NOT generic immune genes.
    """
    prompt = f"""You are an infectious disease expert. For the pathogen "{pathogen_name}" ({organism_name}), identify the 3-5 most important HUMAN HOST proteins that are:
1. Directly involved in viral entry, replication, or assembly
2. Verified drug targets or antibody targets
3. Have known PDB structures

Return ONLY valid JSON array, no markdown:
[{{
  "gene": "human gene symbol",
  "uniprot_id": "human UniProt accession (e.g. P12345)",
  "protein_name": "full protein name",
  "role_in_infection": "how this host protein is used by the pathogen (1 sentence)",
  "drug_target_type": "small_molecule / antibody / both",
  "existing_drugs": ["list of approved or clinical-stage drugs targeting this protein for this infection"]
}}]

Rules:
- ONLY include proteins with verified roles in {pathogen_name} infection
- Do NOT include generic immune proteins (IL2, TNF, IFN) unless they are a direct therapeutic target
- Do NOT include KCNH2/hERG (that's a toxicity marker)
- Include the actual UniProt accession ID
- Return ONLY the JSON array"""

    result = _gemini_json_call(prompt)
    if isinstance(result, list):
        log.info("Gemini identified %d host targets for %s", len(result), pathogen_name)
        return result
    return []


def _fill_missing_pathogen_proteins(
    pathogen_name: str, existing_genes: List[str], taxonomy_id: int,
) -> List[Dict[str, Any]]:
    """Use Gemini to identify missing key viral proteins, then fetch from UniProt.

    Many pathogens have 5-10 key proteins but UniProt proteome query may miss some
    due to strain-specific accessions or taxonomy ID issues.
    """
    prompt = f"""For the pathogen "{pathogen_name}" (NCBI taxid: {taxonomy_id}), these viral proteins were already found: {existing_genes}

List ALL key viral proteins that are MISSING and important for drug design. Return ONLY valid JSON array:
[{{
  "gene": "gene name (e.g., VP35)",
  "protein_name": "full name",
  "role": "biological role (1 sentence)",
  "drug_target": true/false,
  "uniprot_search_term": "search term to find this in UniProt (e.g., 'VP35 Ebola')"
}}]

Only include proteins that are real, verified, and relevant for drug/antibody design. Return ONLY JSON."""

    missing = _gemini_json_call(prompt)
    if not isinstance(missing, list) or not missing:
        return []

    log.info("Gemini identified %d missing viral proteins: %s",
             len(missing), [m.get("gene") for m in missing])

    # Try to fetch each missing protein from UniProt
    fetched: List[Dict[str, Any]] = []
    for mp in missing[:6]:
        gene_name = mp.get("gene", "")
        search_term = mp.get("uniprot_search_term", f"{gene_name} {pathogen_name}")
        if not gene_name:
            continue

        try:
            data = _http.get(
                UNIPROT_SEARCH_API,
                params={
                    "query": f"({search_term}) AND organism_id:{taxonomy_id}",
                    "fields": "accession,gene_names,protein_name,length,sequence",
                    "size": 1, "format": "json",
                },
            )
            if not data or not data.get("results"):
                # Try broader search across all Ebola species
                data = _http.get(
                    UNIPROT_SEARCH_API,
                    params={
                        "query": f"gene:{gene_name} AND organism_name:\"{pathogen_name}\"",
                        "fields": "accession,gene_names,protein_name,length,sequence",
                        "size": 1, "format": "json",
                    },
                )

            if data and data.get("results"):
                p = data["results"][0]
                acc = p["primaryAccession"]
                genes = p.get("genes", [{}])
                gname = genes[0].get("geneName", {}).get("value", gene_name) if genes else gene_name
                pname_obj = p.get("proteinDescription", {})
                rec = pname_obj.get("recommendedName", {})
                sub = pname_obj.get("submissionNames", [{}])
                pname = rec.get("fullName", {}).get("value") or (sub[0].get("fullName", {}).get("value") if sub else mp.get("protein_name", "")) or mp.get("protein_name", "")
                length = p.get("sequence", {}).get("length", 0)
                seq_value = p.get("sequence", {}).get("value", "")

                fetched.append({
                    "primaryAccession": acc,
                    "genes": p.get("genes", []),
                    "proteinDescription": p.get("proteinDescription", {}),
                    "sequence": p.get("sequence", {}),
                    "_gemini_role": mp.get("role", ""),
                    "_gemini_drug_target": mp.get("drug_target", False),
                })
                log.info("  Found missing %s → %s (%s)", gene_name, acc, pname)
            else:
                log.warning("  Could not find %s in UniProt", gene_name)
        except Exception as e:
            log.warning("  UniProt search failed for %s: %s", gene_name, e)

    return fetched


def _fetch_country_protein_variants(
    tax_id: int, proteins: List, countries: List[str],
) -> Dict[str, Dict[str, Any]]:
    """Fetch country-specific protein sequences from NCBI Protein DB.

    Pattern adapted from CLI repo's ncbi_gene E-utilities usage.
    Returns: {gene: {country: {accession, sequence, organism, ...}}}
    """
    import urllib.parse
    base = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
    results: Dict[str, Dict[str, Any]] = {}

    for prot in proteins[:5]:
        gene = prot.gene if hasattr(prot, 'gene') else prot.get('gene', '')
        pname = prot.protein_name if hasattr(prot, 'protein_name') else prot.get('protein_name', '')
        ref_seq = prot.sequence if hasattr(prot, 'sequence') else prot.get('sequence', '')
        acc = prot.accession if hasattr(prot, 'accession') else prot.get('accession', '')

        if not gene or not ref_seq:
            continue

        country_data: Dict[str, Any] = {
            "reference": {
                "accession": acc,
                "sequence": ref_seq,
                "source": "uniprot",
                "url": f"https://www.uniprot.org/uniprotkb/{acc}",
            },
            "countries": {},
        }

        for country in countries:
            try:
                # Search NCBI Protein for this protein from this country
                search_term = f"txid{tax_id}[Organism] AND {pname}[Protein Name] AND {country}[Country]"
                search_resp = requests.get(
                    f"{base}/esearch.fcgi",
                    params={"db": "protein", "term": search_term, "retmax": "3", "retmode": "json"},
                    timeout=10,
                )
                if search_resp.status_code != 200:
                    continue

                ids = search_resp.json().get("esearchresult", {}).get("idlist", [])
                if not ids:
                    # Try broader search without protein name
                    search_term2 = f"txid{tax_id}[Organism] AND {gene}[Gene Name] AND {country}[Country]"
                    search_resp2 = requests.get(
                        f"{base}/esearch.fcgi",
                        params={"db": "protein", "term": search_term2, "retmax": "3", "retmode": "json"},
                        timeout=10,
                    )
                    if search_resp2.status_code == 200:
                        ids = search_resp2.json().get("esearchresult", {}).get("idlist", [])

                if not ids:
                    continue

                # Fetch summary for the first result
                summ_resp = requests.get(
                    f"{base}/esummary.fcgi",
                    params={"db": "protein", "id": ids[0], "retmode": "json"},
                    timeout=10,
                )
                if summ_resp.status_code != 200:
                    continue

                entry = summ_resp.json().get("result", {}).get(ids[0], {})
                if not entry or isinstance(entry, str):
                    continue

                ncbi_acc = entry.get("caption", "")

                # Fetch actual protein sequence (FASTA)
                seq_resp = requests.get(
                    f"{base}/efetch.fcgi",
                    params={"db": "protein", "id": ids[0], "rettype": "fasta", "retmode": "text"},
                    timeout=10,
                )
                country_seq = ""
                if seq_resp.status_code == 200:
                    lines = seq_resp.text.strip().split("\n")
                    country_seq = "".join(l.strip() for l in lines[1:] if not l.startswith(">"))

                country_data["countries"][country] = {
                    "accession": ncbi_acc,
                    "title": entry.get("title", ""),
                    "organism": entry.get("organism", ""),
                    "length": entry.get("slen", 0),
                    "sequence": country_seq,
                    "ncbi_url": f"https://www.ncbi.nlm.nih.gov/protein/{ncbi_acc}" if ncbi_acc else None,
                }
                log.info("Found %s protein variant from %s: %s", gene, country, ncbi_acc)

            except Exception as e:
                log.warning("NCBI protein search failed for %s/%s: %s", gene, country, e)

        if country_data["countries"]:
            results[gene] = country_data

    return results


def _compare_country_mutations(
    protein_variants: Dict[str, Dict[str, Any]],
    pathogen_name: str,
) -> List[Dict[str, Any]]:
    """Compare reference vs country-specific sequences and identify mutations.

    Uses simple pairwise alignment to find amino acid changes, then
    Gemini to analyze mutation impact on drug binding.
    """
    analysis_results = []

    for gene, data in protein_variants.items():
        ref_seq = data["reference"]["sequence"]
        if not ref_seq:
            continue

        protein_entry = {
            "gene": gene,
            "reference_accession": data["reference"]["accession"],
            "reference_url": data["reference"]["url"],
            "reference_length": len(ref_seq),
            "country_variants": {},
        }

        for country, cdata in data.get("countries", {}).items():
            country_seq = cdata.get("sequence", "")
            if not country_seq:
                continue

            # Find mutations by comparing sequences position by position
            mutations = []
            min_len = min(len(ref_seq), len(country_seq))
            for i in range(min_len):
                if ref_seq[i] != country_seq[i]:
                    mutations.append({
                        "position": i + 1,
                        "ref_aa": ref_seq[i],
                        "alt_aa": country_seq[i],
                        "change": f"{ref_seq[i]}{i+1}{country_seq[i]}",
                    })

            # Length difference = insertions/deletions
            length_diff = len(country_seq) - len(ref_seq)

            protein_entry["country_variants"][country] = {
                "accession": cdata["accession"],
                "ncbi_url": cdata.get("ncbi_url"),
                "organism": cdata.get("organism", ""),
                "sequence_length": len(country_seq),
                "identity_percent": round((min_len - len(mutations)) / min_len * 100, 1) if min_len else 0,
                "total_mutations": len(mutations),
                "length_difference": length_diff,
                "mutations": mutations[:20],  # Cap at 20 for readability
            }

        if protein_entry["country_variants"]:
            analysis_results.append(protein_entry)

    # Use Gemini to analyze mutation impact (batch all proteins)
    if analysis_results and GEMINI_API_KEY:
        mutation_summary = []
        for entry in analysis_results:
            for country, vdata in entry["country_variants"].items():
                if vdata["mutations"]:
                    muts = ", ".join(m["change"] for m in vdata["mutations"][:10])
                    mutation_summary.append(f"{entry['gene']} ({country}): {muts}")

        if mutation_summary:
            try:
                prompt = f"""You are a structural virology expert. For {pathogen_name}, these mutations were found in country-specific variants. Analyze their potential impact on drug binding and immune evasion. Return ONLY valid JSON object, no markdown.

Mutations:
{chr(10).join(mutation_summary)}

Return format:
{{
  "GENE_NAME (COUNTRY)": {{
    "impact_summary": "1 sentence summary",
    "drug_binding_impact": "None/Low/Medium/High",
    "immune_evasion_risk": "None/Low/Medium/High"
  }}
}}

Rules:
- Be specific about structural implications
- Only state what is scientifically plausible
- Return ONLY JSON"""

                resp = requests.post(
                    f"{GEMINI_URL}?key={GEMINI_API_KEY}",
                    json={"contents": [{"parts": [{"text": prompt}]}],
                          "generationConfig": {"temperature": 0.1, "maxOutputTokens": 4096}},
                    timeout=20,
                )
                if resp.status_code == 200:
                    text = resp.json().get("candidates", [{}])[0].get("content", {}).get("parts", [{}])[0].get("text", "").strip()
                    if text.startswith("```"):
                        text = text.split("\n", 1)[1] if "\n" in text else text[3:]
                    if text.endswith("```"):
                        text = text[:-3].strip()
                    if text.startswith("json"):
                        text = text[4:].strip()
                    impact_data = json.loads(text)

                    # Merge impact analysis back into results
                    for entry in analysis_results:
                        for country, vdata in entry["country_variants"].items():
                            key = f"{entry['gene']} ({country})"
                            if key in impact_data:
                                vdata["impact_analysis"] = impact_data[key]

                    log.info("Gemini analyzed mutation impact for %d protein-country pairs", len(impact_data))
            except Exception as e:
                log.warning("Gemini mutation impact analysis failed: %s", e)

    return analysis_results



# Patch analyze onto PathogenClient (moved out of class when module-level functions were added)
def _pathogen_analyze(self, query: str, max_proteins: int = 10, max_pdb: int = 3, max_compounds: int = 10, country: str = "") -> Optional[PathogenResult]:
        """Full pathogen analysis pipeline.

        Steps:
            1. Search UniProt taxonomy for the organism
            2. Fetch proteome (reviewed → unreviewed fallback)
            3. Try alternative taxonomy IDs if first has 0 proteins
            4. Get PDB structures for key proteins
            5. Search ChEMBL for active compounds
        """
        log.info("🦠 Pathogen search: '%s' …", query)
        taxa = self.search_taxonomy(query)
        if not taxa:
            return None

        # ── Try each taxonomy result until we find one with proteins ──
        # CRITICAL: skip vectors (mosquitoes, ticks, etc.) — they are NOT the pathogen
        _VECTOR_LINEAGE = ("insecta", "arthropoda", "arachnida", "diptera", "ixodida",
                           "hemiptera", "siphonaptera")

        raw_proteins: List[Dict[str, Any]] = []
        review_status = "none"
        org = taxa[0]  # default

        for candidate in taxa:
            cand_id = candidate["taxonId"]
            cand_name = candidate.get("scientificName", "").strip()
            cand_lineage = " ".join(
                l.get("scientificName", "").lower() for l in candidate.get("lineage", [])
            )

            # Skip vectors — they carry disease but are NOT the causative organism
            if any(vl in cand_lineage for vl in _VECTOR_LINEAGE):
                log.info("⏭️  Skipping vector: %s (taxID %d)", cand_name, cand_id)
                continue

            log.info("Trying taxID %d (%s) …", cand_id, cand_name)
            raw_proteins, review_status = self.get_proteome(cand_id, limit=max_proteins)
            if raw_proteins:
                org = candidate
                log.info("✓ Found %d %s proteins for taxID %d (%s)",
                         len(raw_proteins), review_status, cand_id, cand_name)
                break

        # ── Gemini fallback: if no real pathogen found, ask Gemini ──
        if not raw_proteins:
            log.info("🧠 Taxonomy search failed to find pathogen — asking Gemini …")
            gemini_pathogen = _identify_causative_organism(query)
            if gemini_pathogen:
                gemini_terms = [gemini_pathogen["scientific_name"]] + gemini_pathogen.get("search_terms", [])
                for gterm in gemini_terms:
                    log.info("🧠 Trying Gemini suggestion: '%s'", gterm)
                    gemini_taxa = self.search_taxonomy(gterm, limit=3)
                    for gt in gemini_taxa:
                        gt_id = gt["taxonId"]
                        gt_lineage = " ".join(
                            l.get("scientificName", "").lower() for l in gt.get("lineage", [])
                        )
                        if any(vl in gt_lineage for vl in _VECTOR_LINEAGE):
                            continue
                        raw_proteins, review_status = self.get_proteome(gt_id, limit=max_proteins)
                        if raw_proteins:
                            org = gt
                            log.info("✓ Gemini resolved: %s (taxID %d) — %d proteins",
                                     gt.get("scientificName", ""), gt_id, len(raw_proteins))
                            break
                    if raw_proteins:
                        break

        sci_name = org.get("scientificName", "").strip()
        common_name = org.get("commonName", "").strip()
        tax_id = org["taxonId"]
        lineage = [l["scientificName"].strip() for l in org.get("lineage", [])[:8]]

        log.info("Selected: %s (%s) — taxID %d — %d %s proteins",
                 sci_name, common_name, tax_id, len(raw_proteins), review_status)

        # ── Fill missing key viral proteins via Gemini ──
        existing_genes = []
        for p in raw_proteins:
            genes = p.get("genes", [{}])
            g = genes[0].get("geneName", {}).get("value", "") if genes else ""
            if g:
                existing_genes.append(g)
        log.info("Existing genes from UniProt: %s", existing_genes)

        missing_proteins = _fill_missing_pathogen_proteins(sci_name, existing_genes, tax_id)
        if missing_proteins:
            raw_proteins.extend(missing_proteins)
            log.info("✓ Added %d missing viral proteins", len(missing_proteins))

        # ── Build protein entries + PDB structures (with dedup) ──
        proteins: List[PathogenProtein] = []
        seen_genes: set = set()
        seen_accessions: set = set()

        for p in tqdm(raw_proteins, desc="🧬 Pathogen proteins", leave=False):
            acc = p["primaryAccession"]
            genes = p.get("genes", [{}])
            gene = genes[0].get("geneName", {}).get("value", "N/A") if genes else "N/A"

            # Deduplicate by accession first
            if acc in seen_accessions:
                continue
            seen_accessions.add(acc)

            # Deduplicate by gene name (skip if gene is known)
            if gene != "N/A" and gene in seen_genes:
                continue
            if gene != "N/A":
                seen_genes.add(gene)

            pname_obj = p.get("proteinDescription", {})
            rec = pname_obj.get("recommendedName", {})
            sub = pname_obj.get("submissionNames", [{}])
            pname = rec.get("fullName", {}).get("value") or (sub[0].get("fullName", {}).get("value") if sub else "N/A") or "N/A"

            # For polyprotein viruses: deduplicate by protein_name + length
            length = p.get("sequence", {}).get("length", 0)
            dedup_key = f"{pname}_{length}"
            if gene == "N/A" and dedup_key in seen_genes:
                continue
            if gene == "N/A":
                seen_genes.add(dedup_key)

            seq_value = p.get("sequence", {}).get("value", "")
            alphafold = ALPHAFOLD_URL_TPL.format(acc)

            # Get PDB structures — by accession ONLY (no text search fallback to avoid mismatches)
            pdb_hits = self._struct.search_pdb_entities(acc)

            pdb_ids = list({h[0] for h in pdb_hits})[:max_pdb]
            structures = self._struct.fetch_structure_metadata(pdb_ids) if pdb_ids else []

            # Fetch PDB sequences — try multiple entity IDs to find actual chain
            pdb_sequences = {}
            pdb_map = {h[0]: h[1] for h in pdb_hits}
            for pid in pdb_ids[:max_pdb]:
                try:
                    eid = pdb_map.get(pid, "1")
                    seq = self._struct.fetch_pdb_sequence(pid, eid)
                    # If sequence is too short (<10aa), try other entity IDs
                    if not seq or len(seq) < 10:
                        for try_eid in ["1", "2", "3", "4"]:
                            if try_eid == eid:
                                continue
                            seq = self._struct.fetch_pdb_sequence(pid, try_eid)
                            if seq and len(seq) >= 10:
                                break
                    if seq and len(seq) >= 10:
                        pdb_sequences[pid] = seq
                except Exception:
                    pass

            proteins.append(PathogenProtein(
                accession=acc, gene=gene, protein_name=pname,
                length=length, sequence=seq_value, alphafold_url=alphafold,
                pdb_structures=structures,
                pdb_count=len({h[0] for h in pdb_hits}),
                pdb_sequences=pdb_sequences if pdb_sequences else None,
            ))

        # ── Identify correct host targets via Gemini ──
        log.info("🧬 Identifying host targets for %s …", sci_name)
        host_targets = _identify_pathogen_host_targets(sci_name, query)

        # Search for active compounds
        log.info("Searching ChEMBL for compounds against %s …", sci_name)
        compounds = self._search_chembl_compounds(sci_name, limit=max_compounds)
        log.info("Found %d active compounds", len(compounds))

        # Geographic sequences — only when country is explicitly specified
        geo_sequences = None
        if country:
            seq_countries = [country]
            geo_sequences = {}
            for sc in seq_countries:
                seq_data = self._variant.get_pathogen_sequences_by_country(tax_id, sc)
                if seq_data:
                    geo_sequences[sc] = seq_data

        # Protein variant alignment — compare wild-type with country isolates
        log.info("🧬 Comparing protein variants for %s%s …", sci_name, f" ({country})" if country else "")
        alignments = self._compare_protein_variants(tax_id, proteins, country)
        if alignments:
            log.info("✓ Found variant alignments for %d proteins", len(alignments))

        # ── API-first: get validated drug targets (ChEMBL + UniProt + PDB) ──
        log.info("🎯 Identifying validated drug targets for %s …", sci_name)
        validated_targets = _get_validated_drug_targets(sci_name, tax_id)

        if validated_targets:
            # Replace proteome proteins with validated drug targets
            validated_proteins: List[PathogenProtein] = []
            seen_acc: set = set()

            for vt in validated_targets:
                acc = vt["accession"]
                if acc in seen_acc:
                    continue
                seen_acc.add(acc)

                gene = vt["gene"]
                pname = vt["protein_name"]
                seq_value = vt.get("sequence", "")
                length = vt.get("length", 0)
                alphafold = ALPHAFOLD_URL_TPL.format(acc) if acc else ""

                # PDB Strategy 1: Use API-provided PDB IDs (already fetched from RCSB)
                pdb_ids = vt.get("pdb_ids", [])
                if pdb_ids:
                    pdb_ids = [pid.strip().upper() for pid in pdb_ids
                               if isinstance(pid, str) and len(pid.strip()) == 4][:max_pdb]

                # PDB Strategy 2: Search by accession (fallback)
                if not pdb_ids and acc:
                    pdb_hits = self._struct.search_pdb_entities(acc)
                    if pdb_hits:
                        pdb_ids = list({h[0] for h in pdb_hits})[:max_pdb]

                # PDB Strategy 3: Search by gene name (fallback)
                if not pdb_ids and gene:
                    gene_hits = self._struct.search_pdb_entities(gene)
                    if gene_hits:
                        pdb_ids = list({h[0] for h in gene_hits})[:max_pdb]

                structures = self._struct.fetch_structure_metadata(pdb_ids) if pdb_ids else []

                # Fetch PDB sequences
                pdb_sequences = {}
                for pid in pdb_ids[:max_pdb]:
                    try:
                        # Try entity IDs 1-4 to find actual protein chain
                        seq = None
                        for try_eid in ["1", "2", "3", "4"]:
                            seq = self._struct.fetch_pdb_sequence(pid, try_eid)
                            if seq and len(seq) >= 10:
                                break
                        if seq and len(seq) >= 10:
                            pdb_sequences[pid] = seq
                    except Exception:
                        pass

                validated_proteins.append(PathogenProtein(
                    accession=acc, gene=gene, protein_name=pname,
                    length=length, sequence=seq_value, alphafold_url=alphafold,
                    pdb_structures=structures,
                    pdb_count=len(pdb_ids),
                    pdb_sequences=pdb_sequences if pdb_sequences else None,
                ))

            if validated_proteins:
                # Filter out proteins with no PDB structures
                validated_proteins = [vp for vp in validated_proteins if vp.pdb_count > 0]
                log.info("✓ %d proteins have PDB structures (filtered out those without)", len(validated_proteins))

            if validated_proteins:
                proteins = validated_proteins
                # Build key_protein_analysis from API data (no Gemini needed)
                key_protein_analysis = []
                for vt in validated_targets:
                    key_protein_analysis.append({
                        "gene": vt.get("gene", ""),
                        "role": f"Validated drug target from {vt.get('source', 'API')}",
                        "drug_target_relevance": vt.get("drug_target_relevance", "Medium"),
                        "drug_target_explanation": f"Source: {vt.get('source', 'unknown')}. "
                            + (f"ChEMBL ID: {vt.get('chembl_id', 'N/A')}. " if vt.get("chembl_id") else "")
                            + (f"Bioactivities: {vt.get('activity_count', 0)}. " if vt.get("activity_count") else ""),
                        "known_inhibitors": [],
                        "mutation_sensitivity": "Medium",
                    })
                log.info("✓ Using %d API-validated drug targets (no filter needed)", len(proteins))
            else:
                log.warning("⚠ Validated targets had no PDB matches — falling back to proteome")
                key_protein_analysis = _analyze_pathogen_key_proteins(sci_name, proteins)
        else:
            # Fallback: use original proteome proteins with Gemini analysis
            log.info("🌍 Falling back to proteome analysis for %s …", sci_name)
            key_protein_analysis = _analyze_pathogen_key_proteins(sci_name, proteins)

            # ── FILTER: only when using Gemini fallback, not for API-validated targets ──
            if key_protein_analysis:
                analysis_by_gene = {kp.get("gene", "").upper(): kp for kp in key_protein_analysis if kp.get("gene")}

                filtered_proteins: List[PathogenProtein] = []
                seen_accessions: set = set()
                for prot in proteins:
                    gene_upper = prot.gene.upper() if prot.gene != "N/A" else ""
                    kp_info = analysis_by_gene.get(gene_upper)
                    if not kp_info:
                        pname_lower = prot.protein_name.lower()
                        for gk, gv in analysis_by_gene.items():
                            if gk.lower() in pname_lower or pname_lower in gv.get("gene", "").lower():
                                kp_info = gv
                                break

                    if not kp_info:
                        continue

                    relevance = kp_info.get("drug_target_relevance", "")
                    if relevance not in ("High", "Medium"):
                        continue

                    if prot.accession in seen_accessions:
                        continue
                    seen_accessions.add(prot.accession)

                    filtered_proteins.append(prot)

                if filtered_proteins:
                    proteins = filtered_proteins
                    log.info("✓ Filtered to %d drug-relevant proteins (High/Medium)", len(proteins))
                else:
                    log.warning("⚠ Filter returned 0 proteins — keeping all")

        # Country-specific variant comparison — only when country specified
        compare_countries = [country] if country else []

        protein_variants = _fetch_country_protein_variants(tax_id, proteins, compare_countries) if compare_countries else {}
        mutation_analysis = _compare_country_mutations(protein_variants, sci_name) if protein_variants else {}

        variant_analysis_output = None
        if key_protein_analysis or mutation_analysis:
            variant_analysis_output = {
                "pathogen": sci_name,
                "taxonomy_id": tax_id,
                "countries_compared": compare_countries,
                "key_proteins": key_protein_analysis,
                "mutation_analysis": mutation_analysis,
            }
            log.info("✓ Variant analysis complete: %d proteins, %d with country variants",
                     len(key_protein_analysis), len(mutation_analysis))

        return PathogenResult(
            query=query, organism=sci_name, common_name=common_name,
            taxonomy_id=tax_id, lineage=lineage,
            total_reviewed_proteins=len(raw_proteins),
            key_proteins=proteins,
            known_compounds=compounds,
            geographic_sequences=geo_sequences if geo_sequences else None,
            protein_alignments=alignments if alignments else None,
            variant_analysis=variant_analysis_output,
            host_targets=host_targets if host_targets else None,
        )

PathogenClient.analyze = _pathogen_analyze

# ═══════════════════════════════════════════════════════════════════════════
#  Biopharma Engine
# ═══════════════════════════════════════════════════════════════════════════
class BiopharmaEngine:
    """Orchestrates: query → enrich → output. Falls back to pathogen search."""

    def __init__(self) -> None:
        self._ot = OpenTargetsClient()
        self._struct = StructureClient()
        self._variant = VariantClient()
        self._pathogen = PathogenClient(self._struct, SmilesResolver(), self._variant)

    def _enrich_target(self, symbol: str, target_id: Optional[str], max_pdb: int, max_drugs: int) -> Dict[str, Any]:
        """Fetch structures + drugs for one target."""
        result: Dict[str, Any] = {"symbol": symbol, "structural_data": None, "drugs": []}
        try:
            s = self._struct.analyze(symbol, limit=max_pdb)
            if s:
                result["structural_data"] = s.model_dump()
        except Exception as exc:
            log.warning("Structure error for %s: %s", symbol, exc)
        if target_id:
            try:
                result["drugs"] = [d.model_dump() for d in self._ot.get_drugs(target_id, limit=max_drugs)]
            except Exception as exc:
                log.warning("Drug error for %s: %s", symbol, exc)
        return result

    def query(
        self, term: str, *,
        max_targets: int = 50, max_diseases: int = 50,
        max_pdb: int = 50, max_drugs: int = 50,
        max_workers: int = 3, country: str = "", _depth: int = 0,
        _original_term: str = "",
    ) -> Dict[str, Any]:
        """Full query with disambiguation, enrichment, progress bars."""
        if not _original_term:
            _original_term = term  # preserve the user's original query
        ot_result = self._ot.scout(term, limit_targets=max_targets, limit_diseases=max_diseases)

        # Auto-resolve ambiguity
        if "ambiguous" in ot_result:
            cands = ot_result.get("candidates", [])
            best = None
            term_lower = term.lower()

            # Detect if the query is pathogen-related
            is_pathogen_query = any(hint in term_lower for hint in _PATHOGEN_HINTS)

            if is_pathogen_query:
                # For pathogen queries: prefer disease over target
                # (avoids misresolution like "Ebola virus" → CYCSP51 gene)
                for c in cands:
                    if c["type"] == "disease" and term_lower in c.get("name", "").lower():
                        best = c
                        break
                if not best:
                    for c in cands:
                        if c["type"] == "disease":
                            best = c
                            break
            else:
                # 1) Exact symbol match for targets
                for c in cands:
                    if c["type"] == "target" and (c.get("symbol") or "").upper() == term.upper():
                        best = c
                        break

            # 2) Disease name contains the query
            if not best:
                for c in cands:
                    if c["type"] == "disease" and term_lower in c.get("name", "").lower():
                        best = c
                        break

            # 3) First target candidate as fallback (skip for pathogen queries)
            if not best and not is_pathogen_query:
                for c in cands:
                    if c["type"] == "target":
                        best = c
                        break

            # 4) First disease candidate as last fallback
            if not best and cands:
                best = cands[0]

            if best:
                resolved = best.get("id") or best.get("name")
                if _depth > 2:
                    return {"error": f"Resolution recursion limit for '{term}'"}
                log.info("Auto-resolved '%s' → %s: %s", term, best["type"], resolved)
                return self.query(resolved, max_targets=max_targets, max_diseases=max_diseases,
                                  max_pdb=max_pdb, max_drugs=max_drugs, max_workers=max_workers, country=country, _depth=_depth + 1,
                                  _original_term=_original_term)
            return {"mode": "Ambiguous Query", "query": term, "disambiguation_list": cands}

        if "error" in ot_result:
            # ── Pathogen fallback ──────────────────────────────────────────
            log.info("OpenTargets returned no results — trying pathogen search …")
            pathogen = self._pathogen.analyze(
                term, max_proteins=max_targets if max_targets < 50 else 10,
                max_pdb=max_pdb if max_pdb < 50 else 3,
                max_compounds=max_drugs if max_drugs < 50 else 10,
                country=country,
            )
            if pathogen:
                return pathogen.model_dump()
            return ot_result

        info = ot_result["query_info"]
        etype = info["type"]

        output: Dict[str, Any] = {
            "mode": f"{etype.capitalize()} Search", "query": term,
            "section_1_info": {}, "section_2_summary": [], "section_3_details": {},
        }

        if etype == "disease":
            output["section_1_info"] = {"name": info["name"], "id": info["id"], "description": ot_result.get("description", "N/A")}

            targets = ot_result.get("associated_targets", [])

            # Filter out targets with very low association scores (< 0.2%)
            MIN_SCORE_THRESHOLD = 0.002  # 0.2%
            filtered_targets = []
            for t in targets:
                try:
                    score_val = float(t.get("score", "0").rstrip("%")) / 100
                except (ValueError, TypeError):
                    score_val = 0
                if score_val >= MIN_SCORE_THRESHOLD:
                    filtered_targets.append(t)
            if filtered_targets:
                targets = filtered_targets

            # Parallel enrichment with progress bar
            enrichment: Dict[str, Dict[str, Any]] = {}
            with ThreadPoolExecutor(max_workers=max_workers) as pool:
                futs = {pool.submit(self._enrich_target, t["symbol"], t.get("id"), max_pdb, max_drugs): t["symbol"] for t in targets}
                for fut in tqdm(as_completed(futs), total=len(futs), desc="🧬 Enriching targets", leave=False):
                    res = fut.result()
                    enrichment[res["symbol"]] = res

            summary, details = [], {}
            for t in targets:
                sym = t["symbol"]
                summary.append({"symbol": sym, "name": t["name"], "overall_score": t["score"]})
                enr = enrichment.get(sym, {})
                details[sym] = {
                    "full_name": t["name"], "scores_breakdown": t.get("datatypeScores", []),
                    "structures": enr.get("structural_data"), "drugs": enr.get("drugs", []),
                }
            output["section_2_summary"] = summary
            output["section_3_details"] = {"targets_details": details}
            if "known_drugs" in ot_result:
                output["section_3_details"]["disease_pharmacology"] = ot_result["known_drugs"]



            # ── Dual-mode: also run pathogen pipeline for infectious disease queries ──
            pathogen_query = _original_term  # use original query (not EFO ID) for pathogen detection
            is_pathogen_query = any(hint in pathogen_query.lower() for hint in _PATHOGEN_HINTS)
            # Also detect from OpenTargets description (catches new/unknown pathogens)
            if not is_pathogen_query:
                desc_lower = ot_result.get("description", "").lower()
                _INFECTIOUS_KEYWORDS = ("caused by", "infection", "infectious", "pathogen",
                                        "transmitted by", "mosquito-borne", "vector-borne",
                                        "airborne", "waterborne", "contagious")
                is_pathogen_query = any(kw in desc_lower for kw in _INFECTIOUS_KEYWORDS)
            if is_pathogen_query:
                # Build candidate search terms (try multiple to find the right pathogen)
                search_terms = [pathogen_query]
                disease_name = info.get("name", "")
                if disease_name and disease_name.lower() != pathogen_query.lower():
                    search_terms.append(disease_name)
                # Extract virus name from OT description (e.g., "caused by Marburg virus")
                desc_text = ot_result.get("description") or ""
                for keyword in ("caused by ", "due to "):
                    if keyword in desc_text.lower():
                        after = desc_text.lower().split(keyword, 1)[1]
                        # Take up to comma, period, or semicolon
                        for sep in (",", ".", ";", " is "):
                            after = after.split(sep)[0]
                        extracted = after.strip().rstrip(".")
                        if extracted and len(extracted) > 3:
                            search_terms.append(extracted)

                # Gemini fallback: identify the correct causative organism
                gemini_org = _identify_causative_organism(pathogen_query, desc_text)
                if gemini_org:
                    # Insert Gemini-identified name at high priority (index 1)
                    sci = gemini_org.get("scientific_name", "")
                    if sci and sci.lower() not in [s.lower() for s in search_terms]:
                        search_terms.insert(1, sci)
                    for alt in gemini_org.get("search_terms", []):
                        if alt and alt.lower() not in [s.lower() for s in search_terms]:
                            search_terms.append(alt)

                pathogen = None
                for pq in search_terms:
                    log.info("🦠 Infectious disease detected — trying pathogen pipeline for '%s' …", pq)
                    try:
                        result_candidate = self._pathogen.analyze(
                            pq,
                            max_proteins=max_targets if max_targets < 50 else 10,
                            max_pdb=max_pdb if max_pdb < 50 else 3,
                            max_compounds=max_drugs if max_drugs < 50 else 10,
                            country=country,
                        )
                        if result_candidate and result_candidate.key_proteins:
                            # Prefer results with "Viruses" or known pathogen lineage
                            lineage_str = " ".join(result_candidate.lineage).lower()
                            if any(kw in lineage_str for kw in ("viruses", "bacteria", "fungi", "parasit", "apicomplexa")):
                                pathogen = result_candidate
                                break
                            elif pathogen is None:
                                pathogen = result_candidate  # keep as fallback
                    except Exception as exc:
                        log.warning("Pathogen pipeline failed for '%s': %s", pq, exc)

                if pathogen:
                    pdata = pathogen.model_dump()
                    output["pathogen_data"] = {
                        "organism": pdata.get("organism"),
                        "common_name": pdata.get("common_name"),
                        "taxonomy_id": pdata.get("taxonomy_id"),
                        "lineage": pdata.get("lineage", []),
                        "key_proteins": pdata.get("key_proteins", []),
                        "known_compounds": pdata.get("known_compounds", []),
                        "geographic_sequences": pdata.get("geographic_sequences"),
                        "protein_alignments": pdata.get("protein_alignments"),
                        "variant_analysis": pdata.get("variant_analysis"),
                        "host_targets": pdata.get("host_targets"),
                    }
                    log.info("✓ Pathogen pipeline found %d proteins",
                             len(pdata.get("key_proteins", [])))

        elif etype == "target":
            output["section_1_info"] = {
                "symbol": info["symbol"], "name": info["name"],
                "id": info["id"], "alternative_names": info.get("alternative_names", []),
            }
            output["section_2_summary"] = [{"disease": d["name"], "score": d["score"]} for d in ot_result.get("associated_diseases", [])]
            enriched = self._enrich_target(info["symbol"], info["id"], max_pdb, max_drugs)
            output["section_3_details"] = {"structures": enriched.get("structural_data"), "known_drugs": enriched.get("drugs", [])}



        return output

    @staticmethod
    def batch_query(
        items: List[str], output_dir: str, *,
        mode: str = "targets", max_targets: int = 5, max_diseases: int = 5,
        max_pdb: int = 2, max_drugs: int = 3, timeout: int = 120,
    ) -> None:
        """Batch-query multiple items with overall progress bar."""
        Path(output_dir).mkdir(parents=True, exist_ok=True)
        log.info("Batch: %d items → %s", len(items), output_dir)

        for item in tqdm(items, desc="📋 Batch progress", unit="query"):
            label = item.replace(" ", "_")
            out_file = str(Path(output_dir) / f"{label}.json")

            cmd = [sys.executable, __file__, "query", item, "--max-pdb", str(max_pdb), "--max-drugs", str(max_drugs), "--output", out_file]
            cmd += ["--max-diseases", str(max_diseases)] if mode == "targets" else ["--max-targets", str(max_targets)]

            try:
                result = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
                if result.returncode != 0:
                    log.error("  ✗ '%s' failed: %s", item, result.stderr.strip()[:200])
            except subprocess.TimeoutExpired:
                log.error("  ✗ TIMEOUT: '%s'", item)
            except Exception as exc:
                log.error("  ✗ ERROR: %s", exc)

        log.info("Batch complete.")


# ═══════════════════════════════════════════════════════════════════════════
#  Multi-file Output Helper
# ═══════════════════════════════════════════════════════════════════════════
def _categorize_drugs_list(drugs: List[Dict[str, Any]], query_term: str = "",
                           mode: str = "disease") -> Dict[str, List[Dict[str, Any]]]:
    """Group a flat list of drugs into 5-category dict, then fill missing categories via Gemini.

    Each drug dict should have a 'category' key from classify_drug_category().
    If no category, re-classify on the fly. Then call Gemini to discover drugs
    in categories not already covered by the API results.
    """
    categorized: Dict[str, List[Dict[str, Any]]] = {cat: [] for cat in DRUG_CATEGORIES}
    for d in drugs:
        cat = d.get("category")
        if not cat or cat not in DRUG_CATEGORIES:
            cat = classify_drug_category(
                d.get("drug", ""), d.get("drug_type", ""),
                d.get("description", ""), d.get("smiles"),
            )
            d["category"] = cat

        # Add references to original pipeline drugs that don't have them
        if "references" not in d or not d["references"]:
            refs = {}
            drug_name = d.get("drug", "")
            source = d.get("source", "")

            if source == "opentargets" and drug_name:
                refs["opentargets_search"] = f"https://platform.opentargets.org/search?q={drug_name.replace(' ', '+')}&page=1&entities=drug"
            if source == "chembl" and drug_name:
                refs["chembl_search"] = f"https://www.ebi.ac.uk/chembl/g/#search_results/all/query={drug_name.replace(' ', '+')}"

            # Add standard search URLs
            if drug_name:
                refs["drugbank_search"] = f"https://go.drugbank.com/unearth/q?query={drug_name.replace(' ', '+')}"
                refs["pubchem_search"] = f"https://pubchem.ncbi.nlm.nih.gov/#query={drug_name.replace(' ', '+')}"

            d["references"] = refs
        categorized[cat].append(d)

    # Discover missing categories via ClinicalTrials.gov + OpenTargets + Gemini
    missing_cats = [c for c in DRUG_CATEGORIES if not categorized[c] and c != "small_molecules"]
    if missing_cats and query_term:
        log.info("Discovering drugs in missing categories: %s", missing_cats)
        discovered = _discover_drugs_multi_source(query_term, mode=mode)
        for cat, items in discovered.items():
            if cat in DRUG_CATEGORIES and not categorized.get(cat):
                # Enrich with SMILES/properties
                enriched = _enrich_discovered_drugs(items, SmilesResolver())
                categorized[cat] = enriched

    # Remove empty categories
    return {k: v for k, v in categorized.items() if v}


def _write_split_output(result: Dict[str, Any], output_path: str, query_term: str) -> None:
    """Split result into multiple JSON files in a dedicated folder.

    Structure:
        <output_dir>/
            summary.json          — index + metadata
            info.json             — entity info / description
            drugs.json            — known drugs / compounds
            structures.json       — PDB structures

            targets_summary.json  — associated targets (disease mode)
            targets_details.json  — enriched target details (disease mode)
            proteins.json         — pathogen proteome (pathogen mode)
            sequences.json        — geographic sequences (pathogen mode)
    """
    # Determine output directory
    out_dir = Path(output_path)
    if out_dir.suffix == ".json":
        out_dir = out_dir.with_suffix("")  # strip .json to make folder name
    out_dir.mkdir(parents=True, exist_ok=True)

    written_files: List[str] = []

    def _save(name: str, data: Any) -> None:
        if data is None:
            return
        # Skip empty lists / dicts
        if isinstance(data, (list, dict)) and not data:
            return
        fpath = out_dir / name
        with open(fpath, "w", encoding="utf-8") as fh:
            json.dump(data, fh, indent=2, ensure_ascii=False)
        written_files.append(name)

    mode = result.get("mode", "")

    # ── Pathogen Search ──────────────────────────────────────────────
    if mode == "Pathogen Search":
        _save("info.json", {
            "mode": mode, "query": result.get("query"),
            "organism": result.get("organism"), "common_name": result.get("common_name"),
            "taxonomy_id": result.get("taxonomy_id"),
            "lineage": result.get("lineage", []),
            "total_reviewed_proteins": result.get("total_reviewed_proteins", 0),
        })
        _save("pathogen_info.json", {
            "organism": result.get("organism"),
            "common_name": result.get("common_name"),
            "taxonomy_id": result.get("taxonomy_id"),
            "lineage": result.get("lineage", []),
        })

        # Enhanced proteins.json with country variants + Gemini analysis
        va = result.get("variant_analysis") or {}
        va_mutations = {e["gene"]: e for e in va.get("mutation_analysis", [])}
        va_key_prots = {kp.get("gene", ""): kp for kp in va.get("key_proteins", [])}

        enhanced_proteins = []
        seen_accessions = set()
        for p in result.get("key_proteins", []):
            entry = dict(p) if isinstance(p, dict) else p
            gene = entry.get("gene", "")
            acc = entry.get("accession", "")
            entry["source_type"] = "pathogen_protein"

            # Deduplicate by accession
            if acc and acc in seen_accessions:
                continue
            if acc:
                seen_accessions.add(acc)

            # Embed Gemini analysis if available
            kp_info = va_key_prots.get(gene)
            if kp_info:
                entry["role"] = kp_info.get("role", "")
                entry["drug_target_relevance"] = kp_info.get("drug_target_relevance", "")
                entry["drug_target_explanation"] = kp_info.get("drug_target_explanation", "")
                entry["known_inhibitors"] = kp_info.get("known_inhibitors", [])
                entry["mutation_sensitivity"] = kp_info.get("mutation_sensitivity", "")

            mutation_info = va_mutations.get(gene)
            if mutation_info:
                entry["reference_sequence"] = entry.get("sequence", "")
                entry["reference_url"] = mutation_info.get("reference_url", "")
                entry["country_variants"] = {}
                for country, cv in mutation_info.get("country_variants", {}).items():
                    entry["country_variants"][country] = {
                        "accession": cv.get("accession", ""),
                        "ncbi_url": cv.get("ncbi_url", ""),
                        "organism": cv.get("organism", ""),
                        "sequence_length": cv.get("sequence_length", 0),
                        "identity_percent": cv.get("identity_percent", 0),
                        "total_mutations": cv.get("total_mutations", 0),
                        "mutations": cv.get("mutations", [])[:10],
                        "impact_analysis": cv.get("impact_analysis"),
                    }

            enhanced_proteins.append(entry)

        # Merge geographic sequences (only countries with data)
        geo_seqs = result.get("geographic_sequences")
        if geo_seqs and enhanced_proteins:
            filtered_geo = {k: v for k, v in geo_seqs.items() if v.get("sequences_found", 0) > 0}
            if filtered_geo:
                for ep in enhanced_proteins:
                    if ep.get("source_type") == "pathogen_protein":
                        ep["geographic_sequences"] = filtered_geo
                        break

        # Filter out empty country_variants from all proteins
        for ep in enhanced_proteins:
            cv = ep.get("country_variants")
            if cv:
                ep["country_variants"] = {k: v for k, v in cv.items() if v.get("total_mutations", 0) > 0 or v.get("accession")}

        _save("proteins.json", enhanced_proteins)
        compounds = result.get("known_compounds", [])
        for c in compounds:
            c["source_type"] = "antiviral_compound"
        _save("drugs.json", _categorize_drugs_list(compounds, query_term, "pathogen"))

    # ── Target Search ────────────────────────────────────────────────
    elif "Target" in mode:
        _save("info.json", result.get("section_1_info", {}))
        _save("diseases.json", result.get("section_2_summary", []))

        details = result.get("section_3_details", {})
        # Merge structures into proteins.json
        struct_data = details.get("structures")
        proteins_out = []
        if struct_data:
            proteins_out.append({"source_type": "human_target", **struct_data})
        _save("proteins.json", proteins_out)

        drugs = details.get("known_drugs", [])
        for d in drugs:
            d["source_type"] = "host_drug"
        _save("drugs.json", _categorize_drugs_list(drugs, query_term, "target"))


    # ── Disease Search ───────────────────────────────────────────────
    elif "Disease" in mode:
        _save("info.json", result.get("section_1_info", {}))
        _save("targets_summary.json", result.get("section_2_summary", []))

        details = result.get("section_3_details", {})
        targets_details = details.get("targets_details", {})

        all_drugs: List[Dict[str, Any]] = []
        all_proteins: List[Dict[str, Any]] = []

        for gene, tdata in targets_details.items():
            # Collect drugs per target
            for drug in tdata.get("drugs", []):
                drug["target"] = gene
                drug["source_type"] = "host_drug"
                all_drugs.append(drug)
            # Collect structures per target → into proteins.json
            struct = tdata.get("structures")
            if struct:
                all_proteins.append({"source_type": "human_target", "target": gene, **struct})

        # Merge pathogen data if dual-mode
        pathogen = result.get("pathogen_data")
        if pathogen:
            _save("pathogen_info.json", {
                "organism": pathogen.get("organism"),
                "common_name": pathogen.get("common_name"),
                "taxonomy_id": pathogen.get("taxonomy_id"),
                "lineage": pathogen.get("lineage", []),
            })
            # Merge pathogen proteins into proteins.json (enhanced with country variants)
            va = pathogen.get("variant_analysis") or {}
            va_mutations = {e["gene"]: e for e in va.get("mutation_analysis", [])}
            va_key_prots = {kp.get("gene", ""): kp for kp in va.get("key_proteins", [])}

            seen_pathogen_acc = set()
            for p in pathogen.get("key_proteins", []):
                gene = p.get("gene", "")
                acc = p.get("accession", "")
                entry = dict(p)
                entry["source_type"] = "pathogen_protein"

                # Deduplicate by accession
                if acc and acc in seen_pathogen_acc:
                    continue
                if acc:
                    seen_pathogen_acc.add(acc)

                # Embed key protein analysis from Gemini
                kp_info = va_key_prots.get(gene)
                if kp_info:
                    entry["role"] = kp_info.get("role", "")
                    entry["drug_target_relevance"] = kp_info.get("drug_target_relevance", "")
                    entry["drug_target_explanation"] = kp_info.get("drug_target_explanation", "")
                    entry["known_inhibitors"] = kp_info.get("known_inhibitors", [])
                    entry["mutation_sensitivity"] = kp_info.get("mutation_sensitivity", "")

                # Embed country-specific variant sequences
                mutation_info = va_mutations.get(gene)
                if mutation_info:
                    entry["reference_sequence"] = entry.get("sequence", "")
                    entry["reference_url"] = mutation_info.get("reference_url", "")
                    entry["country_variants"] = {}
                    for country, cv in mutation_info.get("country_variants", {}).items():
                        entry["country_variants"][country] = {
                            "accession": cv.get("accession", ""),
                            "ncbi_url": cv.get("ncbi_url", ""),
                            "organism": cv.get("organism", ""),
                            "sequence_length": cv.get("sequence_length", 0),
                            "identity_percent": cv.get("identity_percent", 0),
                            "total_mutations": cv.get("total_mutations", 0),
                            "mutations": cv.get("mutations", [])[:10],
                            "impact_analysis": cv.get("impact_analysis"),
                        }

                all_proteins.append(entry)

            # Embed geographic sequences (only countries with data)
            geo_seqs = pathogen.get("geographic_sequences")
            if geo_seqs:
                filtered_geo = {k: v for k, v in geo_seqs.items() if v.get("sequences_found", 0) > 0}
                if filtered_geo:
                    for ep in all_proteins:
                        if ep.get("source_type") == "pathogen_protein":
                            ep["geographic_sequences"] = filtered_geo
                            break

            # Filter out empty country_variants
            for ep in all_proteins:
                cv = ep.get("country_variants")
                if cv:
                    ep["country_variants"] = {k: v for k, v in cv.items() if v.get("total_mutations", 0) > 0 or v.get("accession")}

            # When pathogen data exists, remove OpenTargets human_targets (TLR9, ABO etc.)
            # User wants ONLY pathogen drug targets, not generic disease associations
            all_proteins = [p for p in all_proteins
                            if p.get("source_type") not in ("human_target", "host_target")]

            # Merge pathogen compounds into drugs.json
            for c in pathogen.get("known_compounds", []):
                c["source_type"] = "antiviral_compound"
                all_drugs.append(c)

        # De-duplicate drugs: same SMILES = same compound (salt forms)
        seen_smiles: Dict[str, int] = {}  # smiles → index in deduped list
        deduped_drugs: List[Dict[str, Any]] = []
        for drug in all_drugs:
            smiles = drug.get("smiles")
            if smiles and smiles in seen_smiles:
                # Keep the entry with higher clinical phase
                idx = seen_smiles[smiles]
                existing_phase = deduped_drugs[idx].get("phase") or 0
                new_phase = drug.get("phase") or 0
                if new_phase > existing_phase:
                    deduped_drugs[idx] = drug
                continue
            key_idx = len(deduped_drugs)
            deduped_drugs.append(drug)
            if smiles:
                seen_smiles[smiles] = key_idx
        all_drugs = deduped_drugs

        _save("proteins.json", all_proteins)
        _save("drugs.json", _categorize_drugs_list(all_drugs, query_term, "disease"))


    # ── Fallback (ambiguous / error) ─────────────────────────────────
    else:
        _save("result.json", result)

    # Summary index
    _save("summary.json", {
        "engine_version": VERSION,
        "query": query_term,
        "mode": mode,
        "files": written_files,
        "total_files": len(written_files),
    })

    log.info("Output → %s/  (%d files: %s)", out_dir, len(written_files), ", ".join(written_files))


# ═══════════════════════════════════════════════════════════════════════════
#  CLI
# ═══════════════════════════════════════════════════════════════════════════
def main() -> None:
    """Entry point."""
    parser = argparse.ArgumentParser(
        prog="biopharma_intelligence",
        description=f"Biopharma Intelligence Engine v{VERSION} — Disease & Target Analysis",
    )
    sub = parser.add_subparsers(dest="command", help="Available commands")

    # query
    q = sub.add_parser("query", help="Query a disease or target")
    q.add_argument("term", help='e.g. "Alzheimer disease" or "GDF15"')
    q.add_argument("--max-targets",  type=int, default=15)
    q.add_argument("--max-diseases", type=int, default=50)
    q.add_argument("--max-pdb",      type=int, default=50)
    q.add_argument("--max-drugs",    type=int, default=50)
    q.add_argument("--workers",      type=int, default=3)
    q.add_argument("--output",       type=str, help="Output directory for JSON files")
    q.add_argument("--country",      type=str, default="", help="Country filter for geographic sequences (e.g. Iran, China, USA)")

    # batch
    b = sub.add_parser("batch", help="Batch-query multiple items")
    b.add_argument("--mode", choices=["targets", "diseases"], default="targets")
    b.add_argument("--items", nargs="+", required=True)
    b.add_argument("--output-dir", default="batch_output")
    b.add_argument("--max-targets",  type=int, default=5)
    b.add_argument("--max-diseases", type=int, default=5)
    b.add_argument("--max-pdb",      type=int, default=2)
    b.add_argument("--max-drugs",    type=int, default=3)
    b.add_argument("--timeout",      type=int, default=120)

    args = parser.parse_args()
    if not args.command:
        parser.print_help()
        sys.exit(1)

    if args.command == "query":
        log.info("Query: '%s'  (targets=%d diseases=%d pdb=%d drugs=%d workers=%d)",
                 args.term, args.max_targets, args.max_diseases, args.max_pdb, args.max_drugs, args.workers)

        engine = BiopharmaEngine()
        result = engine.query(
            args.term,
            max_targets=args.max_targets, max_diseases=args.max_diseases,
            max_pdb=args.max_pdb, max_drugs=args.max_drugs, max_workers=args.workers,
            country=args.country,
        )

        if args.output:
            _write_split_output(result, args.output, args.term)
        else:
            print(json.dumps(result, indent=2, ensure_ascii=False))

    elif args.command == "batch":
        BiopharmaEngine.batch_query(
            items=args.items, output_dir=args.output_dir, mode=args.mode,
            max_targets=args.max_targets, max_diseases=args.max_diseases,
            max_pdb=args.max_pdb, max_drugs=args.max_drugs, timeout=args.timeout,
        )


if __name__ == "__main__":
    main()
