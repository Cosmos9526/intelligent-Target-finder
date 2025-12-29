import sys
import requests
import csv
from utils import make_request
from rdkit import Chem
from rdkit.Chem import Descriptors
import time

class SmilesScout:
    def __init__(self):
        # Using CheMBL as the primary and only source per user request
        pass

    def calculate_properties(self, smiles):
        """Calculates Lipinski properties using RDKit."""
        if not smiles:
            return None
        
        try:
            mol = Chem.MolFromSmiles(smiles)
            if not mol:
                return None
            
            mw = Descriptors.MolWt(mol)
            logp = Descriptors.MolLogP(mol)
            hbd = Descriptors.NumHDonors(mol)
            hba = Descriptors.NumHAcceptors(mol)
            
            # Lipinski Rule Count (Violations)
            # MW <= 500, LogP <= 5, HBD <= 5, HBA <= 10
            violations = 0
            if mw > 500: violations += 1
            if logp > 5: violations += 1
            if hbd > 5: violations += 1
            if hba > 10: violations += 1
            
            return {
                "mw": round(mw, 2),
                "logp": round(logp, 2),
                "hbd": hbd,
                "hba": hba,
                "lipinski_violations": violations,
                "pass_lipinski": violations <= 1
            }
        except:
            return None

    def get_drug_info(self, drug_name):
        """
        Returns { smiles: str, properties: dict }
        """
        smiles = self.get_smiles(drug_name) 
        props = self.calculate_properties(smiles)
        return {"smiles": smiles, "properties": props}

    def clean_drug_name(self, drug_name):
        """
        Cleans drug name by removing common salts/suffixes.
        e.g. "GALANTAMINE HYDROBROMIDE" -> "GALANTAMINE"
        """
        exclusions = ["HYDROCHLORIDE", "HYDROBROMIDE", "SODIUM", "POTASSIUM", "CALCIUM", "SULFATE", "PHOSPHATE", "ACETATE", "CITRATE"]
        clean_name = drug_name.upper()
        for exc in exclusions:
            clean_name = clean_name.replace(exc, "").strip()
        return clean_name

    def get_smiles_from_chembl(self, drug_name):
        """
        Attempts to fetch SMILES from CheMBL API by drug name.
        """
        base_url = "https://www.ebi.ac.uk/chembl/api/data/molecule"
        # Search for molecule by name (case insensitive usually handled by API, but we provide upper)
        # Using exact search or filter
        try:
             # Search endpoint
             search_url = f"{base_url}/search?q={drug_name}&format=json"
             data = make_request(search_url)
             if data and 'molecules' in data and len(data['molecules']) > 0:
                 # Check for exact match or high confidence
                 mol = data['molecules'][0]
                 if mol.get('molecule_structures'):
                     return mol['molecule_structures'].get('canonical_smiles')
        except:
             pass
        return None

    def get_smiles(self, drug_name):
        """
        Strategy:
        1. Try CheMBL (Fast, Reliable).
        2. Try PubChem (Fallback).
        """
        if not drug_name:
            return None
            
        clean_name = self.clean_drug_name(drug_name)
        
        # Priority 1: CheMBL
        # This is now the ONLY source per user request
        chembl_smiles = self.get_smiles_from_chembl(clean_name)
        if chembl_smiles:
            return chembl_smiles

        return None
