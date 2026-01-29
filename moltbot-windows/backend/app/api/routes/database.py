"""Database search API routes for external databases."""

from fastapi import APIRouter, HTTPException
from pydantic import BaseModel
from typing import Optional
import httpx
import asyncio

router = APIRouter()

PUBCHEM_BASE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
CHEMBL_BASE = "https://www.ebi.ac.uk/chembl/api/data"
PDB_BASE = "https://files.rcsb.org/download"


class SearchRequest(BaseModel):
    query: str
    search_type: str = "name"
    limit: int = 20


@router.get("/pubchem")
async def search_pubchem(query: str, search_type: str = "name", limit: int = 20):
    """Search PubChem database."""
    try:
        async with httpx.AsyncClient(timeout=30.0) as client:
            if search_type == "name":
                # Search by name
                url = f"{PUBCHEM_BASE}/compound/name/{query}/property/MolecularFormula,MolecularWeight,CanonicalSMILES,IUPACName/JSON"
            elif search_type == "smiles":
                # Search by SMILES
                url = f"{PUBCHEM_BASE}/compound/smiles/{query}/property/MolecularFormula,MolecularWeight,CanonicalSMILES,IUPACName/JSON"
            else:
                raise HTTPException(status_code=400, detail="Invalid search type")

            response = await client.get(url)

            if response.status_code == 404:
                return {"success": True, "data": []}

            if response.status_code != 200:
                raise HTTPException(
                    status_code=response.status_code,
                    detail="PubChem API error"
                )

            data = response.json()
            properties = data.get("PropertyTable", {}).get("Properties", [])

            results = []
            for prop in properties[:limit]:
                results.append({
                    "source": "pubchem",
                    "id": str(prop.get("CID", "")),
                    "smiles": prop.get("CanonicalSMILES", ""),
                    "name": prop.get("IUPACName", "Unknown"),
                    "properties": {
                        "mw": prop.get("MolecularWeight"),
                        "formula": prop.get("MolecularFormula"),
                    }
                })

            return {"success": True, "data": results}

    except httpx.TimeoutException:
        raise HTTPException(status_code=504, detail="PubChem request timed out")
    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))


@router.get("/chembl")
async def search_chembl(query: str, search_type: str = "name", limit: int = 20):
    """Search ChEMBL database."""
    try:
        async with httpx.AsyncClient(timeout=30.0) as client:
            if search_type == "name":
                url = f"{CHEMBL_BASE}/molecule/search.json?q={query}&limit={limit}"
            elif search_type == "smiles":
                # ChEMBL SMILES search
                url = f"{CHEMBL_BASE}/molecule.json?molecule_structures__canonical_smiles__flexmatch={query}&limit={limit}"
            else:
                raise HTTPException(status_code=400, detail="Invalid search type")

            response = await client.get(url)

            if response.status_code != 200:
                return {"success": True, "data": []}

            data = response.json()
            molecules = data.get("molecules", [])

            results = []
            for mol in molecules[:limit]:
                structures = mol.get("molecule_structures", {}) or {}
                properties = mol.get("molecule_properties", {}) or {}

                smiles = structures.get("canonical_smiles", "")
                if not smiles:
                    continue

                results.append({
                    "source": "chembl",
                    "id": mol.get("molecule_chembl_id", ""),
                    "smiles": smiles,
                    "name": mol.get("pref_name", "Unknown") or "Unknown",
                    "properties": {
                        "mw": properties.get("full_mwt"),
                        "logP": properties.get("alogp"),
                        "tpsa": properties.get("psa"),
                        "hbd": properties.get("hbd"),
                        "hba": properties.get("hba"),
                    }
                })

            return {"success": True, "data": results}

    except httpx.TimeoutException:
        raise HTTPException(status_code=504, detail="ChEMBL request timed out")
    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))


@router.get("/pdb/{pdb_id}")
async def fetch_pdb(pdb_id: str):
    """Fetch PDB structure from RCSB."""
    if len(pdb_id) != 4:
        raise HTTPException(status_code=400, detail="Invalid PDB ID format")

    try:
        async with httpx.AsyncClient(timeout=30.0) as client:
            url = f"{PDB_BASE}/{pdb_id.upper()}.pdb"
            response = await client.get(url)

            if response.status_code == 404:
                raise HTTPException(status_code=404, detail="PDB ID not found")

            if response.status_code != 200:
                raise HTTPException(
                    status_code=response.status_code,
                    detail="RCSB PDB API error"
                )

            pdb_content = response.text

            # Parse ligands from PDB
            ligands = parse_pdb_ligands(pdb_content)

            return {
                "success": True,
                "data": {
                    "pdb_content": pdb_content,
                    "pdb_id": pdb_id.upper(),
                    "ligands": ligands
                }
            }

    except httpx.TimeoutException:
        raise HTTPException(status_code=504, detail="RCSB PDB request timed out")
    except HTTPException:
        raise
    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))


def parse_pdb_ligands(pdb_content: str) -> list:
    """Parse ligands from PDB content."""
    ligands = set()
    excluded = {'HOH', 'WAT', 'DOD', 'SO4', 'PO4', 'GOL', 'EDO', 'ACE', 'NH2'}

    for line in pdb_content.split('\n'):
        if line.startswith('HETATM'):
            resname = line[17:20].strip()
            if resname and resname not in excluded:
                chain = line[21].strip() or 'A'
                resnum = line[22:26].strip()
                ligands.add((resname, chain, resnum))

    return [
        {"resname": lig[0], "chain": lig[1], "resnum": int(lig[2]) if lig[2].isdigit() else 0}
        for lig in ligands
    ]


@router.get("/target/{uniprot_id}")
async def get_target_info(uniprot_id: str):
    """Get target information from UniProt."""
    try:
        async with httpx.AsyncClient(timeout=30.0) as client:
            url = f"https://rest.uniprot.org/uniprotkb/{uniprot_id}.json"
            response = await client.get(url)

            if response.status_code == 404:
                raise HTTPException(status_code=404, detail="UniProt ID not found")

            if response.status_code != 200:
                raise HTTPException(
                    status_code=response.status_code,
                    detail="UniProt API error"
                )

            data = response.json()

            # Extract relevant information
            result = {
                "id": uniprot_id,
                "name": data.get("proteinDescription", {}).get("recommendedName", {}).get("fullName", {}).get("value", "Unknown"),
                "gene": "",
                "organism": data.get("organism", {}).get("scientificName", "Unknown"),
                "sequence": data.get("sequence", {}).get("value", ""),
                "pathways": []
            }

            # Get gene name
            genes = data.get("genes", [])
            if genes:
                result["gene"] = genes[0].get("geneName", {}).get("value", "")

            # Get pathways from cross-references
            for xref in data.get("uniProtKBCrossReferences", []):
                if xref.get("database") == "Reactome":
                    for prop in xref.get("properties", []):
                        if prop.get("key") == "PathwayName":
                            result["pathways"].append(prop.get("value"))

            return {"success": True, "data": result}

    except httpx.TimeoutException:
        raise HTTPException(status_code=504, detail="UniProt request timed out")
    except HTTPException:
        raise
    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))
