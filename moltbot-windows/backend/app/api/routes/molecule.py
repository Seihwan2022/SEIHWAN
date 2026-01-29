"""Molecule-related API routes."""

from fastapi import APIRouter, HTTPException
from pydantic import BaseModel
from typing import Optional
import base64
import io

try:
    from rdkit import Chem
    from rdkit.Chem import AllChem, Draw, Descriptors
    from rdkit.Chem.Draw import rdMolDraw2D
    RDKIT_AVAILABLE = True
except ImportError:
    RDKIT_AVAILABLE = False

router = APIRouter()


class ConvertRequest(BaseModel):
    input: str
    input_format: str
    output_format: str


class ImageRequest(BaseModel):
    smiles: str
    width: int = 300
    height: int = 300


class Structure3DRequest(BaseModel):
    smiles: str


class SimilarityRequest(BaseModel):
    smiles: str
    threshold: float = 0.7
    limit: int = 50
    databases: list[str] = ["local", "pubchem"]


class SubstructureRequest(BaseModel):
    smarts: str
    limit: int = 100


@router.post("/convert")
async def convert_molecule(request: ConvertRequest):
    """Convert molecule between different formats."""
    if not RDKIT_AVAILABLE:
        raise HTTPException(status_code=503, detail="RDKit not available")

    try:
        mol = None

        # Parse input
        if request.input_format.lower() == "smiles":
            mol = Chem.MolFromSmiles(request.input)
        elif request.input_format.lower() == "mol":
            mol = Chem.MolFromMolBlock(request.input)
        elif request.input_format.lower() == "inchi":
            mol = Chem.MolFromInchi(request.input)

        if mol is None:
            raise HTTPException(status_code=400, detail="Could not parse input molecule")

        # Convert to output format
        result = None
        if request.output_format.lower() == "smiles":
            result = Chem.MolToSmiles(mol)
        elif request.output_format.lower() == "mol":
            result = Chem.MolToMolBlock(mol)
        elif request.output_format.lower() == "inchi":
            result = Chem.MolToInchi(mol)
        elif request.output_format.lower() == "inchikey":
            result = Chem.MolToInchiKey(mol)

        if result is None:
            raise HTTPException(status_code=400, detail="Could not convert to output format")

        return {"success": True, "data": {"result": result}}

    except Exception as e:
        raise HTTPException(status_code=400, detail=str(e))


@router.post("/image2d")
async def get_2d_image(request: ImageRequest):
    """Generate 2D structure image."""
    if not RDKIT_AVAILABLE:
        raise HTTPException(status_code=503, detail="RDKit not available")

    try:
        mol = Chem.MolFromSmiles(request.smiles)
        if mol is None:
            raise HTTPException(status_code=400, detail="Invalid SMILES")

        # Generate 2D coordinates if needed
        AllChem.Compute2DCoords(mol)

        # Draw molecule
        drawer = rdMolDraw2D.MolDraw2DCairo(request.width, request.height)
        drawer.drawOptions().addStereoAnnotation = True
        drawer.DrawMolecule(mol)
        drawer.FinishDrawing()

        # Return PNG image
        png_data = drawer.GetDrawingText()
        return {
            "success": True,
            "data": {
                "image": base64.b64encode(png_data).decode('utf-8'),
                "format": "png"
            }
        }

    except Exception as e:
        raise HTTPException(status_code=400, detail=str(e))


@router.post("/structure3d")
async def get_3d_structure(request: Structure3DRequest):
    """Generate 3D structure with coordinates."""
    if not RDKIT_AVAILABLE:
        raise HTTPException(status_code=503, detail="RDKit not available")

    try:
        mol = Chem.MolFromSmiles(request.smiles)
        if mol is None:
            raise HTTPException(status_code=400, detail="Invalid SMILES")

        # Add hydrogens
        mol = Chem.AddHs(mol)

        # Generate 3D coordinates
        AllChem.EmbedMolecule(mol, randomSeed=42)
        AllChem.MMFFOptimizeMolecule(mol)

        # Get mol block
        mol_block = Chem.MolToMolBlock(mol)

        # Extract coordinates
        conformer = mol.GetConformer()
        coordinates = []
        for i in range(mol.GetNumAtoms()):
            pos = conformer.GetAtomPosition(i)
            coordinates.append([pos.x, pos.y, pos.z])

        return {
            "success": True,
            "data": {
                "mol_block": mol_block,
                "coordinates": coordinates
            }
        }

    except Exception as e:
        raise HTTPException(status_code=400, detail=str(e))


@router.post("/similarity")
async def similarity_search(request: SimilarityRequest):
    """Perform similarity search against databases."""
    if not RDKIT_AVAILABLE:
        raise HTTPException(status_code=503, detail="RDKit not available")

    try:
        mol = Chem.MolFromSmiles(request.smiles)
        if mol is None:
            raise HTTPException(status_code=400, detail="Invalid SMILES")

        # Generate fingerprint
        fp = AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048)

        # TODO: Implement actual database search
        # For now, return mock results
        results = []

        return {"success": True, "data": results}

    except Exception as e:
        raise HTTPException(status_code=400, detail=str(e))


@router.post("/substructure")
async def substructure_search(request: SubstructureRequest):
    """Perform substructure search."""
    if not RDKIT_AVAILABLE:
        raise HTTPException(status_code=503, detail="RDKit not available")

    try:
        pattern = Chem.MolFromSmarts(request.smarts)
        if pattern is None:
            raise HTTPException(status_code=400, detail="Invalid SMARTS pattern")

        # TODO: Implement actual database search
        results = []

        return {"success": True, "data": results}

    except Exception as e:
        raise HTTPException(status_code=400, detail=str(e))
