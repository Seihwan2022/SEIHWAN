"""Peptide analysis API routes."""

from fastapi import APIRouter, HTTPException
from pydantic import BaseModel
from typing import Optional
import math

router = APIRouter()

# Amino acid properties
AMINO_ACIDS = {
    'A': {'name': 'Alanine', 'mw': 89.09, 'pKa': 2.34, 'pKb': 9.69, 'pI': 6.00, 'hydropathy': 1.8},
    'R': {'name': 'Arginine', 'mw': 174.20, 'pKa': 2.17, 'pKb': 9.04, 'pI': 10.76, 'hydropathy': -4.5},
    'N': {'name': 'Asparagine', 'mw': 132.12, 'pKa': 2.02, 'pKb': 8.80, 'pI': 5.41, 'hydropathy': -3.5},
    'D': {'name': 'Aspartic acid', 'mw': 133.10, 'pKa': 1.88, 'pKb': 9.60, 'pI': 2.77, 'hydropathy': -3.5},
    'C': {'name': 'Cysteine', 'mw': 121.16, 'pKa': 1.96, 'pKb': 10.28, 'pI': 5.07, 'hydropathy': 2.5},
    'E': {'name': 'Glutamic acid', 'mw': 147.13, 'pKa': 2.19, 'pKb': 9.67, 'pI': 3.22, 'hydropathy': -3.5},
    'Q': {'name': 'Glutamine', 'mw': 146.15, 'pKa': 2.17, 'pKb': 9.13, 'pI': 5.65, 'hydropathy': -3.5},
    'G': {'name': 'Glycine', 'mw': 75.07, 'pKa': 2.34, 'pKb': 9.60, 'pI': 5.97, 'hydropathy': -0.4},
    'H': {'name': 'Histidine', 'mw': 155.16, 'pKa': 1.82, 'pKb': 9.17, 'pI': 7.59, 'hydropathy': -3.2},
    'I': {'name': 'Isoleucine', 'mw': 131.18, 'pKa': 2.36, 'pKb': 9.60, 'pI': 6.02, 'hydropathy': 4.5},
    'L': {'name': 'Leucine', 'mw': 131.18, 'pKa': 2.36, 'pKb': 9.60, 'pI': 5.98, 'hydropathy': 3.8},
    'K': {'name': 'Lysine', 'mw': 146.19, 'pKa': 2.18, 'pKb': 8.95, 'pI': 9.74, 'hydropathy': -3.9},
    'M': {'name': 'Methionine', 'mw': 149.21, 'pKa': 2.28, 'pKb': 9.21, 'pI': 5.74, 'hydropathy': 1.9},
    'F': {'name': 'Phenylalanine', 'mw': 165.19, 'pKa': 1.83, 'pKb': 9.13, 'pI': 5.48, 'hydropathy': 2.8},
    'P': {'name': 'Proline', 'mw': 115.13, 'pKa': 1.99, 'pKb': 10.60, 'pI': 6.30, 'hydropathy': -1.6},
    'S': {'name': 'Serine', 'mw': 105.09, 'pKa': 2.21, 'pKb': 9.15, 'pI': 5.68, 'hydropathy': -0.8},
    'T': {'name': 'Threonine', 'mw': 119.12, 'pKa': 2.09, 'pKb': 9.10, 'pI': 5.60, 'hydropathy': -0.7},
    'W': {'name': 'Tryptophan', 'mw': 204.23, 'pKa': 2.83, 'pKb': 9.39, 'pI': 5.89, 'hydropathy': -0.9},
    'Y': {'name': 'Tyrosine', 'mw': 181.19, 'pKa': 2.20, 'pKb': 9.11, 'pI': 5.66, 'hydropathy': -1.3},
    'V': {'name': 'Valine', 'mw': 117.15, 'pKa': 2.32, 'pKb': 9.62, 'pI': 5.96, 'hydropathy': 4.2},
}

# Instability index weights
INSTABILITY_WEIGHTS = {
    'WW': 1.0, 'WC': 1.0, 'WM': 24.68, 'WH': 24.68, 'WY': 1.0,
    'WF': 1.0, 'WQ': 1.0, 'WN': 13.34, 'WI': 1.0, 'WR': 1.0,
    'WD': 1.0, 'WE': 1.0, 'WK': 1.0, 'WV': -7.49, 'WS': 1.0,
    'WT': -14.03, 'WP': 1.0, 'WA': -14.03, 'WG': -9.37, 'WL': 13.34,
}


class PeptideRequest(BaseModel):
    sequence: str


class CPPRequest(BaseModel):
    sequence: str


class StructureRequest(BaseModel):
    sequence: str


def validate_sequence(sequence: str) -> tuple[bool, str]:
    """Validate peptide sequence."""
    sequence = sequence.upper().replace(' ', '').replace('\n', '')
    invalid_chars = set(sequence) - set(AMINO_ACIDS.keys())
    if invalid_chars:
        return False, f"Invalid amino acids: {', '.join(invalid_chars)}"
    return True, sequence


def calculate_mw(sequence: str) -> float:
    """Calculate molecular weight."""
    mw = sum(AMINO_ACIDS[aa]['mw'] for aa in sequence)
    # Subtract water for each peptide bond
    mw -= (len(sequence) - 1) * 18.015
    return mw


def calculate_pi(sequence: str) -> float:
    """Calculate isoelectric point."""
    # Simplified pI calculation
    positive = sequence.count('K') + sequence.count('R') + sequence.count('H')
    negative = sequence.count('D') + sequence.count('E')

    if positive == 0 and negative == 0:
        return 7.0
    elif positive > negative:
        return 9.0 + (positive - negative) * 0.5
    else:
        return 5.0 - (negative - positive) * 0.5


def calculate_charge(sequence: str, ph: float = 7.0) -> float:
    """Calculate net charge at given pH."""
    charge = 0.0

    # N-terminus
    charge += 1 / (1 + 10**(ph - 9.69))

    # C-terminus
    charge -= 1 / (1 + 10**(2.34 - ph))

    # Charged amino acids
    for aa in sequence:
        if aa == 'K':
            charge += 1 / (1 + 10**(ph - 10.53))
        elif aa == 'R':
            charge += 1 / (1 + 10**(ph - 12.48))
        elif aa == 'H':
            charge += 1 / (1 + 10**(ph - 6.00))
        elif aa == 'D':
            charge -= 1 / (1 + 10**(3.65 - ph))
        elif aa == 'E':
            charge -= 1 / (1 + 10**(4.25 - ph))
        elif aa == 'C':
            charge -= 1 / (1 + 10**(8.18 - ph))
        elif aa == 'Y':
            charge -= 1 / (1 + 10**(10.07 - ph))

    return round(charge, 2)


def calculate_gravy(sequence: str) -> float:
    """Calculate Grand Average of Hydropathy (GRAVY)."""
    if not sequence:
        return 0.0
    total = sum(AMINO_ACIDS[aa]['hydropathy'] for aa in sequence)
    return round(total / len(sequence), 3)


def calculate_instability_index(sequence: str) -> float:
    """Calculate instability index."""
    if len(sequence) < 2:
        return 0.0

    total = 0.0
    for i in range(len(sequence) - 1):
        dipeptide = sequence[i:i+2]
        total += INSTABILITY_WEIGHTS.get(dipeptide, 1.0)

    return round((10.0 / len(sequence)) * total, 2)


def calculate_aromaticity(sequence: str) -> float:
    """Calculate aromaticity (fraction of aromatic amino acids)."""
    if not sequence:
        return 0.0
    aromatic = sequence.count('F') + sequence.count('W') + sequence.count('Y')
    return round(aromatic / len(sequence), 4)


@router.post("/analyze")
async def analyze_peptide(request: PeptideRequest):
    """Analyze peptide sequence and calculate properties."""
    valid, result = validate_sequence(request.sequence)
    if not valid:
        raise HTTPException(status_code=400, detail=result)

    sequence = result

    try:
        peptide = {
            "id": "",
            "sequence": sequence,
            "length": len(sequence),
            "mw": round(calculate_mw(sequence), 2),
            "pI": round(calculate_pi(sequence), 2),
            "charge": calculate_charge(sequence),
            "gravy": calculate_gravy(sequence),
            "instability_index": calculate_instability_index(sequence),
            "aromaticity": calculate_aromaticity(sequence),
        }

        return {"success": True, "data": peptide}

    except Exception as e:
        raise HTTPException(status_code=400, detail=str(e))


@router.post("/cpp")
async def predict_cpp(request: CPPRequest):
    """Predict Cell-Penetrating Peptide (CPP) probability."""
    valid, result = validate_sequence(request.sequence)
    if not valid:
        raise HTTPException(status_code=400, detail=result)

    sequence = result

    try:
        # CPP prediction features
        length = len(sequence)
        charge = calculate_charge(sequence)
        gravy = calculate_gravy(sequence)
        aromaticity = calculate_aromaticity(sequence)

        # Amino acid composition features
        arg_content = sequence.count('R') / length
        lys_content = sequence.count('K') / length
        positive_content = (sequence.count('R') + sequence.count('K') + sequence.count('H')) / length
        hydrophobic_content = sum(1 for aa in sequence if aa in 'AILMFVW') / length

        # Simplified CPP probability model
        # Real implementation would use trained ML model
        probability = 0.3

        # Positive charge contribution
        if charge > 3:
            probability += 0.2
        if positive_content > 0.3:
            probability += 0.15

        # Arginine-rich contribution
        if arg_content > 0.2:
            probability += 0.15

        # Amphipathicity contribution
        if hydrophobic_content > 0.3 and positive_content > 0.2:
            probability += 0.1

        # Length contribution
        if 8 <= length <= 30:
            probability += 0.1

        probability = min(1.0, probability)

        features = {
            "length": length,
            "net_charge": charge,
            "gravy": gravy,
            "aromaticity": aromaticity,
            "arg_content": round(arg_content, 3),
            "lys_content": round(lys_content, 3),
            "positive_content": round(positive_content, 3),
            "hydrophobic_content": round(hydrophobic_content, 3),
        }

        result = {
            "probability": round(probability, 3),
            "classification": "CPP" if probability > 0.5 else "Non-CPP",
            "features": features
        }

        return {"success": True, "data": result}

    except Exception as e:
        raise HTTPException(status_code=400, detail=str(e))


@router.post("/structure")
async def predict_structure(request: StructureRequest):
    """Predict peptide 3D structure (placeholder for ESMFold/AlphaFold integration)."""
    valid, result = validate_sequence(request.sequence)
    if not valid:
        raise HTTPException(status_code=400, detail=result)

    sequence = result

    if len(sequence) > 100:
        raise HTTPException(
            status_code=400,
            detail="Sequence too long. Maximum length is 100 amino acids."
        )

    try:
        # TODO: Integrate with ESMFold or AlphaFold API
        # For now, return a placeholder response

        # Mock PDB structure (would be replaced with actual prediction)
        mock_pdb = f"""HEADER    PEPTIDE
TITLE     Predicted structure for peptide
SEQRES   1 A   {len(sequence)}  {' '.join(sequence[i:i+3].upper() for i in range(0, len(sequence), 3))}
ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N
ATOM      2  CA  ALA A   1       1.458   0.000   0.000  1.00  0.00           C
ATOM      3  C   ALA A   1       2.009   1.420   0.000  1.00  0.00           C
ATOM      4  O   ALA A   1       1.246   2.390   0.000  1.00  0.00           O
END
"""

        return {
            "success": True,
            "data": {
                "pdb": mock_pdb,
                "confidence": 0.75  # Mock confidence score
            }
        }

    except Exception as e:
        raise HTTPException(status_code=400, detail=str(e))
