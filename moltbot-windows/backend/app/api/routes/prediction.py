"""Prediction-related API routes for ADMET, properties, and drug-likeness."""

from fastapi import APIRouter, HTTPException
from pydantic import BaseModel
from typing import Optional
import math

try:
    from rdkit import Chem
    from rdkit.Chem import Descriptors, Lipinski, QED, AllChem
    from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams
    RDKIT_AVAILABLE = True
except ImportError:
    RDKIT_AVAILABLE = False

router = APIRouter()


class PredictionRequest(BaseModel):
    smiles: str


class DTIRequest(BaseModel):
    smiles: str
    target_ids: Optional[list[str]] = None


class DTARequest(BaseModel):
    smiles: str
    target_sequence: str


@router.post("/properties")
async def predict_properties(request: PredictionRequest):
    """Predict physicochemical properties."""
    if not RDKIT_AVAILABLE:
        raise HTTPException(status_code=503, detail="RDKit not available")

    try:
        mol = Chem.MolFromSmiles(request.smiles)
        if mol is None:
            raise HTTPException(status_code=400, detail="Invalid SMILES")

        properties = {
            "mw": Descriptors.MolWt(mol),
            "logP": Descriptors.MolLogP(mol),
            "tpsa": Descriptors.TPSA(mol),
            "hbd": Descriptors.NumHDonors(mol),
            "hba": Descriptors.NumHAcceptors(mol),
            "rotatable_bonds": Descriptors.NumRotatableBonds(mol),
            "heavy_atoms": Descriptors.HeavyAtomCount(mol),
            "aromatic_rings": Descriptors.NumAromaticRings(mol),
            "fraction_csp3": Descriptors.FractionCSP3(mol),
            "molar_refractivity": Descriptors.MolMR(mol),
        }

        return {"success": True, "data": properties}

    except Exception as e:
        raise HTTPException(status_code=400, detail=str(e))


@router.post("/druglikeness")
async def predict_druglikeness(request: PredictionRequest):
    """Predict drug-likeness scores and rule violations."""
    if not RDKIT_AVAILABLE:
        raise HTTPException(status_code=503, detail="RDKit not available")

    try:
        mol = Chem.MolFromSmiles(request.smiles)
        if mol is None:
            raise HTTPException(status_code=400, detail="Invalid SMILES")

        # Calculate properties
        mw = Descriptors.MolWt(mol)
        logp = Descriptors.MolLogP(mol)
        hbd = Descriptors.NumHDonors(mol)
        hba = Descriptors.NumHAcceptors(mol)
        tpsa = Descriptors.TPSA(mol)
        rotatable_bonds = Descriptors.NumRotatableBonds(mol)

        # Lipinski's Rule of Five
        lipinski_violations = []
        if mw > 500:
            lipinski_violations.append(f"MW ({mw:.1f}) > 500")
        if logp > 5:
            lipinski_violations.append(f"LogP ({logp:.2f}) > 5")
        if hbd > 5:
            lipinski_violations.append(f"HBD ({hbd}) > 5")
        if hba > 10:
            lipinski_violations.append(f"HBA ({hba}) > 10")

        lipinski = {
            "passed": len(lipinski_violations) <= 1,
            "violations": len(lipinski_violations),
            "details": lipinski_violations if lipinski_violations else ["All criteria met"]
        }

        # Veber's Rules
        veber_violations = []
        if rotatable_bonds > 10:
            veber_violations.append(f"Rotatable bonds ({rotatable_bonds}) > 10")
        if tpsa > 140:
            veber_violations.append(f"TPSA ({tpsa:.1f}) > 140")

        veber = {
            "passed": len(veber_violations) == 0,
            "details": veber_violations if veber_violations else ["All criteria met"]
        }

        # Ghose Filter
        ghose_violations = []
        if mw < 160 or mw > 480:
            ghose_violations.append(f"MW ({mw:.1f}) not in range [160, 480]")
        if logp < -0.4 or logp > 5.6:
            ghose_violations.append(f"LogP ({logp:.2f}) not in range [-0.4, 5.6]")

        ghose = {
            "passed": len(ghose_violations) == 0,
            "violations": len(ghose_violations),
            "details": ghose_violations if ghose_violations else ["All criteria met"]
        }

        # Egan Filter (for oral bioavailability)
        egan_violations = []
        if tpsa > 131.6:
            egan_violations.append(f"TPSA ({tpsa:.1f}) > 131.6")
        if logp > 5.88:
            egan_violations.append(f"LogP ({logp:.2f}) > 5.88")

        egan = {
            "passed": len(egan_violations) == 0,
            "details": egan_violations if egan_violations else ["All criteria met"]
        }

        # Muegge Filter
        muegge_violations = []
        if mw < 200 or mw > 600:
            muegge_violations.append(f"MW ({mw:.1f}) not in range [200, 600]")
        if logp < -2 or logp > 5:
            muegge_violations.append(f"LogP ({logp:.2f}) not in range [-2, 5]")
        if tpsa > 150:
            muegge_violations.append(f"TPSA ({tpsa:.1f}) > 150")
        if hbd > 5:
            muegge_violations.append(f"HBD ({hbd}) > 5")
        if hba > 10:
            muegge_violations.append(f"HBA ({hba}) > 10")
        if rotatable_bonds > 15:
            muegge_violations.append(f"Rotatable bonds ({rotatable_bonds}) > 15")

        muegge = {
            "passed": len(muegge_violations) == 0,
            "violations": len(muegge_violations),
            "details": muegge_violations if muegge_violations else ["All criteria met"]
        }

        # QED Score
        qed_score = QED.qed(mol)

        # Synthetic Accessibility (simplified estimation)
        # Using a simplified heuristic based on molecular complexity
        sa_score = calculate_sa_score(mol)

        # PAINS Alerts
        pains_alerts = get_pains_alerts(mol)

        # Brenk Alerts (structural alerts for reactivity)
        brenk_alerts = []  # Would need additional filter catalog

        result = {
            "lipinski": lipinski,
            "veber": veber,
            "ghose": ghose,
            "egan": egan,
            "muegge": muegge,
            "pains_alerts": pains_alerts,
            "brenk_alerts": brenk_alerts,
            "qed": qed_score,
            "synthetic_accessibility": sa_score,
        }

        return {"success": True, "data": result}

    except Exception as e:
        raise HTTPException(status_code=400, detail=str(e))


@router.post("/admet")
async def predict_admet(request: PredictionRequest):
    """Predict ADMET properties."""
    if not RDKIT_AVAILABLE:
        raise HTTPException(status_code=503, detail="RDKit not available")

    try:
        mol = Chem.MolFromSmiles(request.smiles)
        if mol is None:
            raise HTTPException(status_code=400, detail="Invalid SMILES")

        # Calculate basic properties for ADMET estimation
        mw = Descriptors.MolWt(mol)
        logp = Descriptors.MolLogP(mol)
        tpsa = Descriptors.TPSA(mol)
        hbd = Descriptors.NumHDonors(mol)
        hba = Descriptors.NumHAcceptors(mol)
        rotatable_bonds = Descriptors.NumRotatableBonds(mol)
        aromatic_rings = Descriptors.NumAromaticRings(mol)

        # ADMET predictions (using simplified models)
        # In production, these would use trained ML models

        # Absorption
        caco2_pred = estimate_caco2(logp, tpsa, mw)
        hia_pred = estimate_hia(logp, tpsa, mw, hbd)
        pgp_substrate = estimate_pgp_substrate(mw, logp, hbd)
        pgp_inhibitor = estimate_pgp_inhibitor(mw, logp)
        bioavailability = calculate_bioavailability_score(mw, logp, tpsa, hbd, hba, rotatable_bonds)

        absorption = {
            "caco2_permeability": {
                "value": caco2_pred,
                "unit": "log Papp (cm/s)",
                "classification": "High" if caco2_pred > -5.15 else "Low"
            },
            "hia": {
                "value": hia_pred,
                "probability": hia_pred,
                "classification": "High" if hia_pred > 0.7 else "Low"
            },
            "pgp_substrate": {
                "probability": pgp_substrate,
                "classification": "Yes" if pgp_substrate > 0.5 else "No"
            },
            "pgp_inhibitor": {
                "probability": pgp_inhibitor,
                "classification": "Yes" if pgp_inhibitor > 0.5 else "No"
            },
            "bioavailability_score": bioavailability
        }

        # Distribution
        bbb_pred = estimate_bbb(logp, tpsa, mw, hbd)
        ppb_pred = estimate_ppb(logp, mw)
        vdss_pred = estimate_vdss(logp, mw)
        cns_pred = estimate_cns(logp, tpsa, mw, hbd)

        distribution = {
            "bbb_permeability": {
                "probability": bbb_pred,
                "classification": "BBB+" if bbb_pred > 0.5 else "BBB-"
            },
            "ppb": {
                "value": ppb_pred,
                "unit": "%"
            },
            "vdss": {
                "value": vdss_pred,
                "unit": "L/kg"
            },
            "cns_penetration": {
                "probability": cns_pred,
                "classification": "CNS+" if cns_pred > 0.5 else "CNS-"
            }
        }

        # Metabolism (CYP450 interactions)
        metabolism = {
            "cyp1a2_inhibitor": estimate_cyp_inhibition(mol, "1A2"),
            "cyp2c9_inhibitor": estimate_cyp_inhibition(mol, "2C9"),
            "cyp2c19_inhibitor": estimate_cyp_inhibition(mol, "2C19"),
            "cyp2d6_inhibitor": estimate_cyp_inhibition(mol, "2D6"),
            "cyp3a4_inhibitor": estimate_cyp_inhibition(mol, "3A4"),
            "cyp2d6_substrate": estimate_cyp_substrate(mol, "2D6"),
            "cyp3a4_substrate": estimate_cyp_substrate(mol, "3A4"),
        }

        # Excretion
        clearance_pred = estimate_clearance(mw, logp)
        half_life_pred = estimate_half_life(mw, logp, ppb_pred)

        excretion = {
            "clearance": {
                "value": clearance_pred,
                "unit": "mL/min/kg",
                "classification": "High" if clearance_pred > 15 else "Moderate" if clearance_pred > 5 else "Low"
            },
            "half_life": {
                "value": half_life_pred,
                "unit": "hours",
                "classification": "Long" if half_life_pred > 12 else "Moderate" if half_life_pred > 3 else "Short"
            }
        }

        # Toxicity
        herg_pred = estimate_herg(mw, logp, aromatic_rings)
        ames_pred = estimate_ames(mol)
        hepatotox_pred = estimate_hepatotoxicity(mw, logp, tpsa)
        skin_sens_pred = estimate_skin_sensitization(mol)
        carcinogenicity_pred = estimate_carcinogenicity(mol)
        ld50_pred = estimate_ld50(mw, logp)

        toxicity = {
            "herg_inhibition": {
                "probability": herg_pred,
                "classification": "Yes" if herg_pred > 0.5 else "No"
            },
            "ames_mutagenicity": {
                "probability": ames_pred,
                "classification": "Yes" if ames_pred > 0.5 else "No"
            },
            "hepatotoxicity": {
                "probability": hepatotox_pred,
                "classification": "Yes" if hepatotox_pred > 0.5 else "No"
            },
            "skin_sensitization": {
                "probability": skin_sens_pred,
                "classification": "Yes" if skin_sens_pred > 0.5 else "No"
            },
            "carcinogenicity": {
                "probability": carcinogenicity_pred,
                "classification": "Yes" if carcinogenicity_pred > 0.5 else "No"
            },
            "ld50": {
                "value": ld50_pred,
                "unit": "mg/kg",
                "classification": get_ld50_class(ld50_pred)
            }
        }

        result = {
            "absorption": absorption,
            "distribution": distribution,
            "metabolism": metabolism,
            "excretion": excretion,
            "toxicity": toxicity
        }

        return {"success": True, "data": result}

    except Exception as e:
        raise HTTPException(status_code=400, detail=str(e))


@router.post("/dti")
async def predict_dti(request: DTIRequest):
    """Predict drug-target interactions."""
    if not RDKIT_AVAILABLE:
        raise HTTPException(status_code=503, detail="RDKit not available")

    try:
        mol = Chem.MolFromSmiles(request.smiles)
        if mol is None:
            raise HTTPException(status_code=400, detail="Invalid SMILES")

        # Mock target predictions
        # In production, this would use trained DTI models
        mock_targets = [
            {
                "target_id": "CHEMBL203",
                "target_name": "Epidermal growth factor receptor",
                "gene_name": "EGFR",
                "uniprot_id": "P00533",
                "organism": "Homo sapiens",
                "binding_probability": 0.85,
                "binding_affinity": 7.2,
                "affinity_unit": "pKd",
                "interaction_type": "Inhibitor",
                "confidence_score": 0.78,
                "pathway": "EGFR signaling pathway"
            },
            {
                "target_id": "CHEMBL1862",
                "target_name": "Abl tyrosine kinase",
                "gene_name": "ABL1",
                "uniprot_id": "P00519",
                "organism": "Homo sapiens",
                "binding_probability": 0.72,
                "binding_affinity": 6.8,
                "affinity_unit": "pKd",
                "interaction_type": "Inhibitor",
                "confidence_score": 0.65,
                "pathway": "BCR-ABL signaling"
            },
        ]

        return {"success": True, "data": mock_targets}

    except Exception as e:
        raise HTTPException(status_code=400, detail=str(e))


@router.post("/dta")
async def predict_dta(request: DTARequest):
    """Predict drug-target binding affinity."""
    if not RDKIT_AVAILABLE:
        raise HTTPException(status_code=503, detail="RDKit not available")

    try:
        mol = Chem.MolFromSmiles(request.smiles)
        if mol is None:
            raise HTTPException(status_code=400, detail="Invalid SMILES")

        # Mock affinity prediction
        # In production, this would use trained DTA models
        affinity = 6.5 + (Descriptors.MolWt(mol) % 10) / 10

        return {
            "success": True,
            "data": {
                "affinity": affinity,
                "unit": "pKd"
            }
        }

    except Exception as e:
        raise HTTPException(status_code=400, detail=str(e))


# Helper functions for ADMET estimation
def calculate_sa_score(mol) -> float:
    """Calculate synthetic accessibility score (1-10)."""
    # Simplified SA score estimation
    mw = Descriptors.MolWt(mol)
    rings = Descriptors.RingCount(mol)
    stereo = len(Chem.FindMolChiralCenters(mol))

    score = 1 + (mw / 200) + (rings * 0.5) + (stereo * 0.8)
    return min(10, max(1, score))


def get_pains_alerts(mol) -> list[str]:
    """Get PAINS (Pan Assay Interference) alerts."""
    alerts = []
    try:
        params = FilterCatalogParams()
        params.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
        catalog = FilterCatalog(params)
        matches = catalog.GetMatches(mol)
        for match in matches:
            alerts.append(match.GetDescription())
    except Exception:
        pass
    return alerts


def estimate_caco2(logp: float, tpsa: float, mw: float) -> float:
    """Estimate Caco-2 permeability."""
    # Simplified model
    perm = -5.5 + (0.1 * logp) - (0.01 * tpsa) - (0.001 * mw)
    return max(-8, min(-4, perm))


def estimate_hia(logp: float, tpsa: float, mw: float, hbd: float) -> float:
    """Estimate Human Intestinal Absorption probability."""
    score = 0.8 - (tpsa / 500) - (hbd / 20) + (logp / 20)
    return max(0, min(1, score))


def estimate_pgp_substrate(mw: float, logp: float, hbd: float) -> float:
    """Estimate P-glycoprotein substrate probability."""
    prob = 0.3 + (mw / 2000) + (hbd / 20) - (logp / 20)
    return max(0, min(1, prob))


def estimate_pgp_inhibitor(mw: float, logp: float) -> float:
    """Estimate P-glycoprotein inhibitor probability."""
    prob = 0.2 + (mw / 1500) + (logp / 15)
    return max(0, min(1, prob))


def calculate_bioavailability_score(mw, logp, tpsa, hbd, hba, rotatable_bonds) -> float:
    """Calculate bioavailability score (0-1)."""
    score = 1.0
    if mw > 500:
        score -= 0.15
    if logp > 5:
        score -= 0.15
    if tpsa > 140:
        score -= 0.15
    if hbd > 5:
        score -= 0.15
    if hba > 10:
        score -= 0.15
    if rotatable_bonds > 10:
        score -= 0.15
    return max(0.1, score)


def estimate_bbb(logp: float, tpsa: float, mw: float, hbd: float) -> float:
    """Estimate Blood-Brain Barrier permeability."""
    # Clark's rule-based model
    score = 0.5 + (logp / 10) - (tpsa / 200) - (hbd / 10) - (mw / 2000)
    return max(0, min(1, score))


def estimate_ppb(logp: float, mw: float) -> float:
    """Estimate Plasma Protein Binding percentage."""
    ppb = 50 + (logp * 10) + (mw / 50)
    return max(10, min(99, ppb))


def estimate_vdss(logp: float, mw: float) -> float:
    """Estimate Volume of Distribution at steady state."""
    vdss = 0.5 + (logp * 0.3) - (mw / 1000)
    return max(0.1, min(20, vdss))


def estimate_cns(logp: float, tpsa: float, mw: float, hbd: float) -> float:
    """Estimate CNS penetration probability."""
    score = 0.6 + (logp / 15) - (tpsa / 150) - (mw / 1500) - (hbd / 15)
    return max(0, min(1, score))


def estimate_cyp_inhibition(mol, cyp_type: str) -> dict:
    """Estimate CYP450 inhibition probability."""
    # Simplified estimation
    mw = Descriptors.MolWt(mol)
    logp = Descriptors.MolLogP(mol)
    aromatic = Descriptors.NumAromaticRings(mol)

    base_prob = 0.3 + (aromatic * 0.1) + (logp / 20)
    prob = max(0, min(1, base_prob))

    return {
        "probability": prob,
        "classification": "Yes" if prob > 0.5 else "No"
    }


def estimate_cyp_substrate(mol, cyp_type: str) -> dict:
    """Estimate CYP450 substrate probability."""
    mw = Descriptors.MolWt(mol)
    logp = Descriptors.MolLogP(mol)

    prob = 0.4 + (mw / 2000) + (logp / 20)
    prob = max(0, min(1, prob))

    return {
        "probability": prob,
        "classification": "Yes" if prob > 0.5 else "No"
    }


def estimate_clearance(mw: float, logp: float) -> float:
    """Estimate total clearance."""
    cl = 10 + (logp * 2) - (mw / 100)
    return max(1, min(50, cl))


def estimate_half_life(mw: float, logp: float, ppb: float) -> float:
    """Estimate half-life in hours."""
    t_half = 2 + (ppb / 20) + (mw / 200) - (logp * 0.5)
    return max(0.5, min(48, t_half))


def estimate_herg(mw: float, logp: float, aromatic_rings: int) -> float:
    """Estimate hERG inhibition probability."""
    prob = 0.2 + (logp / 15) + (aromatic_rings / 10) + (mw / 2000)
    return max(0, min(1, prob))


def estimate_ames(mol) -> float:
    """Estimate AMES mutagenicity probability."""
    # Simplified estimation based on structural features
    aromatic = Descriptors.NumAromaticRings(mol)
    nitro = len(mol.GetSubstructMatches(Chem.MolFromSmarts('[N+](=O)[O-]'))) if RDKIT_AVAILABLE else 0

    prob = 0.2 + (aromatic / 15) + (nitro * 0.3)
    return max(0, min(1, prob))


def estimate_hepatotoxicity(mw: float, logp: float, tpsa: float) -> float:
    """Estimate hepatotoxicity probability."""
    prob = 0.25 + (logp / 20) + (mw / 2000) - (tpsa / 500)
    return max(0, min(1, prob))


def estimate_skin_sensitization(mol) -> float:
    """Estimate skin sensitization probability."""
    # Simplified estimation
    mw = Descriptors.MolWt(mol)
    logp = Descriptors.MolLogP(mol)

    prob = 0.2 + (logp / 20) - (mw / 2000)
    return max(0, min(1, prob))


def estimate_carcinogenicity(mol) -> float:
    """Estimate carcinogenicity probability."""
    aromatic = Descriptors.NumAromaticRings(mol)
    prob = 0.1 + (aromatic / 20)
    return max(0, min(1, prob))


def estimate_ld50(mw: float, logp: float) -> float:
    """Estimate LD50 value in mg/kg."""
    ld50 = 2000 - (logp * 200) - (mw * 0.5)
    return max(5, min(5000, ld50))


def get_ld50_class(ld50: float) -> str:
    """Get toxicity class based on LD50."""
    if ld50 <= 5:
        return "Class I - Fatal"
    elif ld50 <= 50:
        return "Class II - Fatal"
    elif ld50 <= 300:
        return "Class III - Toxic"
    elif ld50 <= 2000:
        return "Class IV - Harmful"
    elif ld50 <= 5000:
        return "Class V - May be harmful"
    else:
        return "Class VI - Non-toxic"
