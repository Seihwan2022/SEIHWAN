"""
ADMET Predictor Module
Predicts Absorption, Distribution, Metabolism, Excretion, and Toxicity properties
"""

from typing import Dict, Optional
from rdkit import Chem
from rdkit.Chem import Descriptors, Crippen, Lipinski, rdMolDescriptors
import numpy as np


class ADMETPredictor:
    """
    Predicts ADMET properties using rule-based and descriptor-based methods
    """

    def __init__(self):
        """Initialize ADMET predictor"""
        pass

    def predict_all(self, smiles: str) -> Dict[str, any]:
        """
        Predict all ADMET properties

        Args:
            smiles: SMILES string

        Returns:
            Dictionary containing all ADMET predictions
        """
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return {}

        results = {
            'absorption': self.predict_absorption(mol),
            'distribution': self.predict_distribution(mol),
            'metabolism': self.predict_metabolism(mol),
            'excretion': self.predict_excretion(mol),
            'toxicity': self.predict_toxicity(mol)
        }

        # Overall ADMET score (0-100)
        results['overall_score'] = self._calculate_overall_score(results)

        return results

    def predict_absorption(self, mol: Chem.Mol) -> Dict[str, any]:
        """
        Predict absorption properties

        Args:
            mol: RDKit molecule object

        Returns:
            Dictionary of absorption properties
        """
        # Calculate relevant descriptors
        mw = Descriptors.MolWt(mol)
        logp = Crippen.MolLogP(mol)
        tpsa = Descriptors.TPSA(mol)
        hbd = Descriptors.NumHDonors(mol)
        hba = Descriptors.NumHAcceptors(mol)

        # Lipinski's Rule of Five
        lipinski_violations = 0
        if mw > 500:
            lipinski_violations += 1
        if logp > 5:
            lipinski_violations += 1
        if hbd > 5:
            lipinski_violations += 1
        if hba > 10:
            lipinski_violations += 1

        # Oral bioavailability prediction
        # Rule of thumb: TPSA < 140, rotatable bonds < 10
        rotatable_bonds = Descriptors.NumRotatableBonds(mol)

        oral_bioavailability = "High"
        if lipinski_violations >= 2:
            oral_bioavailability = "Low"
        elif lipinski_violations == 1 or tpsa > 140 or rotatable_bonds > 10:
            oral_bioavailability = "Medium"

        # Caco-2 permeability prediction (simplified)
        # Based on TPSA and LogP
        caco2_score = 0
        if tpsa < 60 and -1 < logp < 3:
            caco2_score = 90
        elif tpsa < 90 and -2 < logp < 4:
            caco2_score = 70
        elif tpsa < 140 and -3 < logp < 5:
            caco2_score = 50
        else:
            caco2_score = 30

        # Human intestinal absorption (HIA)
        hia_score = 100 - (tpsa / 2)  # Simplified model
        hia_score = max(0, min(100, hia_score))

        return {
            'lipinski_violations': lipinski_violations,
            'oral_bioavailability': oral_bioavailability,
            'caco2_permeability': caco2_score,
            'human_intestinal_absorption': round(hia_score, 2),
            'tpsa': round(tpsa, 2),
            'logp': round(logp, 2)
        }

    def predict_distribution(self, mol: Chem.Mol) -> Dict[str, any]:
        """
        Predict distribution properties

        Args:
            mol: RDKit molecule object

        Returns:
            Dictionary of distribution properties
        """
        logp = Crippen.MolLogP(mol)
        mw = Descriptors.MolWt(mol)
        tpsa = Descriptors.TPSA(mol)

        # Blood-Brain Barrier (BBB) permeability
        # Rule of thumb: MW < 400-500, TPSA < 90, LogP 1-3
        bbb_permeable = False
        bbb_score = 50

        if mw < 450 and tpsa < 90 and 1 < logp < 3:
            bbb_permeable = True
            bbb_score = 85
        elif mw < 500 and tpsa < 120:
            bbb_score = 60

        # Volume of distribution (VDss) prediction - simplified
        # Based on lipophilicity
        if logp < 0:
            vdss = "Low (< 0.7 L/kg)"
        elif logp < 3:
            vdss = "Medium (0.7-2 L/kg)"
        else:
            vdss = "High (> 2 L/kg)"

        # Plasma protein binding (PPB) - simplified
        # High LogP typically means high PPB
        if logp > 3:
            ppb = "High (> 90%)"
        elif logp > 1:
            ppb = "Medium (50-90%)"
        else:
            ppb = "Low (< 50%)"

        # P-glycoprotein (P-gp) substrate prediction
        # Simplified: based on MW, TPSA, and presence of nitrogen
        num_n = sum(1 for atom in mol.GetAtoms() if atom.GetSymbol() == 'N')
        pgp_substrate = "Yes" if (mw > 400 and num_n > 2) else "No"

        return {
            'bbb_permeable': bbb_permeable,
            'bbb_score': round(bbb_score, 2),
            'volume_of_distribution': vdss,
            'plasma_protein_binding': ppb,
            'pgp_substrate': pgp_substrate
        }

    def predict_metabolism(self, mol: Chem.Mol) -> Dict[str, any]:
        """
        Predict metabolism properties

        Args:
            mol: RDKit molecule object

        Returns:
            Dictionary of metabolism properties
        """
        # CYP450 interaction prediction (simplified)
        # Based on structural features and properties

        logp = Crippen.MolLogP(mol)
        mw = Descriptors.MolWt(mol)

        # Common CYP450 substrates have certain characteristics
        cyp_substrate_score = 50

        # CYP3A4 (most important)
        if 1 < logp < 5 and 250 < mw < 600:
            cyp_substrate_score = 75

        # Check for aromatic rings (common in CYP substrates)
        aromatic_rings = Descriptors.NumAromaticRings(mol)
        if aromatic_rings >= 2:
            cyp_substrate_score += 10

        cyp_substrate_score = min(100, cyp_substrate_score)

        # Metabolic stability - simplified
        # More lipophilic compounds tend to be more metabolized
        if logp > 3:
            metabolic_stability = "Low"
        elif logp > 1:
            metabolic_stability = "Medium"
        else:
            metabolic_stability = "High"

        return {
            'cyp_substrate_score': round(cyp_substrate_score, 2),
            'metabolic_stability': metabolic_stability,
            'aromatic_rings': aromatic_rings
        }

    def predict_excretion(self, mol: Chem.Mol) -> Dict[str, any]:
        """
        Predict excretion properties

        Args:
            mol: RDKit molecule object

        Returns:
            Dictionary of excretion properties
        """
        logp = Crippen.MolLogP(mol)
        mw = Descriptors.MolWt(mol)
        tpsa = Descriptors.TPSA(mol)

        # Renal clearance prediction (simplified)
        # Lower MW and more polar compounds are cleared renally
        if mw < 300 and logp < 1 and tpsa > 75:
            renal_clearance = "High"
        elif mw < 500 and logp < 3:
            renal_clearance = "Medium"
        else:
            renal_clearance = "Low"

        # Half-life estimation (very simplified)
        # Based on metabolic stability and clearance
        if logp < 1:
            half_life = "Short (< 3 hours)"
        elif logp < 3:
            half_life = "Medium (3-8 hours)"
        else:
            half_life = "Long (> 8 hours)"

        return {
            'renal_clearance': renal_clearance,
            'predicted_half_life': half_life
        }

    def predict_toxicity(self, mol: Chem.Mol) -> Dict[str, any]:
        """
        Predict toxicity properties

        Args:
            mol: RDKit molecule object

        Returns:
            Dictionary of toxicity properties
        """
        # Check for toxic structural alerts (PAINS, etc.)
        toxic_alerts = []

        # Check for common toxic substructures
        toxic_smarts = {
            'nitro_aromatic': '[nR]N(=O)=O',
            'quinone': 'C1=CC(=O)C=CC1=O',
            'alkyl_halide': '[CX4][F,Cl,Br,I]',
            'epoxide': 'C1OC1',
            'aziridine': 'C1NC1',
            'aldehyde': '[CH]=O',
        }

        for name, smarts in toxic_smarts.items():
            pattern = Chem.MolFromSmarts(smarts)
            if pattern and mol.HasSubstructMatch(pattern):
                toxic_alerts.append(name)

        # AMES mutagenicity prediction (simplified)
        # Based on presence of aromatic amines, nitro groups, etc.
        ames_positive = len(toxic_alerts) > 0

        # hERG cardiotoxicity (simplified)
        # Compounds with high LogP and basic nitrogen are often hERG inhibitors
        logp = Crippen.MolLogP(mol)
        num_basic_n = sum(1 for atom in mol.GetAtoms()
                         if atom.GetSymbol() == 'N' and atom.GetTotalDegree() < 4)

        herg_risk = "Low"
        if logp > 3 and num_basic_n >= 1:
            herg_risk = "High"
        elif logp > 2 or num_basic_n >= 1:
            herg_risk = "Medium"

        # Hepatotoxicity (simplified)
        mw = Descriptors.MolWt(mol)
        hepatotoxicity_risk = "Low"
        if len(toxic_alerts) > 2 or mw > 600:
            hepatotoxicity_risk = "High"
        elif len(toxic_alerts) > 0 or mw > 500:
            hepatotoxicity_risk = "Medium"

        # Overall toxicity score (0-100, lower is better)
        toxicity_score = len(toxic_alerts) * 15
        if ames_positive:
            toxicity_score += 20
        if herg_risk == "High":
            toxicity_score += 20
        elif herg_risk == "Medium":
            toxicity_score += 10

        toxicity_score = min(100, toxicity_score)

        return {
            'toxic_alerts': toxic_alerts,
            'ames_mutagenicity': "Positive" if ames_positive else "Negative",
            'herg_cardiotoxicity_risk': herg_risk,
            'hepatotoxicity_risk': hepatotoxicity_risk,
            'toxicity_score': toxicity_score
        }

    def _calculate_overall_score(self, results: Dict) -> float:
        """
        Calculate overall ADMET score

        Args:
            results: Dictionary of ADMET predictions

        Returns:
            Overall score (0-100, higher is better)
        """
        score = 100

        # Penalize for Lipinski violations
        if 'absorption' in results:
            violations = results['absorption'].get('lipinski_violations', 0)
            score -= violations * 10

            # Reward good oral bioavailability
            bioavail = results['absorption'].get('oral_bioavailability', 'Low')
            if bioavail == 'High':
                score += 0
            elif bioavail == 'Medium':
                score -= 10
            else:
                score -= 20

        # Penalize for toxicity
        if 'toxicity' in results:
            toxicity_score = results['toxicity'].get('toxicity_score', 0)
            score -= toxicity_score * 0.5

        # Ensure score is in valid range
        score = max(0, min(100, score))

        return round(score, 2)

    def get_summary(self, smiles: str) -> str:
        """
        Get a human-readable summary of ADMET properties

        Args:
            smiles: SMILES string

        Returns:
            Summary string
        """
        results = self.predict_all(smiles)

        if not results:
            return "Invalid molecule"

        summary = f"ADMET Score: {results['overall_score']}/100\n\n"

        if 'absorption' in results:
            abs_data = results['absorption']
            summary += f"Absorption:\n"
            summary += f"  - Oral Bioavailability: {abs_data['oral_bioavailability']}\n"
            summary += f"  - Lipinski Violations: {abs_data['lipinski_violations']}\n\n"

        if 'distribution' in results:
            dist_data = results['distribution']
            summary += f"Distribution:\n"
            summary += f"  - BBB Permeable: {dist_data['bbb_permeable']}\n"
            summary += f"  - Plasma Protein Binding: {dist_data['plasma_protein_binding']}\n\n"

        if 'toxicity' in results:
            tox_data = results['toxicity']
            summary += f"Toxicity:\n"
            summary += f"  - Toxic Alerts: {len(tox_data['toxic_alerts'])}\n"
            summary += f"  - hERG Risk: {tox_data['herg_cardiotoxicity_risk']}\n"

        return summary
