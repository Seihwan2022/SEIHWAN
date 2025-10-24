"""
Molecular Descriptors Module

Calculates various molecular descriptors from SMILES strings using RDKit.
These descriptors are used for kinase selectivity prediction.
"""

import numpy as np
from rdkit import Chem
from rdkit.Chem import Descriptors, Lipinski, Crippen, MolSurf, rdMolDescriptors
from rdkit.Chem import AllChem
from rdkit.Chem import rdFingerprintGenerator


class MolecularDescriptors:
    """
    Calculate molecular descriptors for kinase selectivity prediction
    """

    def __init__(self):
        """Initialize descriptor calculator"""
        self.descriptor_names = None

    def calculate_basic_descriptors(self, mol):
        """
        Calculate basic physicochemical descriptors

        Args:
            mol: RDKit molecule object

        Returns:
            dict: Dictionary of descriptor values
        """
        if mol is None:
            return None

        descriptors = {
            # Basic properties
            'MolecularWeight': Descriptors.MolWt(mol),
            'LogP': Crippen.MolLogP(mol),
            'NumHDonors': Lipinski.NumHDonors(mol),
            'NumHAcceptors': Lipinski.NumHAcceptors(mol),
            'NumRotatableBonds': Lipinski.NumRotatableBonds(mol),
            'NumAromaticRings': Lipinski.NumAromaticRings(mol),
            'TPSA': MolSurf.TPSA(mol),

            # Atom counts
            'NumAtoms': mol.GetNumAtoms(),
            'NumHeavyAtoms': Lipinski.HeavyAtomCount(mol),
            'NumHeteroatoms': Lipinski.NumHeteroatoms(mol),
            'NumRings': Lipinski.RingCount(mol),
            'NumAromaticCarbocycles': Lipinski.NumAromaticCarbocycles(mol),
            'NumAromaticHeterocycles': Lipinski.NumAromaticHeterocycles(mol),
            'NumSaturatedRings': Lipinski.NumSaturatedRings(mol),

            # Charge and polar surface
            'FractionCSP3': Lipinski.FractionCSP3(mol),
            'NumAliphaticRings': Lipinski.NumAliphaticRings(mol),

            # Additional descriptors
            'MolMR': Crippen.MolMR(mol),  # Molar refractivity
        }

        return descriptors

    def calculate_advanced_descriptors(self, mol):
        """
        Calculate advanced molecular descriptors

        Args:
            mol: RDKit molecule object

        Returns:
            dict: Dictionary of advanced descriptor values
        """
        if mol is None:
            return None

        descriptors = {}

        # Electrotopological state indices
        try:
            descriptors['HallKierAlpha'] = Descriptors.HallKierAlpha(mol)
        except:
            descriptors['HallKierAlpha'] = 0.0

        # Kappa shape indices
        try:
            descriptors['Kappa1'] = Descriptors.Kappa1(mol)
            descriptors['Kappa2'] = Descriptors.Kappa2(mol)
            descriptors['Kappa3'] = Descriptors.Kappa3(mol)
        except:
            descriptors['Kappa1'] = 0.0
            descriptors['Kappa2'] = 0.0
            descriptors['Kappa3'] = 0.0

        # Labute ASA
        descriptors['LabuteASA'] = Descriptors.LabuteASA(mol)

        # PEOE VSA descriptors (partial charge related)
        peoe_descriptors = [
            'PEOE_VSA1', 'PEOE_VSA2', 'PEOE_VSA3', 'PEOE_VSA4',
            'PEOE_VSA5', 'PEOE_VSA6', 'PEOE_VSA7', 'PEOE_VSA8',
            'PEOE_VSA9', 'PEOE_VSA10', 'PEOE_VSA11', 'PEOE_VSA12',
            'PEOE_VSA13', 'PEOE_VSA14'
        ]

        for desc_name in peoe_descriptors:
            try:
                descriptors[desc_name] = getattr(Descriptors, desc_name)(mol)
            except:
                descriptors[desc_name] = 0.0

        # SMR VSA descriptors (MR related)
        smr_descriptors = [
            'SMR_VSA1', 'SMR_VSA2', 'SMR_VSA3', 'SMR_VSA4',
            'SMR_VSA5', 'SMR_VSA6', 'SMR_VSA7', 'SMR_VSA8',
            'SMR_VSA9', 'SMR_VSA10'
        ]

        for desc_name in smr_descriptors:
            try:
                descriptors[desc_name] = getattr(Descriptors, desc_name)(mol)
            except:
                descriptors[desc_name] = 0.0

        return descriptors

    def calculate_fingerprint_features(self, mol, radius=2, n_bits=2048):
        """
        Calculate Morgan fingerprint features

        Args:
            mol: RDKit molecule object
            radius: Radius for Morgan fingerprint
            n_bits: Number of bits in fingerprint

        Returns:
            np.array: Fingerprint bit vector
        """
        if mol is None:
            return None

        # Generate Morgan fingerprint
        fp_gen = rdFingerprintGenerator.GetMorganGenerator(radius=radius, fpSize=n_bits)
        fp = fp_gen.GetFingerprint(mol)

        # Convert to numpy array
        arr = np.zeros((1,), dtype=np.int8)
        AllChem.DataStructs.ConvertToNumpyArray(fp, arr)

        return arr

    def calculate_pharmacophore_features(self, mol):
        """
        Calculate pharmacophore-related features

        Args:
            mol: RDKit molecule object

        Returns:
            dict: Dictionary of pharmacophore features
        """
        if mol is None:
            return None

        features = {}

        # Count functional groups
        features['NumAcidicGroups'] = rdMolDescriptors.CalcNumLipinskiHBA(mol)
        features['NumBasicGroups'] = rdMolDescriptors.CalcNumLipinskiHBD(mol)

        # Aromatic features
        features['NumAromaticRings'] = rdMolDescriptors.CalcNumAromaticRings(mol)
        features['NumAromaticHeterocycles'] = rdMolDescriptors.CalcNumAromaticHeterocycles(mol)

        # Sp3 character
        features['FractionCSP3'] = rdMolDescriptors.CalcFractionCsp3(mol)

        # Ring information
        features['NumSpiroAtoms'] = rdMolDescriptors.CalcNumSpiroAtoms(mol)
        features['NumBridgeheadAtoms'] = rdMolDescriptors.CalcNumBridgeheadAtoms(mol)

        return features

    def smiles_to_descriptors(self, smiles, include_fingerprints=False):
        """
        Convert SMILES string to molecular descriptors

        Args:
            smiles (str): SMILES string
            include_fingerprints (bool): Include fingerprint features

        Returns:
            dict or None: Dictionary of all descriptors
        """
        # Parse SMILES
        mol = Chem.MolFromSmiles(smiles)

        if mol is None:
            print(f"Warning: Could not parse SMILES: {smiles}")
            return None

        # Calculate all descriptors
        all_descriptors = {}

        # Basic descriptors
        basic = self.calculate_basic_descriptors(mol)
        if basic:
            all_descriptors.update(basic)

        # Advanced descriptors
        advanced = self.calculate_advanced_descriptors(mol)
        if advanced:
            all_descriptors.update(advanced)

        # Pharmacophore features
        pharmacophore = self.calculate_pharmacophore_features(mol)
        if pharmacophore:
            all_descriptors.update(pharmacophore)

        # Fingerprints (optional, can be large)
        if include_fingerprints:
            fp = self.calculate_fingerprint_features(mol)
            if fp is not None:
                for i, bit in enumerate(fp):
                    all_descriptors[f'FP_{i}'] = int(bit)

        return all_descriptors

    def batch_smiles_to_descriptors(self, smiles_list, include_fingerprints=False):
        """
        Convert multiple SMILES to descriptors

        Args:
            smiles_list (list): List of SMILES strings
            include_fingerprints (bool): Include fingerprint features

        Returns:
            list: List of descriptor dictionaries
        """
        results = []
        for smiles in smiles_list:
            descriptors = self.smiles_to_descriptors(smiles, include_fingerprints)
            results.append(descriptors)

        return results

    def get_descriptor_vector(self, smiles, descriptor_names=None):
        """
        Get descriptor values as a numpy array

        Args:
            smiles (str): SMILES string
            descriptor_names (list): Specific descriptors to extract

        Returns:
            np.array: Descriptor vector
        """
        descriptors = self.smiles_to_descriptors(smiles, include_fingerprints=False)

        if descriptors is None:
            return None

        if descriptor_names is None:
            # Use all descriptors
            descriptor_names = sorted(descriptors.keys())
            self.descriptor_names = descriptor_names

        # Extract values in specified order
        values = [descriptors.get(name, 0.0) for name in descriptor_names]

        return np.array(values, dtype=np.float32)

    def validate_molecule(self, smiles):
        """
        Validate if SMILES represents a drug-like molecule

        Args:
            smiles (str): SMILES string

        Returns:
            dict: Validation results with Lipinski and other rules
        """
        mol = Chem.MolFromSmiles(smiles)

        if mol is None:
            return {
                'valid': False,
                'reason': 'Invalid SMILES string'
            }

        # Lipinski's Rule of Five
        mw = Descriptors.MolWt(mol)
        logp = Crippen.MolLogP(mol)
        hbd = Lipinski.NumHDonors(mol)
        hba = Lipinski.NumHAcceptors(mol)

        lipinski_violations = 0
        if mw > 500:
            lipinski_violations += 1
        if logp > 5:
            lipinski_violations += 1
        if hbd > 5:
            lipinski_violations += 1
        if hba > 10:
            lipinski_violations += 1

        # Additional filters
        rotatable_bonds = Lipinski.NumRotatableBonds(mol)
        tpsa = MolSurf.TPSA(mol)

        result = {
            'valid': lipinski_violations <= 1,  # Allow 1 violation
            'lipinski_violations': lipinski_violations,
            'properties': {
                'MolecularWeight': mw,
                'LogP': logp,
                'HBD': hbd,
                'HBA': hba,
                'RotatableBonds': rotatable_bonds,
                'TPSA': tpsa
            },
            'warnings': []
        }

        # Add warnings
        if lipinski_violations > 1:
            result['warnings'].append(f'Lipinski violations: {lipinski_violations}')
        if rotatable_bonds > 10:
            result['warnings'].append('High rotatable bonds (>10)')
        if tpsa > 140:
            result['warnings'].append('High TPSA (>140)')
        if mw < 150:
            result['warnings'].append('Low molecular weight (<150)')

        return result


# Convenience function
def calculate_descriptors(smiles):
    """
    Quick function to calculate descriptors from SMILES

    Args:
        smiles (str): SMILES string

    Returns:
        dict: Dictionary of molecular descriptors
    """
    calc = MolecularDescriptors()
    return calc.smiles_to_descriptors(smiles)
