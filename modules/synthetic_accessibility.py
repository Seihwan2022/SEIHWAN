"""
Synthetic Accessibility Scorer Module
Evaluates how easy it is to synthesize a given molecule
"""

from typing import Dict, Optional
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors
import math


class SyntheticAccessibilityScorer:
    """
    Calculates synthetic accessibility score for molecules
    Based on the SA Score algorithm by Ertl and Schuffenhauer
    """

    def __init__(self):
        """Initialize synthetic accessibility scorer"""
        self._initialize_complexity_scores()

    def _initialize_complexity_scores(self):
        """Initialize fragment complexity scores"""
        # These would typically be loaded from a database
        # For now, we use simple heuristics
        pass

    def calculate_sa_score(self, smiles: str) -> float:
        """
        Calculate synthetic accessibility score

        Args:
            smiles: SMILES string

        Returns:
            SA score (1-10, where 1 is easy to synthesize and 10 is hard)
        """
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return 10.0  # Invalid molecule is not synthesizable

        try:
            # Calculate various complexity measures
            complexity_score = self._calculate_complexity(mol)
            ring_complexity = self._calculate_ring_complexity(mol)
            stereo_complexity = self._calculate_stereo_complexity(mol)

            # Combine scores
            sa_score = (complexity_score * 0.6 +
                       ring_complexity * 0.3 +
                       stereo_complexity * 0.1)

            # Normalize to 1-10 scale
            sa_score = max(1.0, min(10.0, sa_score))

            return round(sa_score, 2)

        except Exception as e:
            return 10.0

    def _calculate_complexity(self, mol: Chem.Mol) -> float:
        """
        Calculate molecular complexity

        Args:
            mol: RDKit molecule object

        Returns:
            Complexity score (1-10)
        """
        # Calculate various descriptors
        num_atoms = mol.GetNumAtoms()
        num_heavy_atoms = mol.GetNumHeavyAtoms()
        num_rings = Descriptors.RingCount(mol)
        num_heteroatoms = rdMolDescriptors.CalcNumHeteroatoms(mol)
        num_rotatable_bonds = Descriptors.NumRotatableBonds(mol)
        num_aromatic_rings = Descriptors.NumAromaticRings(mol)

        # Calculate complexity score
        complexity = 1.0

        # Size penalty
        if num_heavy_atoms > 40:
            complexity += 2.0
        elif num_heavy_atoms > 30:
            complexity += 1.0
        elif num_heavy_atoms < 5:
            complexity += 1.0

        # Ring penalty
        if num_rings > 4:
            complexity += 2.0
        elif num_rings > 2:
            complexity += 1.0

        # Heteroatom bonus (they make synthesis easier typically)
        if num_heteroatoms > 8:
            complexity += 1.0
        elif num_heteroatoms < 2:
            complexity += 0.5

        # Rotatable bonds (moderate flexibility is good)
        if num_rotatable_bonds > 10:
            complexity += 1.5
        elif num_rotatable_bonds > 6:
            complexity += 0.5

        return min(10.0, complexity)

    def _calculate_ring_complexity(self, mol: Chem.Mol) -> float:
        """
        Calculate ring system complexity

        Args:
            mol: RDKit molecule object

        Returns:
            Ring complexity score (1-10)
        """
        ring_info = mol.GetRingInfo()
        num_rings = ring_info.NumRings()

        if num_rings == 0:
            return 1.0

        complexity = 1.0

        # Get ring sizes
        ring_sizes = [len(ring) for ring in ring_info.AtomRings()]

        # Penalize unusual ring sizes
        for size in ring_sizes:
            if size == 3:  # 3-membered rings are hard to make
                complexity += 2.0
            elif size == 4:  # 4-membered rings are challenging
                complexity += 1.5
            elif size > 7:  # Large rings are difficult
                complexity += 1.0 + (size - 7) * 0.5

        # Penalize fused ring systems
        if num_rings > 3:
            complexity += (num_rings - 3) * 0.5

        # Penalize bridged ring systems (simplified check)
        if self._has_bridged_rings(mol):
            complexity += 2.0

        return min(10.0, complexity)

    def _calculate_stereo_complexity(self, mol: Chem.Mol) -> float:
        """
        Calculate stereochemical complexity

        Args:
            mol: RDKit molecule object

        Returns:
            Stereo complexity score (1-10)
        """
        # Count chiral centers
        chiral_centers = Chem.FindMolChiralCenters(mol, includeUnassigned=True)
        num_chiral = len(chiral_centers)

        if num_chiral == 0:
            return 1.0

        # More chiral centers = more difficult synthesis
        complexity = 1.0 + (num_chiral * 0.8)

        # Check for double bond stereochemistry
        for bond in mol.GetBonds():
            if bond.GetBondType() == Chem.BondType.DOUBLE:
                if bond.GetStereo() != Chem.BondStereo.STEREONONE:
                    complexity += 0.5

        return min(10.0, complexity)

    def _has_bridged_rings(self, mol: Chem.Mol) -> bool:
        """
        Check if molecule has bridged ring systems

        Args:
            mol: RDKit molecule object

        Returns:
            True if bridged rings are present
        """
        ring_info = mol.GetRingInfo()

        # A simplified check: if an atom is in more than 2 rings, it's likely bridged
        for atom in mol.GetAtoms():
            if ring_info.NumAtomRings(atom.GetIdx()) > 2:
                return True

        return False

    def calculate_retrosynthetic_score(self, smiles: str) -> Dict[str, any]:
        """
        Calculate retrosynthetic accessibility score and provide details

        Args:
            smiles: SMILES string

        Returns:
            Dictionary with retrosynthetic analysis
        """
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return {
                'score': 10.0,
                'feasibility': 'Impossible',
                'details': 'Invalid molecule'
            }

        sa_score = self.calculate_sa_score(smiles)

        # Categorize feasibility
        if sa_score <= 3:
            feasibility = "Easy"
            description = "Can be synthesized with standard reactions"
        elif sa_score <= 5:
            feasibility = "Moderate"
            description = "Requires some synthetic expertise"
        elif sa_score <= 7:
            feasibility = "Challenging"
            description = "Requires advanced synthetic techniques"
        else:
            feasibility = "Difficult"
            description = "Very challenging or not feasible with current methods"

        # Identify challenging features
        challenging_features = self._identify_challenging_features(mol)

        return {
            'sa_score': sa_score,
            'feasibility': feasibility,
            'description': description,
            'challenging_features': challenging_features,
            'estimated_steps': self._estimate_synthesis_steps(mol),
            'recommended_strategy': self._recommend_strategy(mol, sa_score)
        }

    def _identify_challenging_features(self, mol: Chem.Mol) -> list:
        """
        Identify structural features that make synthesis challenging

        Args:
            mol: RDKit molecule object

        Returns:
            List of challenging features
        """
        features = []

        # Check for chiral centers
        chiral_centers = Chem.FindMolChiralCenters(mol, includeUnassigned=True)
        if len(chiral_centers) > 3:
            features.append(f"Multiple chiral centers ({len(chiral_centers)})")

        # Check for small rings
        ring_info = mol.GetRingInfo()
        for ring in ring_info.AtomRings():
            if len(ring) == 3:
                features.append("Three-membered ring (strained)")
            elif len(ring) == 4:
                features.append("Four-membered ring (strained)")
            elif len(ring) > 7:
                features.append(f"Large ring ({len(ring)}-membered)")

        # Check for bridged systems
        if self._has_bridged_rings(mol):
            features.append("Bridged ring system")

        # Check for quaternary carbons
        quaternary_carbons = sum(1 for atom in mol.GetAtoms()
                                if atom.GetSymbol() == 'C' and atom.GetDegree() == 4
                                and sum(1 for bond in atom.GetBonds()
                                       if bond.GetBondType() == Chem.BondType.SINGLE) == 4)
        if quaternary_carbons > 2:
            features.append(f"Multiple quaternary carbons ({quaternary_carbons})")

        # Check for complex functional groups
        functional_groups = self._detect_complex_functional_groups(mol)
        features.extend(functional_groups)

        return features

    def _detect_complex_functional_groups(self, mol: Chem.Mol) -> list:
        """
        Detect complex functional groups

        Args:
            mol: RDKit molecule object

        Returns:
            List of complex functional groups
        """
        complex_groups = []

        # Define SMARTS for complex groups
        patterns = {
            'Epoxide': 'C1OC1',
            'Aziridine': 'C1NC1',
            'Oxetane': 'C1COC1',
            'Beta-lactam': 'C1NC(=O)C1',
            'Spirocycle': '[C@@]12[C@H]1[C@H]2',  # Simplified
        }

        for name, smarts in patterns.items():
            pattern = Chem.MolFromSmarts(smarts)
            if pattern and mol.HasSubstructMatch(pattern):
                complex_groups.append(name)

        return complex_groups

    def _estimate_synthesis_steps(self, mol: Chem.Mol) -> int:
        """
        Estimate number of synthesis steps required

        Args:
            mol: RDKit molecule object

        Returns:
            Estimated number of steps
        """
        # Very simplified estimation
        num_heavy_atoms = mol.GetNumHeavyAtoms()
        num_rings = Descriptors.RingCount(mol)
        chiral_centers = len(Chem.FindMolChiralCenters(mol, includeUnassigned=True))

        # Base estimate on complexity
        steps = 2  # Minimum steps

        # Add steps for size
        steps += num_heavy_atoms // 10

        # Add steps for rings
        steps += num_rings

        # Add steps for stereochemistry
        steps += chiral_centers // 2

        return min(steps, 20)  # Cap at 20 steps

    def _recommend_strategy(self, mol: Chem.Mol, sa_score: float) -> str:
        """
        Recommend synthetic strategy

        Args:
            mol: RDKit molecule object
            sa_score: Synthetic accessibility score

        Returns:
            Recommended strategy
        """
        if sa_score <= 3:
            return "Linear synthesis from commercial building blocks"
        elif sa_score <= 5:
            return "Convergent synthesis with 2-3 fragments"
        elif sa_score <= 7:
            return "Multi-step synthesis with protecting group strategy"
        else:
            return "Complex total synthesis or consider analog design"

    def get_summary(self, smiles: str) -> str:
        """
        Get human-readable summary

        Args:
            smiles: SMILES string

        Returns:
            Summary string
        """
        result = self.calculate_retrosynthetic_score(smiles)

        summary = f"Synthetic Accessibility Analysis\n"
        summary += f"================================\n\n"
        summary += f"SA Score: {result['sa_score']}/10\n"
        summary += f"Feasibility: {result['feasibility']}\n"
        summary += f"Description: {result['description']}\n"
        summary += f"Estimated Steps: {result['estimated_steps']}\n\n"

        if result['challenging_features']:
            summary += f"Challenging Features:\n"
            for feature in result['challenging_features']:
                summary += f"  - {feature}\n"
            summary += f"\n"

        summary += f"Recommended Strategy:\n  {result['recommended_strategy']}\n"

        return summary
