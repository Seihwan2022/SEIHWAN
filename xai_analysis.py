"""
XAI (Explainable AI) Module for Protein-Ligand Binding Analysis

This module provides interpretable analysis of protein-ligand interactions
by calculating residue importance scores, feature contributions, and
generating human-readable explanations.
"""

import numpy as np
from Bio.PDB import PDBParser, Selection
from scipy.spatial.distance import cdist
from collections import defaultdict
import math


class ResidueFeatureExtractor:
    """Extract physicochemical features from amino acid residues"""

    # Physicochemical properties of amino acids
    HYDROPHOBICITY = {
        'ALA': 1.8, 'ARG': -4.5, 'ASN': -3.5, 'ASP': -3.5, 'CYS': 2.5,
        'GLN': -3.5, 'GLU': -3.5, 'GLY': -0.4, 'HIS': -3.2, 'ILE': 4.5,
        'LEU': 3.8, 'LYS': -3.9, 'MET': 1.9, 'PHE': 2.8, 'PRO': -1.6,
        'SER': -0.8, 'THR': -0.7, 'TRP': -0.9, 'TYR': -1.3, 'VAL': 4.2
    }

    CHARGE = {
        'ARG': 1, 'LYS': 1, 'HIS': 0.5, 'ASP': -1, 'GLU': -1
    }

    AROMATIC = {'PHE', 'TYR', 'TRP', 'HIS'}

    POLAR = {'SER', 'THR', 'ASN', 'GLN', 'TYR', 'CYS'}

    MOLECULAR_WEIGHT = {
        'ALA': 89.1, 'ARG': 174.2, 'ASN': 132.1, 'ASP': 133.1, 'CYS': 121.2,
        'GLN': 146.2, 'GLU': 147.1, 'GLY': 75.1, 'HIS': 155.2, 'ILE': 131.2,
        'LEU': 131.2, 'LYS': 146.2, 'MET': 149.2, 'PHE': 165.2, 'PRO': 115.1,
        'SER': 105.1, 'THR': 119.1, 'TRP': 204.2, 'TYR': 181.2, 'VAL': 117.1
    }

    # Hydrogen bond donor/acceptor capacity
    H_BOND_DONOR = {'ARG', 'ASN', 'GLN', 'HIS', 'LYS', 'SER', 'THR', 'TRP', 'TYR'}
    H_BOND_ACCEPTOR = {'ASN', 'ASP', 'GLN', 'GLU', 'HIS', 'SER', 'THR', 'TYR'}

    @classmethod
    def extract_features(cls, residue_name):
        """Extract feature vector for a residue"""
        features = {
            'hydrophobicity': cls.HYDROPHOBICITY.get(residue_name, 0),
            'charge': cls.CHARGE.get(residue_name, 0),
            'is_aromatic': 1 if residue_name in cls.AROMATIC else 0,
            'is_polar': 1 if residue_name in cls.POLAR else 0,
            'molecular_weight': cls.MOLECULAR_WEIGHT.get(residue_name, 0),
            'h_bond_donor': 1 if residue_name in cls.H_BOND_DONOR else 0,
            'h_bond_acceptor': 1 if residue_name in cls.H_BOND_ACCEPTOR else 0
        }
        return features


class XAIBindingAnalyzer:
    """
    Explainable AI analyzer for protein-ligand binding mechanisms

    Provides:
    - Residue importance scoring
    - Feature contribution analysis
    - Gradient-based saliency mapping
    - Human-readable explanations
    """

    def __init__(self, structure, ligand_residues):
        """
        Initialize analyzer

        Args:
            structure: Bio.PDB Structure object
            ligand_residues: List of ligand residue objects
        """
        self.structure = structure
        self.ligand_residues = ligand_residues
        self.feature_extractor = ResidueFeatureExtractor()

    def calculate_geometric_features(self, residue, ligand):
        """Calculate geometric features between residue and ligand"""
        # Get atoms
        residue_atoms = [atom for atom in residue.get_atoms() if atom.element != 'H']
        ligand_atoms = [atom for atom in ligand.get_atoms() if atom.element != 'H']

        if not residue_atoms or not ligand_atoms:
            return None

        # Calculate distances
        residue_coords = np.array([atom.coord for atom in residue_atoms])
        ligand_coords = np.array([atom.coord for atom in ligand_atoms])

        distances = cdist(residue_coords, ligand_coords)
        min_distance = np.min(distances)
        mean_distance = np.mean(distances)

        # Calculate contact surface area (simplified)
        contact_atoms = np.sum(distances < 4.5)

        return {
            'min_distance': min_distance,
            'mean_distance': mean_distance,
            'contact_atoms': contact_atoms,
            'inverse_distance': 1.0 / (min_distance + 0.1)  # Add small value to avoid division by zero
        }

    def calculate_interaction_energy(self, residue, ligand, interactions):
        """
        Calculate approximate interaction energy contribution

        This is a simplified energy calculation based on:
        - Electrostatic interactions (charge-charge)
        - Van der Waals forces (distance-dependent)
        - Hydrogen bonds
        - Hydrophobic effects
        """
        resname = residue.resname
        features = self.feature_extractor.extract_features(resname)
        geom = self.calculate_geometric_features(residue, ligand)

        if geom is None:
            return 0.0

        energy = 0.0

        # Distance-dependent Van der Waals contribution
        # E_vdw ∝ 1/r^6 (attractive) - 1/r^12 (repulsive)
        r = geom['min_distance']
        if r < 5.0:  # Only consider close contacts
            energy += -1.0 / (r ** 6) + 0.5 / (r ** 12)

        # Electrostatic contribution (simplified)
        charge = features['charge']
        if abs(charge) > 0:
            # Assume ligand has some charge distribution
            energy += -2.0 * abs(charge) / (r + 1.0)

        # Hydrogen bond contribution
        h_bonds = [i for i in interactions.get('hydrogen_bonds', [])
                   if i.get('protein_resnum') == residue.id[1]]
        energy += -3.0 * len(h_bonds)  # Each H-bond contributes favorably

        # Hydrophobic contribution
        hydrophobic = [i for i in interactions.get('hydrophobic', [])
                       if i.get('protein_resnum') == residue.id[1]]
        hydrophobic_energy = -0.5 * len(hydrophobic) * features['hydrophobicity']
        energy += hydrophobic_energy

        # Pi-stacking contribution
        pi_stack = [i for i in interactions.get('pi_stacking', [])
                    if i.get('protein_resnum') == residue.id[1]]
        energy += -4.0 * len(pi_stack)

        # Salt bridge contribution
        salt_bridges = [i for i in interactions.get('salt_bridges', [])
                        if i.get('protein_resnum') == residue.id[1]]
        energy += -5.0 * len(salt_bridges)

        return energy

    def calculate_residue_importance(self, binding_site_residues, interactions):
        """
        Calculate importance score for each residue in the binding site

        Importance is based on:
        1. Interaction strength (energy contribution)
        2. Number and type of interactions
        3. Geometric features (distance, contact area)
        4. Physicochemical complementarity

        Returns:
            Dictionary mapping residue ID to importance score and details
        """
        importance_scores = {}

        for residue in binding_site_residues:
            res_id = (residue.parent.id, residue.id[1], residue.resname)

            # Calculate features
            features = self.feature_extractor.extract_features(residue.resname)

            # Get geometric features (use first ligand for simplicity)
            geom = self.calculate_geometric_features(residue, self.ligand_residues[0])
            if geom is None:
                continue

            # Calculate interaction energy
            energy = self.calculate_interaction_energy(residue, self.ligand_residues[0], interactions)

            # Count interactions
            res_num = residue.id[1]
            n_hbonds = len([i for i in interactions.get('hydrogen_bonds', [])
                           if i.get('protein_resnum') == res_num])
            n_hydrophobic = len([i for i in interactions.get('hydrophobic', [])
                                if i.get('protein_resnum') == res_num])
            n_pi = len([i for i in interactions.get('pi_stacking', [])
                       if i.get('protein_resnum') == res_num])
            n_salt = len([i for i in interactions.get('salt_bridges', [])
                         if i.get('protein_resnum') == res_num])

            total_interactions = n_hbonds + n_hydrophobic + n_pi + n_salt

            # Calculate importance score (normalized 0-1)
            # Factors:
            # - Interaction energy (primary)
            # - Number of interactions
            # - Distance (closer = more important)
            # - Contact surface area

            importance = 0.0

            # Energy contribution (40%)
            energy_score = max(0, -energy / 10.0)  # Normalize negative energy
            importance += 0.4 * min(1.0, energy_score)

            # Interaction count (30%)
            interaction_score = min(1.0, total_interactions / 5.0)
            importance += 0.3 * interaction_score

            # Distance contribution (20%)
            distance_score = max(0, 1.0 - geom['min_distance'] / 5.0)
            importance += 0.2 * distance_score

            # Contact area (10%)
            contact_score = min(1.0, geom['contact_atoms'] / 20.0)
            importance += 0.1 * contact_score

            importance_scores[res_id] = {
                'importance': importance,
                'energy': energy,
                'n_interactions': total_interactions,
                'n_hbonds': n_hbonds,
                'n_hydrophobic': n_hydrophobic,
                'n_pi_stacking': n_pi,
                'n_salt_bridges': n_salt,
                'distance': geom['min_distance'],
                'contact_atoms': geom['contact_atoms'],
                'features': features,
                'chain': residue.parent.id,
                'resnum': residue.id[1],
                'resname': residue.resname
            }

        return importance_scores

    def calculate_feature_gradients(self, importance_scores):
        """
        Calculate feature importance using gradient-based saliency

        This simulates gradient-based explainability by calculating
        how much each feature contributes to the importance score
        """
        feature_gradients = defaultdict(lambda: defaultdict(float))

        for res_id, scores in importance_scores.items():
            features = scores['features']
            importance = scores['importance']

            # Calculate partial derivatives (sensitivity)
            # How much does each feature contribute to importance?

            # Hydrophobicity gradient
            if abs(features['hydrophobicity']) > 0.1:
                hydrophobic_contribution = scores['n_hydrophobic'] * abs(features['hydrophobicity'])
                feature_gradients[res_id]['hydrophobicity'] = hydrophobic_contribution / (importance + 0.01)

            # Charge gradient
            if abs(features['charge']) > 0:
                charge_contribution = (scores['n_hbonds'] + scores['n_salt_bridges']) * abs(features['charge'])
                feature_gradients[res_id]['charge'] = charge_contribution / (importance + 0.01)

            # Aromaticity gradient
            if features['is_aromatic']:
                aromatic_contribution = scores['n_pi_stacking'] * 2.0
                feature_gradients[res_id]['aromaticity'] = aromatic_contribution / (importance + 0.01)

            # H-bond capacity gradient
            if features['h_bond_donor'] or features['h_bond_acceptor']:
                hbond_contribution = scores['n_hbonds'] * 1.5
                feature_gradients[res_id]['h_bonding'] = hbond_contribution / (importance + 0.01)

            # Distance gradient (inverse relationship)
            distance_contribution = 1.0 / (scores['distance'] + 0.1)
            feature_gradients[res_id]['proximity'] = distance_contribution

        return feature_gradients

    def generate_explanation(self, res_id, importance_data, feature_gradients):
        """
        Generate human-readable explanation for why a residue is important

        Args:
            res_id: Residue identifier tuple
            importance_data: Importance score and details
            feature_gradients: Feature contribution gradients

        Returns:
            Dictionary with explanation text and key factors
        """
        resname = importance_data['resname']
        resnum = importance_data['resnum']
        chain = importance_data['chain']
        importance = importance_data['importance']

        explanation = {
            'residue': f"{resname}{resnum}:{chain}",
            'importance_score': round(importance, 3),
            'summary': '',
            'key_factors': [],
            'interactions_detail': [],
            'recommendation': ''
        }

        # Generate summary
        if importance > 0.7:
            explanation['summary'] = f"{resname}{resnum} is a **critical** residue for binding."
        elif importance > 0.4:
            explanation['summary'] = f"{resname}{resnum} is a **significant** contributor to binding."
        else:
            explanation['summary'] = f"{resname}{resnum} has a **moderate** role in binding."

        # Identify key factors
        factors = []

        # Check interaction types
        if importance_data['n_hbonds'] > 0:
            factors.append(f"Forms {importance_data['n_hbonds']} hydrogen bond(s)")
            explanation['interactions_detail'].append({
                'type': 'Hydrogen Bonding',
                'count': importance_data['n_hbonds'],
                'importance': 'High'
            })

        if importance_data['n_salt_bridges'] > 0:
            factors.append(f"Forms {importance_data['n_salt_bridges']} salt bridge(s)")
            explanation['interactions_detail'].append({
                'type': 'Salt Bridge',
                'count': importance_data['n_salt_bridges'],
                'importance': 'Very High'
            })

        if importance_data['n_pi_stacking'] > 0:
            factors.append(f"Participates in {importance_data['n_pi_stacking']} π-π stacking interaction(s)")
            explanation['interactions_detail'].append({
                'type': 'π-π Stacking',
                'count': importance_data['n_pi_stacking'],
                'importance': 'High'
            })

        if importance_data['n_hydrophobic'] > 0:
            factors.append(f"Contributes to {importance_data['n_hydrophobic']} hydrophobic contact(s)")
            explanation['interactions_detail'].append({
                'type': 'Hydrophobic',
                'count': importance_data['n_hydrophobic'],
                'importance': 'Moderate'
            })

        # Add distance information
        dist = importance_data['distance']
        if dist < 3.0:
            factors.append(f"Very close proximity ({dist:.2f} Å)")
        elif dist < 4.0:
            factors.append(f"Close proximity ({dist:.2f} Å)")

        # Add physicochemical properties
        features = importance_data['features']
        gradients = feature_gradients.get(res_id, {})

        if gradients.get('hydrophobicity', 0) > 0.5:
            factors.append("Strong hydrophobic character")

        if gradients.get('charge', 0) > 0.5:
            if features['charge'] > 0:
                factors.append("Positive charge enables electrostatic interactions")
            else:
                factors.append("Negative charge enables electrostatic interactions")

        if gradients.get('aromaticity', 0) > 0.5:
            factors.append("Aromatic ring enables π interactions")

        if gradients.get('h_bonding', 0) > 0.5:
            factors.append("Strong H-bonding capacity")

        explanation['key_factors'] = factors

        # Generate recommendation
        if importance > 0.7:
            explanation['recommendation'] = "This residue is essential for binding. Mutations here would likely abolish or severely reduce binding affinity."
        elif importance > 0.4:
            explanation['recommendation'] = "This residue significantly contributes to binding stability. Consider it a key target for structure-based drug design."
        else:
            explanation['recommendation'] = "This residue plays a supporting role in binding. May be a good target for selectivity tuning."

        return explanation

    def analyze_binding_mechanism(self, binding_site_residues, interactions):
        """
        Comprehensive XAI analysis of binding mechanism

        Returns:
            Dictionary containing:
            - importance_scores: Residue importance rankings
            - feature_gradients: Feature contribution analysis
            - explanations: Human-readable explanations
            - summary_statistics: Overall binding site statistics
        """
        # Calculate importance scores
        importance_scores = self.calculate_residue_importance(binding_site_residues, interactions)

        # Calculate feature gradients
        feature_gradients = self.calculate_feature_gradients(importance_scores)

        # Generate explanations
        explanations = {}
        for res_id, imp_data in importance_scores.items():
            explanations[res_id] = self.generate_explanation(res_id, imp_data, feature_gradients)

        # Calculate summary statistics
        importance_values = [data['importance'] for data in importance_scores.values()]

        summary = {
            'total_residues': len(binding_site_residues),
            'critical_residues': sum(1 for v in importance_values if v > 0.7),
            'significant_residues': sum(1 for v in importance_values if 0.4 < v <= 0.7),
            'moderate_residues': sum(1 for v in importance_values if v <= 0.4),
            'mean_importance': np.mean(importance_values) if importance_values else 0,
            'max_importance': max(importance_values) if importance_values else 0,
            'total_interactions': sum(data['n_interactions'] for data in importance_scores.values())
        }

        # Identify top residues
        sorted_residues = sorted(importance_scores.items(),
                                key=lambda x: x[1]['importance'],
                                reverse=True)

        top_5 = []
        for res_id, data in sorted_residues[:5]:
            top_5.append({
                'residue': f"{data['resname']}{data['resnum']}:{data['chain']}",
                'importance': round(data['importance'], 3),
                'energy': round(data['energy'], 2),
                'interactions': data['n_interactions']
            })

        summary['top_residues'] = top_5

        return {
            'importance_scores': importance_scores,
            'feature_gradients': dict(feature_gradients),
            'explanations': explanations,
            'summary': summary
        }
