"""
Molecular Feature Extraction Module

Extracts features from protein-ligand complexes for ML predictions.
Includes physicochemical properties, interaction features, and structural descriptors.
"""

import numpy as np
from typing import Dict, List, Tuple
from collections import Counter


class MolecularFeatureExtractor:
    """
    Extract molecular and interaction features for machine learning

    Features include:
    - Interaction counts and types
    - Binding site properties
    - Ligand properties (estimated from atom composition)
    - Geometric features
    """

    # Atomic properties for feature calculation
    ATOM_MASSES = {
        'H': 1.008, 'C': 12.01, 'N': 14.01, 'O': 16.00,
        'S': 32.07, 'P': 30.97, 'F': 19.00, 'Cl': 35.45,
        'Br': 79.90, 'I': 126.90
    }

    ELECTRONEGATIVITY = {
        'H': 2.20, 'C': 2.55, 'N': 3.04, 'O': 3.44,
        'S': 2.58, 'P': 2.19, 'F': 3.98, 'Cl': 3.16,
        'Br': 2.96, 'I': 2.66
    }

    # Residue hydrophobicity (Kyte-Doolittle scale)
    HYDROPHOBICITY = {
        'ALA': 1.8, 'ARG': -4.5, 'ASN': -3.5, 'ASP': -3.5,
        'CYS': 2.5, 'GLN': -3.5, 'GLU': -3.5, 'GLY': -0.4,
        'HIS': -3.2, 'ILE': 4.5, 'LEU': 3.8, 'LYS': -3.9,
        'MET': 1.9, 'PHE': 2.8, 'PRO': -1.6, 'SER': -0.8,
        'THR': -0.7, 'TRP': -0.9, 'TYR': -1.3, 'VAL': 4.2
    }

    # Residue volume (Å³)
    RESIDUE_VOLUME = {
        'ALA': 88.6, 'ARG': 173.4, 'ASN': 114.1, 'ASP': 111.1,
        'CYS': 108.5, 'GLN': 143.8, 'GLU': 138.4, 'GLY': 60.1,
        'HIS': 153.2, 'ILE': 166.7, 'LEU': 166.7, 'LYS': 168.6,
        'MET': 162.9, 'PHE': 189.9, 'PRO': 112.7, 'SER': 89.0,
        'THR': 116.1, 'TRP': 227.8, 'TYR': 193.6, 'VAL': 140.0
    }

    def __init__(self):
        """Initialize feature extractor"""
        self.features = {}

    def extract_features(
        self,
        interactions: Dict[str, List],
        binding_site: List[Dict],
        ligand_residue,
        structure
    ) -> np.ndarray:
        """
        Extract comprehensive feature vector

        Args:
            interactions: Dictionary of protein-ligand interactions
            binding_site: List of binding site residues
            ligand_residue: BioPython residue object for ligand
            structure: BioPython structure object

        Returns:
            Feature vector as numpy array
        """
        features = []

        # 1. Interaction features (12 features)
        interaction_feats = self._extract_interaction_features(interactions)
        features.extend(interaction_feats)

        # 2. Binding site features (15 features)
        binding_site_feats = self._extract_binding_site_features(binding_site)
        features.extend(binding_site_feats)

        # 3. Ligand property features (10 features)
        ligand_feats = self._extract_ligand_features(ligand_residue)
        features.extend(ligand_feats)

        # 4. Geometric features (8 features)
        geometric_feats = self._extract_geometric_features(
            ligand_residue,
            binding_site
        )
        features.extend(geometric_feats)

        # 5. Interaction energy features (6 features)
        energy_feats = self._extract_energy_features(interactions)
        features.extend(energy_feats)

        # Total: 51 features
        return np.array(features)

    def _extract_interaction_features(self, interactions: Dict[str, List]) -> List[float]:
        """
        Extract interaction count and quality features

        Returns 12 features
        """
        features = []

        # Interaction counts
        n_hbonds = len(interactions.get('hydrogen_bonds', []))
        n_hydrophobic = len(interactions.get('hydrophobic', []))
        n_pi_stacking = len(interactions.get('pi_stacking', []))
        n_salt_bridges = len(interactions.get('salt_bridges', []))

        features.extend([n_hbonds, n_hydrophobic, n_pi_stacking, n_salt_bridges])

        # Total interaction count
        total_interactions = n_hbonds + n_hydrophobic + n_pi_stacking + n_salt_bridges
        features.append(total_interactions)

        # Interaction ratios
        if total_interactions > 0:
            features.extend([
                n_hbonds / total_interactions,
                n_hydrophobic / total_interactions,
                n_pi_stacking / total_interactions
            ])
        else:
            features.extend([0.0, 0.0, 0.0])

        # Average interaction distances
        hbond_distances = [h['distance'] for h in interactions.get('hydrogen_bonds', [])]
        hydrophobic_distances = [h['distance'] for h in interactions.get('hydrophobic', [])]

        avg_hbond_dist = np.mean(hbond_distances) if hbond_distances else 0.0
        avg_hydrophobic_dist = np.mean(hydrophobic_distances) if hydrophobic_distances else 0.0

        features.extend([avg_hbond_dist, avg_hydrophobic_dist])

        # Interaction quality score
        # Strong H-bonds (< 3.0 Å) get higher weight
        strong_hbonds = sum(1 for h in interactions.get('hydrogen_bonds', [])
                           if h['distance'] < 3.0)
        quality_score = strong_hbonds * 2 + n_salt_bridges * 1.5 + n_pi_stacking

        features.append(quality_score)

        return features

    def _extract_binding_site_features(self, binding_site: List[Dict]) -> List[float]:
        """
        Extract binding site properties

        Returns 15 features
        """
        features = []

        if not binding_site:
            return [0.0] * 15

        # Number of binding site residues
        n_residues = len(binding_site)
        features.append(n_residues)

        # Residue composition
        residue_names = [res['resname'] for res in binding_site]
        residue_counts = Counter(residue_names)

        # Count by residue type
        n_polar = sum(residue_counts.get(res, 0)
                     for res in ['SER', 'THR', 'ASN', 'GLN', 'TYR'])
        n_charged = sum(residue_counts.get(res, 0)
                       for res in ['ARG', 'LYS', 'HIS', 'ASP', 'GLU'])
        n_hydrophobic = sum(residue_counts.get(res, 0)
                           for res in ['ALA', 'VAL', 'LEU', 'ILE', 'MET', 'PHE', 'TRP', 'PRO'])
        n_aromatic = sum(residue_counts.get(res, 0)
                        for res in ['PHE', 'TYR', 'TRP', 'HIS'])

        features.extend([n_polar, n_charged, n_hydrophobic, n_aromatic])

        # Residue type fractions
        if n_residues > 0:
            features.extend([
                n_polar / n_residues,
                n_charged / n_residues,
                n_hydrophobic / n_residues,
                n_aromatic / n_residues
            ])
        else:
            features.extend([0.0, 0.0, 0.0, 0.0])

        # Average hydrophobicity of binding site
        hydrophobicity_values = [
            self.HYDROPHOBICITY.get(res['resname'], 0.0)
            for res in binding_site
        ]
        avg_hydrophobicity = np.mean(hydrophobicity_values) if hydrophobicity_values else 0.0
        features.append(avg_hydrophobicity)

        # Average residue volume
        volume_values = [
            self.RESIDUE_VOLUME.get(res['resname'], 0.0)
            for res in binding_site
        ]
        avg_volume = np.mean(volume_values) if volume_values else 0.0
        features.append(avg_volume)

        # Binding site polarity score
        polarity_score = (n_polar + n_charged) / n_residues if n_residues > 0 else 0.0
        features.append(polarity_score)

        # Binding site diversity (number of unique residue types)
        diversity = len(set(residue_names)) / n_residues if n_residues > 0 else 0.0
        features.append(diversity)

        # Charge balance (positive - negative)
        n_positive = sum(residue_counts.get(res, 0) for res in ['ARG', 'LYS', 'HIS'])
        n_negative = sum(residue_counts.get(res, 0) for res in ['ASP', 'GLU'])
        charge_balance = (n_positive - n_negative) / n_residues if n_residues > 0 else 0.0
        features.append(charge_balance)

        return features

    def _extract_ligand_features(self, ligand_residue) -> List[float]:
        """
        Extract ligand molecular properties

        Returns 10 features (estimated from atom composition)
        """
        features = []

        # Get all atoms
        atoms = list(ligand_residue.get_atoms())

        if not atoms:
            return [0.0] * 10

        # Number of atoms
        n_atoms = len(atoms)
        features.append(n_atoms)

        # Atom type composition
        elements = [atom.element for atom in atoms]
        element_counts = Counter(elements)

        n_carbon = element_counts.get('C', 0)
        n_nitrogen = element_counts.get('N', 0)
        n_oxygen = element_counts.get('O', 0)
        n_sulfur = element_counts.get('S', 0)
        n_halogen = sum(element_counts.get(el, 0) for el in ['F', 'Cl', 'Br', 'I'])

        features.extend([n_carbon, n_nitrogen, n_oxygen, n_sulfur, n_halogen])

        # Molecular weight (estimated)
        molecular_weight = sum(
            self.ATOM_MASSES.get(atom.element, 0.0)
            for atom in atoms
        )
        features.append(molecular_weight)

        # Heavy atom count
        n_heavy_atoms = sum(1 for atom in atoms if atom.element != 'H')
        features.append(n_heavy_atoms)

        # Heteroatom ratio
        n_heteroatoms = n_nitrogen + n_oxygen + n_sulfur
        heteroatom_ratio = n_heteroatoms / n_atoms if n_atoms > 0 else 0.0
        features.append(heteroatom_ratio)

        # Average electronegativity
        electronegativities = [
            self.ELECTRONEGATIVITY.get(atom.element, 0.0)
            for atom in atoms
        ]
        avg_electronegativity = np.mean(electronegativities) if electronegativities else 0.0
        features.append(avg_electronegativity)

        return features

    def _extract_geometric_features(
        self,
        ligand_residue,
        binding_site: List[Dict]
    ) -> List[float]:
        """
        Extract geometric and spatial features

        Returns 8 features
        """
        features = []

        ligand_atoms = list(ligand_residue.get_atoms())

        if not ligand_atoms:
            return [0.0] * 8

        # Ligand center of mass
        ligand_coords = np.array([atom.coord for atom in ligand_atoms])
        ligand_center = np.mean(ligand_coords, axis=0)

        # Ligand size (radius of gyration)
        distances_from_center = np.linalg.norm(ligand_coords - ligand_center, axis=1)
        radius_gyration = np.sqrt(np.mean(distances_from_center ** 2))
        features.append(radius_gyration)

        # Ligand span (max dimension)
        max_span = np.max(distances_from_center) * 2
        features.append(max_span)

        # Ligand shape (anisotropy)
        # Calculate principal moments
        centered_coords = ligand_coords - ligand_center
        inertia_tensor = np.dot(centered_coords.T, centered_coords)
        eigenvalues = np.linalg.eigvalsh(inertia_tensor)
        eigenvalues = np.sort(eigenvalues)[::-1]

        if eigenvalues[0] > 0:
            anisotropy = 1 - (eigenvalues[2] / eigenvalues[0])
        else:
            anisotropy = 0.0
        features.append(anisotropy)

        # Binding site center
        if binding_site:
            binding_site_atoms = []
            for res_info in binding_site:
                residue = res_info['residue']
                binding_site_atoms.extend(list(residue.get_atoms()))

            if binding_site_atoms:
                binding_site_coords = np.array([atom.coord for atom in binding_site_atoms])
                binding_site_center = np.mean(binding_site_coords, axis=0)

                # Distance from ligand to binding site center
                distance_to_center = np.linalg.norm(ligand_center - binding_site_center)
                features.append(distance_to_center)

                # Binding site volume (approximate)
                binding_site_distances = np.linalg.norm(
                    binding_site_coords - binding_site_center,
                    axis=1
                )
                binding_site_radius = np.max(binding_site_distances)
                binding_site_volume = (4/3) * np.pi * (binding_site_radius ** 3)
                features.append(binding_site_volume)

                # Ligand burial (fraction inside binding site)
                n_buried = sum(1 for coord in ligand_coords
                              if np.linalg.norm(coord - binding_site_center) < binding_site_radius)
                burial_fraction = n_buried / len(ligand_atoms) if len(ligand_atoms) > 0 else 0.0
                features.append(burial_fraction)

                # Contact surface area (approximate)
                contact_area = 4 * np.pi * (binding_site_radius ** 2) * burial_fraction
                features.append(contact_area)

                # Packing density
                ligand_volume = (4/3) * np.pi * (radius_gyration ** 3)
                packing_density = ligand_volume / binding_site_volume if binding_site_volume > 0 else 0.0
                features.append(packing_density)
            else:
                features.extend([0.0] * 5)
        else:
            features.extend([0.0] * 5)

        return features

    def _extract_energy_features(self, interactions: Dict[str, List]) -> List[float]:
        """
        Extract interaction energy-based features

        Returns 6 features
        """
        features = []

        # H-bond energy estimate
        hbonds = interactions.get('hydrogen_bonds', [])
        hbond_energy = 0.0
        for hb in hbonds:
            dist = hb['distance']
            # Optimal distance is 2.8 Å
            energy = -3.0 * np.exp(-2.0 * (dist - 2.8) ** 2)
            hbond_energy += energy

        features.append(hbond_energy)

        # Hydrophobic energy estimate
        hydrophobic = interactions.get('hydrophobic', [])
        hydrophobic_energy = len(hydrophobic) * -0.6
        features.append(hydrophobic_energy)

        # Pi-stacking energy estimate
        pi_stacking = interactions.get('pi_stacking', [])
        pi_energy = len(pi_stacking) * -1.0
        features.append(pi_energy)

        # Salt bridge energy estimate
        salt_bridges = interactions.get('salt_bridges', [])
        salt_energy = 0.0
        for sb in salt_bridges:
            dist = sb.get('distance', 4.0)
            energy = -332.0 / (4.0 * dist)  # Coulomb
            salt_energy += energy

        features.append(salt_energy)

        # Total interaction energy
        total_energy = hbond_energy + hydrophobic_energy + pi_energy + salt_energy
        features.append(total_energy)

        # Energy per interaction
        total_interactions = len(hbonds) + len(hydrophobic) + len(pi_stacking) + len(salt_bridges)
        avg_energy = total_energy / total_interactions if total_interactions > 0 else 0.0
        features.append(avg_energy)

        return features

    def get_feature_names(self) -> List[str]:
        """
        Get names of all features

        Returns:
            List of feature names
        """
        names = []

        # Interaction features (12)
        names.extend([
            'n_hbonds', 'n_hydrophobic', 'n_pi_stacking', 'n_salt_bridges',
            'total_interactions', 'hbond_ratio', 'hydrophobic_ratio', 'pi_ratio',
            'avg_hbond_dist', 'avg_hydrophobic_dist', 'interaction_quality'
        ])

        # Binding site features (15)
        names.extend([
            'n_binding_residues', 'n_polar', 'n_charged', 'n_hydrophobic_res', 'n_aromatic',
            'polar_fraction', 'charged_fraction', 'hydrophobic_fraction', 'aromatic_fraction',
            'avg_hydrophobicity', 'avg_volume', 'polarity_score', 'diversity', 'charge_balance'
        ])

        # Ligand features (10)
        names.extend([
            'n_atoms', 'n_carbon', 'n_nitrogen', 'n_oxygen', 'n_sulfur', 'n_halogen',
            'molecular_weight', 'n_heavy_atoms', 'heteroatom_ratio', 'avg_electronegativity'
        ])

        # Geometric features (8)
        names.extend([
            'radius_gyration', 'max_span', 'anisotropy', 'distance_to_center',
            'binding_site_volume', 'burial_fraction', 'contact_area', 'packing_density'
        ])

        # Energy features (6)
        names.extend([
            'hbond_energy', 'hydrophobic_energy', 'pi_energy', 'salt_energy',
            'total_energy', 'avg_energy'
        ])

        return names
