"""
CPP Feature Extraction Module

This module provides comprehensive feature extraction for cell-penetrating peptides,
including physicochemical properties, amino acid composition, and structural descriptors.
"""

import numpy as np
from typing import Dict, List, Tuple
import re


class CPPFeatureExtractor:
    """Extract molecular features from peptide sequences for CPP prediction"""

    # Amino acid properties (normalized values)
    AA_PROPERTIES = {
        'A': {'hydrophobicity': 0.62, 'charge': 0.0, 'polarity': 0.0, 'mw': 89.1, 'pI': 6.0},
        'R': {'hydrophobicity': -2.53, 'charge': 1.0, 'polarity': 1.0, 'mw': 174.2, 'pI': 10.76},
        'N': {'hydrophobicity': -0.78, 'charge': 0.0, 'polarity': 1.0, 'mw': 132.1, 'pI': 5.41},
        'D': {'hydrophobicity': -0.90, 'charge': -1.0, 'polarity': 1.0, 'mw': 133.1, 'pI': 2.77},
        'C': {'hydrophobicity': 0.29, 'charge': 0.0, 'polarity': 0.0, 'mw': 121.2, 'pI': 5.07},
        'Q': {'hydrophobicity': -0.85, 'charge': 0.0, 'polarity': 1.0, 'mw': 146.2, 'pI': 5.65},
        'E': {'hydrophobicity': -0.74, 'charge': -1.0, 'polarity': 1.0, 'mw': 147.1, 'pI': 3.22},
        'G': {'hydrophobicity': 0.48, 'charge': 0.0, 'polarity': 0.0, 'mw': 75.1, 'pI': 5.97},
        'H': {'hydrophobicity': -0.40, 'charge': 0.5, 'polarity': 1.0, 'mw': 155.2, 'pI': 7.59},
        'I': {'hydrophobicity': 1.38, 'charge': 0.0, 'polarity': 0.0, 'mw': 131.2, 'pI': 6.02},
        'L': {'hydrophobicity': 1.06, 'charge': 0.0, 'polarity': 0.0, 'mw': 131.2, 'pI': 5.98},
        'K': {'hydrophobicity': -1.50, 'charge': 1.0, 'polarity': 1.0, 'mw': 146.2, 'pI': 9.74},
        'M': {'hydrophobicity': 0.64, 'charge': 0.0, 'polarity': 0.0, 'mw': 149.2, 'pI': 5.74},
        'F': {'hydrophobicity': 1.19, 'charge': 0.0, 'polarity': 0.0, 'mw': 165.2, 'pI': 5.48},
        'P': {'hydrophobicity': 0.12, 'charge': 0.0, 'polarity': 0.0, 'mw': 115.1, 'pI': 6.30},
        'S': {'hydrophobicity': -0.18, 'charge': 0.0, 'polarity': 1.0, 'mw': 105.1, 'pI': 5.68},
        'T': {'hydrophobicity': -0.05, 'charge': 0.0, 'polarity': 1.0, 'mw': 119.1, 'pI': 5.60},
        'W': {'hydrophobicity': 0.81, 'charge': 0.0, 'polarity': 0.0, 'mw': 204.2, 'pI': 5.89},
        'Y': {'hydrophobicity': 0.26, 'charge': 0.0, 'polarity': 1.0, 'mw': 181.2, 'pI': 5.66},
        'V': {'hydrophobicity': 1.08, 'charge': 0.0, 'polarity': 0.0, 'mw': 117.1, 'pI': 5.96}
    }

    STANDARD_AAS = list(AA_PROPERTIES.keys())

    def __init__(self):
        """Initialize feature extractor"""
        self.aa_to_idx = {aa: idx for idx, aa in enumerate(self.STANDARD_AAS)}
        self.idx_to_aa = {idx: aa for aa, idx in self.aa_to_idx.items()}

    def validate_sequence(self, sequence: str) -> bool:
        """Validate if sequence contains only standard amino acids"""
        sequence = sequence.upper().strip()
        return all(aa in self.STANDARD_AAS for aa in sequence)

    def clean_sequence(self, sequence: str) -> str:
        """Clean and validate peptide sequence"""
        sequence = sequence.upper().strip()
        sequence = re.sub(r'[^ARNDCQEGHILKMFPSTWYV]', '', sequence)
        return sequence

    def sequence_to_indices(self, sequence: str) -> np.ndarray:
        """Convert sequence to numerical indices"""
        sequence = self.clean_sequence(sequence)
        return np.array([self.aa_to_idx[aa] for aa in sequence])

    def indices_to_sequence(self, indices: np.ndarray) -> str:
        """Convert numerical indices back to sequence"""
        return ''.join([self.idx_to_aa[int(idx)] for idx in indices])

    def one_hot_encode(self, sequence: str, max_length: int = 50) -> np.ndarray:
        """
        One-hot encode peptide sequence

        Args:
            sequence: Amino acid sequence
            max_length: Maximum sequence length (padding/truncation)

        Returns:
            One-hot encoded array of shape (max_length, 20)
        """
        sequence = self.clean_sequence(sequence)

        # Truncate or pad sequence
        if len(sequence) > max_length:
            sequence = sequence[:max_length]

        # Initialize one-hot matrix
        encoded = np.zeros((max_length, 20))

        # Encode each position
        for i, aa in enumerate(sequence):
            if aa in self.aa_to_idx:
                encoded[i, self.aa_to_idx[aa]] = 1.0

        return encoded

    def calculate_composition(self, sequence: str) -> Dict[str, float]:
        """
        Calculate amino acid composition

        Returns:
            Dictionary with composition percentages for each amino acid
        """
        sequence = self.clean_sequence(sequence)
        length = len(sequence)

        if length == 0:
            return {aa: 0.0 for aa in self.STANDARD_AAS}

        composition = {}
        for aa in self.STANDARD_AAS:
            count = sequence.count(aa)
            composition[aa] = count / length

        return composition

    def calculate_physicochemical_properties(self, sequence: str) -> Dict[str, float]:
        """
        Calculate physicochemical properties of peptide

        Returns:
            Dictionary containing:
            - avg_hydrophobicity: Average hydrophobicity
            - net_charge: Net charge at pH 7
            - polarity_ratio: Ratio of polar residues
            - avg_molecular_weight: Average molecular weight
            - avg_pI: Average isoelectric point
            - length: Sequence length
        """
        sequence = self.clean_sequence(sequence)

        if len(sequence) == 0:
            return {
                'avg_hydrophobicity': 0.0,
                'net_charge': 0.0,
                'polarity_ratio': 0.0,
                'avg_molecular_weight': 0.0,
                'avg_pI': 0.0,
                'length': 0
            }

        hydrophobicity = []
        charges = []
        polarities = []
        molecular_weights = []
        pIs = []

        for aa in sequence:
            if aa in self.AA_PROPERTIES:
                props = self.AA_PROPERTIES[aa]
                hydrophobicity.append(props['hydrophobicity'])
                charges.append(props['charge'])
                polarities.append(props['polarity'])
                molecular_weights.append(props['mw'])
                pIs.append(props['pI'])

        return {
            'avg_hydrophobicity': np.mean(hydrophobicity),
            'net_charge': np.sum(charges),
            'polarity_ratio': np.mean(polarities),
            'avg_molecular_weight': np.mean(molecular_weights),
            'avg_pI': np.mean(pIs),
            'length': len(sequence)
        }

    def calculate_charge_distribution(self, sequence: str) -> Dict[str, float]:
        """
        Calculate charge distribution along sequence

        Returns:
            Dictionary with charge statistics
        """
        sequence = self.clean_sequence(sequence)

        if len(sequence) == 0:
            return {
                'positive_ratio': 0.0,
                'negative_ratio': 0.0,
                'charged_ratio': 0.0,
                'charge_density': 0.0
            }

        positive_count = sum(1 for aa in sequence if aa in ['R', 'K', 'H'])
        negative_count = sum(1 for aa in sequence if aa in ['D', 'E'])

        return {
            'positive_ratio': positive_count / len(sequence),
            'negative_ratio': negative_count / len(sequence),
            'charged_ratio': (positive_count + negative_count) / len(sequence),
            'charge_density': abs(positive_count - negative_count) / len(sequence)
        }

    def calculate_sequence_patterns(self, sequence: str) -> Dict[str, float]:
        """
        Detect common CPP sequence patterns

        Returns:
            Dictionary with pattern features
        """
        sequence = self.clean_sequence(sequence)
        length = len(sequence)

        if length == 0:
            return {
                'arg_content': 0.0,
                'lys_content': 0.0,
                'trp_content': 0.0,
                'aromatic_content': 0.0,
                'basic_cluster': 0.0
            }

        # Calculate specific amino acid contents
        arg_content = sequence.count('R') / length
        lys_content = sequence.count('K') / length
        trp_content = sequence.count('W') / length

        # Aromatic amino acids
        aromatic = sum(sequence.count(aa) for aa in ['F', 'Y', 'W'])
        aromatic_content = aromatic / length

        # Detect basic amino acid clusters (3+ consecutive R/K)
        basic_pattern = r'[RK]{3,}'
        basic_clusters = len(re.findall(basic_pattern, sequence))
        basic_cluster = min(basic_clusters / (length / 10), 1.0)  # Normalize

        return {
            'arg_content': arg_content,
            'lys_content': lys_content,
            'trp_content': trp_content,
            'aromatic_content': aromatic_content,
            'basic_cluster': basic_cluster
        }

    def extract_all_features(self, sequence: str) -> np.ndarray:
        """
        Extract all features as a single feature vector

        Returns:
            Feature vector combining all properties
        """
        # Get all feature dictionaries
        composition = self.calculate_composition(sequence)
        physicochemical = self.calculate_physicochemical_properties(sequence)
        charge_dist = self.calculate_charge_distribution(sequence)
        patterns = self.calculate_sequence_patterns(sequence)

        # Combine into single feature vector
        features = []

        # Add composition (20 features)
        features.extend([composition[aa] for aa in self.STANDARD_AAS])

        # Add physicochemical properties (6 features)
        features.extend([
            physicochemical['avg_hydrophobicity'],
            physicochemical['net_charge'],
            physicochemical['polarity_ratio'],
            physicochemical['avg_molecular_weight'] / 200.0,  # Normalize
            physicochemical['avg_pI'] / 14.0,  # Normalize
            physicochemical['length'] / 50.0  # Normalize
        ])

        # Add charge distribution (4 features)
        features.extend([
            charge_dist['positive_ratio'],
            charge_dist['negative_ratio'],
            charge_dist['charged_ratio'],
            charge_dist['charge_density']
        ])

        # Add sequence patterns (5 features)
        features.extend([
            patterns['arg_content'],
            patterns['lys_content'],
            patterns['trp_content'],
            patterns['aromatic_content'],
            patterns['basic_cluster']
        ])

        return np.array(features, dtype=np.float32)

    def batch_extract_features(self, sequences: List[str]) -> np.ndarray:
        """
        Extract features for multiple sequences

        Args:
            sequences: List of peptide sequences

        Returns:
            2D array of shape (n_sequences, n_features)
        """
        features = [self.extract_all_features(seq) for seq in sequences]
        return np.array(features)

    def get_feature_names(self) -> List[str]:
        """Get names of all features in the feature vector"""
        names = []

        # Composition features
        names.extend([f'comp_{aa}' for aa in self.STANDARD_AAS])

        # Physicochemical features
        names.extend([
            'avg_hydrophobicity',
            'net_charge',
            'polarity_ratio',
            'avg_molecular_weight',
            'avg_pI',
            'length'
        ])

        # Charge distribution features
        names.extend([
            'positive_ratio',
            'negative_ratio',
            'charged_ratio',
            'charge_density'
        ])

        # Pattern features
        names.extend([
            'arg_content',
            'lys_content',
            'trp_content',
            'aromatic_content',
            'basic_cluster'
        ])

        return names
