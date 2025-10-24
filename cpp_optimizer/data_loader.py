"""
Dataset Loading and Preprocessing for CPP Training

This module provides functionality for loading CPP datasets and preparing
them for training the prediction model.
"""

import numpy as np
from typing import List, Tuple, Dict, Optional
import json


class CPPDataset:
    """
    Dataset handler for CPP sequences and penetration efficiency data
    """

    def __init__(self):
        """Initialize dataset"""
        self.sequences = []
        self.labels = []
        self.metadata = []

    def add_sample(self, sequence: str, efficiency: float, metadata: Optional[Dict] = None):
        """
        Add a single sample to dataset

        Args:
            sequence: Peptide sequence
            efficiency: Penetration efficiency (0-1)
            metadata: Additional metadata
        """
        self.sequences.append(sequence)
        self.labels.append(efficiency)
        self.metadata.append(metadata or {})

    def add_samples(
        self,
        sequences: List[str],
        efficiencies: List[float],
        metadata: Optional[List[Dict]] = None
    ):
        """
        Add multiple samples to dataset

        Args:
            sequences: List of peptide sequences
            efficiencies: List of penetration efficiencies
            metadata: List of metadata dictionaries
        """
        if metadata is None:
            metadata = [{}] * len(sequences)

        for seq, eff, meta in zip(sequences, efficiencies, metadata):
            self.add_sample(seq, eff, meta)

    def get_samples(self) -> Tuple[List[str], np.ndarray]:
        """
        Get all samples

        Returns:
            Tuple of (sequences, labels)
        """
        return self.sequences, np.array(self.labels)

    def split_train_val_test(
        self,
        train_ratio: float = 0.7,
        val_ratio: float = 0.15,
        test_ratio: float = 0.15,
        shuffle: bool = True,
        random_seed: int = 42
    ) -> Tuple['CPPDataset', 'CPPDataset', 'CPPDataset']:
        """
        Split dataset into train, validation, and test sets

        Args:
            train_ratio: Ratio of training data
            val_ratio: Ratio of validation data
            test_ratio: Ratio of test data
            shuffle: Whether to shuffle before splitting
            random_seed: Random seed for reproducibility

        Returns:
            Tuple of (train_dataset, val_dataset, test_dataset)
        """
        assert abs(train_ratio + val_ratio + test_ratio - 1.0) < 1e-6, \
            "Ratios must sum to 1.0"

        n_samples = len(self.sequences)
        indices = np.arange(n_samples)

        if shuffle:
            np.random.seed(random_seed)
            np.random.shuffle(indices)

        # Calculate split points
        train_end = int(n_samples * train_ratio)
        val_end = train_end + int(n_samples * val_ratio)

        # Split indices
        train_indices = indices[:train_end]
        val_indices = indices[train_end:val_end]
        test_indices = indices[val_end:]

        # Create datasets
        train_dataset = CPPDataset()
        val_dataset = CPPDataset()
        test_dataset = CPPDataset()

        for idx in train_indices:
            train_dataset.add_sample(
                self.sequences[idx],
                self.labels[idx],
                self.metadata[idx]
            )

        for idx in val_indices:
            val_dataset.add_sample(
                self.sequences[idx],
                self.labels[idx],
                self.metadata[idx]
            )

        for idx in test_indices:
            test_dataset.add_sample(
                self.sequences[idx],
                self.labels[idx],
                self.metadata[idx]
            )

        return train_dataset, val_dataset, test_dataset

    def save(self, filepath: str):
        """Save dataset to JSON file"""
        data = {
            'sequences': self.sequences,
            'labels': self.labels.tolist() if isinstance(self.labels, np.ndarray) else self.labels,
            'metadata': self.metadata
        }

        with open(filepath, 'w') as f:
            json.dump(data, f, indent=2)

    def load(self, filepath: str):
        """Load dataset from JSON file"""
        with open(filepath, 'r') as f:
            data = json.load(f)

        self.sequences = data['sequences']
        self.labels = data['labels']
        self.metadata = data['metadata']

    def __len__(self) -> int:
        """Get dataset size"""
        return len(self.sequences)

    def __getitem__(self, idx: int) -> Tuple[str, float, Dict]:
        """Get single item"""
        return self.sequences[idx], self.labels[idx], self.metadata[idx]


def create_synthetic_dataset(
    n_samples: int = 1000,
    min_length: int = 5,
    max_length: int = 30,
    random_seed: int = 42
) -> CPPDataset:
    """
    Create synthetic CPP dataset for training/testing

    This generates synthetic data based on known CPP characteristics:
    - High positive charge (Arg, Lys)
    - Aromatic residues (Trp, Phe, Tyr)
    - Amphipathic patterns

    Args:
        n_samples: Number of samples to generate
        min_length: Minimum sequence length
        max_length: Maximum sequence length
        random_seed: Random seed

    Returns:
        CPPDataset with synthetic samples
    """
    np.random.seed(random_seed)

    dataset = CPPDataset()

    # Amino acid groups
    positive = ['R', 'K']
    aromatic = ['F', 'W', 'Y']
    hydrophobic = ['A', 'V', 'L', 'I', 'M']
    polar = ['S', 'T', 'N', 'Q']
    all_aa = list('ARNDCQEGHILKMFPSTWYV')

    for _ in range(n_samples):
        length = np.random.randint(min_length, max_length + 1)

        # Generate sequence with CPP bias
        sequence = []
        base_efficiency = np.random.uniform(0.3, 0.7)

        # Strategy 1: High arginine content (40% of samples)
        if np.random.random() < 0.4:
            n_positive = int(length * np.random.uniform(0.3, 0.6))
            n_aromatic = int(length * np.random.uniform(0.1, 0.3))
            n_others = length - n_positive - n_aromatic

            sequence.extend(np.random.choice(positive, n_positive))
            sequence.extend(np.random.choice(aromatic, n_aromatic))
            sequence.extend(np.random.choice(all_aa, n_others))

            base_efficiency += 0.2

        # Strategy 2: Amphipathic (30% of samples)
        elif np.random.random() < 0.7:
            n_hydrophobic = int(length * 0.4)
            n_polar = int(length * 0.3)
            n_positive = length - n_hydrophobic - n_polar

            sequence.extend(np.random.choice(hydrophobic, n_hydrophobic))
            sequence.extend(np.random.choice(polar, n_polar))
            sequence.extend(np.random.choice(positive, n_positive))

            base_efficiency += 0.15

        # Strategy 3: Random (30% of samples)
        else:
            sequence.extend(np.random.choice(all_aa, length))
            base_efficiency -= 0.1

        # Shuffle sequence
        np.random.shuffle(sequence)
        sequence = ''.join(sequence)

        # Calculate efficiency with noise
        efficiency = base_efficiency

        # Bonus for specific patterns
        if sequence.count('R') >= 3:
            efficiency += 0.1
        if sequence.count('W') >= 1:
            efficiency += 0.05
        if 'RRR' in sequence or 'KKK' in sequence:
            efficiency += 0.1

        # Penalties
        if sequence.count('P') > length * 0.2:
            efficiency -= 0.1
        if length > 25:
            efficiency -= 0.05

        # Add noise
        efficiency += np.random.normal(0, 0.05)

        # Clip to valid range
        efficiency = np.clip(efficiency, 0.0, 1.0)

        # Add to dataset
        dataset.add_sample(
            sequence,
            float(efficiency),
            {'synthetic': True, 'length': length}
        )

    return dataset


def load_known_cpp_sequences() -> CPPDataset:
    """
    Load known CPP sequences with experimental data

    Returns:
        CPPDataset with known CPP sequences
    """
    dataset = CPPDataset()

    # Well-known CPPs with estimated efficiency
    known_cpps = [
        # TAT peptide variants
        ('GRKKRRQRRRPPQ', 0.85, {'name': 'TAT', 'type': 'cationic'}),
        ('RKKRRQRRR', 0.82, {'name': 'TAT-minimal', 'type': 'cationic'}),

        # Penetratin
        ('RQIKIWFQNRRMKWKK', 0.80, {'name': 'Penetratin', 'type': 'amphipathic'}),

        # Poly-arginine
        ('RRRRRRRRR', 0.78, {'name': 'R9', 'type': 'cationic'}),
        ('RRRRRRRR', 0.75, {'name': 'R8', 'type': 'cationic'}),
        ('RRRRRRR', 0.70, {'name': 'R7', 'type': 'cationic'}),

        # MAP (Model Amphipathic Peptide)
        ('KLALKLALKALKAALKLA', 0.76, {'name': 'MAP', 'type': 'amphipathic'}),

        # Transportan
        ('GWTLNSAGYLLGKINLKALAALAKKIL', 0.73, {'name': 'Transportan', 'type': 'chimeric'}),

        # pVEC
        ('LLIILRRRIRKQAHAHSK', 0.71, {'name': 'pVEC', 'type': 'amphipathic'}),

        # Low efficiency controls
        ('GGGGGGGG', 0.15, {'name': 'Poly-Gly', 'type': 'negative-control'}),
        ('AAAAAAAA', 0.20, {'name': 'Poly-Ala', 'type': 'negative-control'}),
        ('EDEDEDED', 0.18, {'name': 'Poly-acidic', 'type': 'negative-control'}),

        # Medium efficiency
        ('KKKWKK', 0.55, {'name': 'Short-cationic', 'type': 'cationic'}),
        ('RRLRRLL', 0.50, {'name': 'Mixed', 'type': 'mixed'}),
    ]

    for sequence, efficiency, metadata in known_cpps:
        dataset.add_sample(sequence, efficiency, metadata)

    return dataset


def augment_dataset(dataset: CPPDataset, augment_factor: int = 3) -> CPPDataset:
    """
    Augment dataset with sequence variations

    Args:
        dataset: Original dataset
        augment_factor: Number of variations per sequence

    Returns:
        Augmented dataset
    """
    augmented = CPPDataset()

    # Add original samples
    for seq, label, metadata in zip(dataset.sequences, dataset.labels, dataset.metadata):
        augmented.add_sample(seq, label, metadata)

    # Generate variations
    all_aa = list('ARNDCQEGHILKMFPSTWYV')

    for seq, label, metadata in zip(dataset.sequences, dataset.labels, dataset.metadata):
        for _ in range(augment_factor):
            # Random mutation
            seq_list = list(seq)
            n_mutations = max(1, int(len(seq) * 0.1))  # 10% mutations

            for _ in range(n_mutations):
                pos = np.random.randint(0, len(seq_list))
                seq_list[pos] = np.random.choice(all_aa)

            new_seq = ''.join(seq_list)

            # Slightly perturb label
            new_label = label + np.random.normal(0, 0.05)
            new_label = np.clip(new_label, 0.0, 1.0)

            new_metadata = metadata.copy()
            new_metadata['augmented'] = True

            augmented.add_sample(new_seq, float(new_label), new_metadata)

    return augmented
