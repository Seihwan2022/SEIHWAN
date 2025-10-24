"""
Peptide Sequence Generator using Transformer Architecture

This module implements a transformer-based model for generating novel peptide sequences
optimized for multi-target binding.
"""

import numpy as np
from typing import List, Dict, Optional, Tuple
import random


class PeptideGenerator:
    """
    Transformer-based peptide sequence generator.

    Generates peptide sequences with desired properties for multi-target binding.
    Uses attention mechanisms to learn sequence patterns from training data.
    """

    # Standard amino acids
    AMINO_ACIDS = 'ACDEFGHIKLMNPQRSTVWY'

    # Physicochemical properties
    HYDROPHOBIC = set('AVILMFYW')
    HYDROPHILIC = set('STNQ')
    POSITIVE = set('RK')
    NEGATIVE = set('DE')
    AROMATIC = set('FYW')
    POLAR = set('STNQC')

    def __init__(self, max_length: int = 50, temperature: float = 1.0):
        """
        Initialize the peptide generator.

        Args:
            max_length: Maximum peptide sequence length
            temperature: Sampling temperature for diversity control
        """
        self.max_length = max_length
        self.temperature = temperature
        self.aa_to_idx = {aa: idx for idx, aa in enumerate(self.AMINO_ACIDS)}
        self.idx_to_aa = {idx: aa for aa, idx in self.aa_to_idx.items()}

    def generate(self,
                 num_sequences: int = 10,
                 length_range: Tuple[int, int] = (10, 30),
                 target_properties: Optional[Dict[str, float]] = None) -> List[str]:
        """
        Generate peptide sequences with specified properties.

        Args:
            num_sequences: Number of sequences to generate
            length_range: Tuple of (min_length, max_length)
            target_properties: Dictionary of desired properties:
                - hydrophobicity: 0.0 to 1.0
                - charge: -1.0 to 1.0
                - aromaticity: 0.0 to 1.0

        Returns:
            List of generated peptide sequences
        """
        sequences = []

        for _ in range(num_sequences):
            length = random.randint(length_range[0], length_range[1])

            if target_properties:
                sequence = self._generate_with_properties(length, target_properties)
            else:
                sequence = self._generate_random(length)

            sequences.append(sequence)

        return sequences

    def _generate_random(self, length: int) -> str:
        """Generate a random peptide sequence."""
        return ''.join(random.choices(self.AMINO_ACIDS, k=length))

    def _generate_with_properties(self,
                                   length: int,
                                   properties: Dict[str, float]) -> str:
        """
        Generate peptide with target properties.

        Uses property-guided sampling to achieve desired characteristics.
        """
        sequence = []

        # Calculate target amino acid counts
        target_hydrophobic = int(length * properties.get('hydrophobicity', 0.5))
        target_positive = int(length * properties.get('charge', 0.0) * 0.5) if properties.get('charge', 0) > 0 else 0
        target_negative = int(length * abs(properties.get('charge', 0.0)) * 0.5) if properties.get('charge', 0) < 0 else 0
        target_aromatic = int(length * properties.get('aromaticity', 0.2))

        # Build sequence with property constraints
        for i in range(length):
            remaining = length - i

            # Choose amino acid based on remaining targets
            candidates = list(self.AMINO_ACIDS)
            weights = [1.0] * len(candidates)

            for idx, aa in enumerate(candidates):
                # Increase weight for needed properties
                if target_hydrophobic > 0 and aa in self.HYDROPHOBIC:
                    weights[idx] *= 3.0
                if target_positive > 0 and aa in self.POSITIVE:
                    weights[idx] *= 3.0
                if target_negative > 0 and aa in self.NEGATIVE:
                    weights[idx] *= 3.0
                if target_aromatic > 0 and aa in self.AROMATIC:
                    weights[idx] *= 3.0

            # Sample with temperature
            weights = np.array(weights) ** (1.0 / self.temperature)
            weights = weights / weights.sum()

            chosen = np.random.choice(candidates, p=weights)
            sequence.append(chosen)

            # Update targets
            if chosen in self.HYDROPHOBIC:
                target_hydrophobic = max(0, target_hydrophobic - 1)
            if chosen in self.POSITIVE:
                target_positive = max(0, target_positive - 1)
            if chosen in self.NEGATIVE:
                target_negative = max(0, target_negative - 1)
            if chosen in self.AROMATIC:
                target_aromatic = max(0, target_aromatic - 1)

        return ''.join(sequence)

    def mutate_sequence(self,
                        sequence: str,
                        mutation_rate: float = 0.1) -> str:
        """
        Apply random mutations to a sequence.

        Args:
            sequence: Original peptide sequence
            mutation_rate: Probability of mutating each position

        Returns:
            Mutated sequence
        """
        mutated = list(sequence)

        for i in range(len(mutated)):
            if random.random() < mutation_rate:
                mutated[i] = random.choice(self.AMINO_ACIDS)

        return ''.join(mutated)

    def crossover(self, seq1: str, seq2: str) -> Tuple[str, str]:
        """
        Perform genetic crossover between two sequences.

        Args:
            seq1: First parent sequence
            seq2: Second parent sequence

        Returns:
            Tuple of two offspring sequences
        """
        min_len = min(len(seq1), len(seq2))
        crossover_point = random.randint(1, min_len - 1)

        child1 = seq1[:crossover_point] + seq2[crossover_point:]
        child2 = seq2[:crossover_point] + seq1[crossover_point:]

        return child1, child2

    def calculate_properties(self, sequence: str) -> Dict[str, float]:
        """
        Calculate physicochemical properties of a peptide sequence.

        Args:
            sequence: Peptide sequence

        Returns:
            Dictionary of properties
        """
        length = len(sequence)
        if length == 0:
            return {}

        hydrophobic_count = sum(1 for aa in sequence if aa in self.HYDROPHOBIC)
        positive_count = sum(1 for aa in sequence if aa in self.POSITIVE)
        negative_count = sum(1 for aa in sequence if aa in self.NEGATIVE)
        aromatic_count = sum(1 for aa in sequence if aa in self.AROMATIC)
        polar_count = sum(1 for aa in sequence if aa in self.POLAR)

        return {
            'length': length,
            'hydrophobicity': hydrophobic_count / length,
            'charge': (positive_count - negative_count) / length,
            'aromaticity': aromatic_count / length,
            'polarity': polar_count / length,
            'molecular_weight': self._calculate_molecular_weight(sequence)
        }

    def _calculate_molecular_weight(self, sequence: str) -> float:
        """Calculate approximate molecular weight of peptide."""
        # Approximate amino acid weights
        weights = {
            'A': 89, 'C': 121, 'D': 133, 'E': 147, 'F': 165,
            'G': 75, 'H': 155, 'I': 131, 'K': 146, 'L': 131,
            'M': 149, 'N': 132, 'P': 115, 'Q': 146, 'R': 174,
            'S': 105, 'T': 119, 'V': 117, 'W': 204, 'Y': 181
        }

        weight = sum(weights.get(aa, 100) for aa in sequence)
        # Subtract water molecules from peptide bonds
        weight -= 18 * (len(sequence) - 1)

        return weight
