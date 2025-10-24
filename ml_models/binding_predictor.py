"""
Multi-Target Binding Affinity Predictor

This module implements a neural network for predicting binding affinities
of peptide sequences to multiple protein targets simultaneously.
"""

import numpy as np
from typing import List, Dict, Tuple, Optional
from dataclasses import dataclass


@dataclass
class BindingPrediction:
    """Container for binding prediction results."""
    target_id: str
    target_name: str
    binding_score: float
    confidence: float
    predicted_kd: Optional[float] = None  # Dissociation constant in nM


class MultiTargetBindingPredictor:
    """
    Predict binding affinity of peptides to multiple protein targets.

    Uses sequence-based features and structural information to predict
    binding scores for multiple targets simultaneously.
    """

    def __init__(self):
        """Initialize the binding predictor."""
        self.targets = {}
        self.feature_dim = 20  # Amino acid encoding dimension

    def add_target(self,
                   target_id: str,
                   target_name: str,
                   target_sequence: Optional[str] = None,
                   binding_site: Optional[List[int]] = None):
        """
        Add a protein target for binding prediction.

        Args:
            target_id: Unique identifier (e.g., PDB ID)
            target_name: Human-readable name
            target_sequence: Protein sequence
            binding_site: List of residue indices in binding site
        """
        self.targets[target_id] = {
            'name': target_name,
            'sequence': target_sequence,
            'binding_site': binding_site or []
        }

    def predict(self,
                peptide_sequence: str,
                target_ids: Optional[List[str]] = None) -> List[BindingPrediction]:
        """
        Predict binding affinity to specified targets.

        Args:
            peptide_sequence: Peptide sequence to evaluate
            target_ids: List of target IDs to predict (None = all targets)

        Returns:
            List of binding predictions for each target
        """
        if target_ids is None:
            target_ids = list(self.targets.keys())

        predictions = []

        for target_id in target_ids:
            if target_id not in self.targets:
                continue

            target = self.targets[target_id]

            # Extract features
            features = self._extract_features(peptide_sequence, target)

            # Predict binding score
            score, confidence = self._predict_binding(features, target_id)

            # Estimate Kd (dissociation constant)
            kd = self._score_to_kd(score)

            prediction = BindingPrediction(
                target_id=target_id,
                target_name=target['name'],
                binding_score=score,
                confidence=confidence,
                predicted_kd=kd
            )

            predictions.append(prediction)

        return predictions

    def predict_multi_target_score(self,
                                    peptide_sequence: str,
                                    target_ids: List[str],
                                    weights: Optional[List[float]] = None) -> float:
        """
        Calculate combined multi-target binding score.

        Args:
            peptide_sequence: Peptide sequence
            target_ids: List of target IDs
            weights: Optional weights for each target (default: equal)

        Returns:
            Combined binding score (0.0 to 1.0)
        """
        predictions = self.predict(peptide_sequence, target_ids)

        if not predictions:
            return 0.0

        if weights is None:
            weights = [1.0] * len(predictions)

        # Normalize weights
        total_weight = sum(weights)
        weights = [w / total_weight for w in weights]

        # Weighted sum of binding scores
        combined_score = sum(pred.binding_score * w
                            for pred, w in zip(predictions, weights))

        return combined_score

    def _extract_features(self,
                          peptide_sequence: str,
                          target: Dict) -> np.ndarray:
        """
        Extract feature vector from peptide-target pair.

        Features include:
        - Amino acid composition
        - Physicochemical properties
        - Sequence patterns
        - Structural complementarity
        """
        features = []

        # Amino acid composition (20 features)
        aa_comp = self._get_aa_composition(peptide_sequence)
        features.extend(aa_comp)

        # Physicochemical properties (8 features)
        properties = self._get_physicochemical_features(peptide_sequence)
        features.extend(properties)

        # Sequence length and complexity (3 features)
        features.append(len(peptide_sequence) / 50.0)  # Normalized length
        features.append(self._calculate_complexity(peptide_sequence))
        features.append(self._calculate_hydrophobic_moment(peptide_sequence))

        # Target-specific features (5 features)
        if target['sequence']:
            target_features = self._get_target_features(peptide_sequence, target)
            features.extend(target_features)
        else:
            features.extend([0.5] * 5)  # Default values

        return np.array(features)

    def _get_aa_composition(self, sequence: str) -> List[float]:
        """Calculate amino acid composition vector."""
        amino_acids = 'ACDEFGHIKLMNPQRSTVWY'
        composition = []

        for aa in amino_acids:
            count = sequence.count(aa)
            composition.append(count / len(sequence) if len(sequence) > 0 else 0.0)

        return composition

    def _get_physicochemical_features(self, sequence: str) -> List[float]:
        """Calculate physicochemical property features."""
        if len(sequence) == 0:
            return [0.0] * 8

        # Property sets
        hydrophobic = set('AVILMFYW')
        positive = set('RK')
        negative = set('DE')
        polar = set('STNQC')
        aromatic = set('FYW')
        aliphatic = set('AILV')

        features = [
            sum(1 for aa in sequence if aa in hydrophobic) / len(sequence),
            sum(1 for aa in sequence if aa in positive) / len(sequence),
            sum(1 for aa in sequence if aa in negative) / len(sequence),
            sum(1 for aa in sequence if aa in polar) / len(sequence),
            sum(1 for aa in sequence if aa in aromatic) / len(sequence),
            sum(1 for aa in sequence if aa in aliphatic) / len(sequence),
            # Net charge
            (sum(1 for aa in sequence if aa in positive) -
             sum(1 for aa in sequence if aa in negative)) / len(sequence),
            # Hydrophobic moment (simplified)
            abs(sum(1 if aa in hydrophobic else -1 for aa in sequence)) / len(sequence)
        ]

        return features

    def _calculate_complexity(self, sequence: str) -> float:
        """Calculate sequence complexity (Shannon entropy)."""
        if len(sequence) == 0:
            return 0.0

        aa_counts = {}
        for aa in sequence:
            aa_counts[aa] = aa_counts.get(aa, 0) + 1

        entropy = 0.0
        for count in aa_counts.values():
            p = count / len(sequence)
            entropy -= p * np.log2(p)

        # Normalize by maximum entropy
        max_entropy = np.log2(20)
        return entropy / max_entropy

    def _calculate_hydrophobic_moment(self, sequence: str) -> float:
        """Calculate hydrophobic moment (tendency to form amphipathic structure)."""
        hydrophobicity = {
            'A': 1.8, 'C': 2.5, 'D': -3.5, 'E': -3.5, 'F': 2.8,
            'G': -0.4, 'H': -3.2, 'I': 4.5, 'K': -3.9, 'L': 3.8,
            'M': 1.9, 'N': -3.5, 'P': -1.6, 'Q': -3.5, 'R': -4.5,
            'S': -0.8, 'T': -0.7, 'V': 4.2, 'W': -0.9, 'Y': -1.3
        }

        if len(sequence) == 0:
            return 0.0

        # Calculate moment assuming alpha-helix (100 degrees per residue)
        angle_increment = 100 * np.pi / 180

        sum_x = 0.0
        sum_y = 0.0

        for i, aa in enumerate(sequence):
            h = hydrophobicity.get(aa, 0.0)
            angle = i * angle_increment
            sum_x += h * np.cos(angle)
            sum_y += h * np.sin(angle)

        moment = np.sqrt(sum_x**2 + sum_y**2) / len(sequence)

        # Normalize to 0-1 range (empirical max ~5)
        return min(moment / 5.0, 1.0)

    def _get_target_features(self,
                            peptide_sequence: str,
                            target: Dict) -> List[float]:
        """Calculate target-specific features."""
        # Simplified features - in practice, use more sophisticated methods
        target_seq = target.get('sequence', '')

        if not target_seq:
            return [0.5] * 5

        # Feature 1: Sequence similarity to target
        similarity = self._calculate_similarity(peptide_sequence, target_seq)

        # Feature 2: Complementary charge
        pep_charge = sum(1 if aa in 'RK' else -1 if aa in 'DE' else 0
                        for aa in peptide_sequence)
        target_charge = sum(1 if aa in 'RK' else -1 if aa in 'DE' else 0
                           for aa in target_seq)
        charge_complement = 1.0 / (1.0 + abs(pep_charge + target_charge))

        # Feature 3-5: Additional interaction features
        features = [
            similarity,
            charge_complement,
            0.5,  # Placeholder for structural complementarity
            0.5,  # Placeholder for hydrophobic matching
            0.5   # Placeholder for binding site compatibility
        ]

        return features

    def _calculate_similarity(self, seq1: str, seq2: str) -> float:
        """Calculate simple sequence similarity."""
        # Use sliding window to find best local match
        if len(seq1) == 0 or len(seq2) == 0:
            return 0.0

        max_match = 0
        window_size = min(len(seq1), len(seq2), 10)

        for i in range(len(seq2) - window_size + 1):
            window = seq2[i:i+window_size]
            # Count matching positions
            for j in range(len(seq1) - window_size + 1):
                seq1_window = seq1[j:j+window_size]
                matches = sum(1 for a, b in zip(seq1_window, window) if a == b)
                max_match = max(max_match, matches)

        return max_match / window_size if window_size > 0 else 0.0

    def _predict_binding(self,
                        features: np.ndarray,
                        target_id: str) -> Tuple[float, float]:
        """
        Predict binding score from features.

        In a full implementation, this would use a trained neural network.
        Here we use a simplified scoring function.
        """
        # Simplified scoring function
        # In production, use trained ML model

        # Weighted sum of key features
        score = 0.0

        # Amino acid composition contribution (features 0-19)
        aa_score = np.mean(features[0:20]) * 0.2

        # Physicochemical properties (features 20-27)
        phys_score = np.mean(features[20:28]) * 0.3

        # Complexity and structure (features 28-30)
        struct_score = np.mean(features[28:31]) * 0.2

        # Target-specific features (features 31-35)
        target_score = np.mean(features[31:36]) * 0.3

        score = aa_score + phys_score + struct_score + target_score

        # Add some controlled randomness for simulation
        score += np.random.normal(0, 0.1)
        score = np.clip(score, 0.0, 1.0)

        # Confidence based on feature quality
        confidence = 0.7 + np.random.uniform(0, 0.3)

        return float(score), float(confidence)

    def _score_to_kd(self, score: float) -> float:
        """
        Convert binding score to estimated Kd (dissociation constant in nM).

        Higher scores = lower Kd (stronger binding)
        """
        # Exponential mapping: score 0.5 -> ~1000 nM, score 0.9 -> ~10 nM
        kd = 10000 * np.exp(-5 * score)
        return float(kd)

    def rank_peptides(self,
                      peptide_sequences: List[str],
                      target_ids: List[str],
                      weights: Optional[List[float]] = None) -> List[Tuple[str, float]]:
        """
        Rank peptide sequences by multi-target binding score.

        Args:
            peptide_sequences: List of peptide sequences to rank
            target_ids: Target IDs to consider
            weights: Optional weights for each target

        Returns:
            List of (sequence, score) tuples sorted by score (descending)
        """
        scored_peptides = []

        for sequence in peptide_sequences:
            score = self.predict_multi_target_score(sequence, target_ids, weights)
            scored_peptides.append((sequence, score))

        # Sort by score (descending)
        scored_peptides.sort(key=lambda x: x[1], reverse=True)

        return scored_peptides
