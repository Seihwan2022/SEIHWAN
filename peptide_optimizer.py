"""
Peptide Stability Optimization and Design Module
Provides algorithms for therapeutic peptide design and optimization
"""

import numpy as np
from typing import Dict, List, Tuple, Optional
import random
from collections import defaultdict


class PeptideStabilityAnalyzer:
    """
    Analyzes and optimizes peptide stability
    """

    def __init__(self):
        # Amino acid stability scores (simplified)
        self.stability_scores = {
            'A': 1.0, 'C': 0.5, 'D': -0.5, 'E': -0.5, 'F': 0.8,
            'G': 0.3, 'H': 0.2, 'I': 1.2, 'K': -0.3, 'L': 1.1,
            'M': 0.7, 'N': -0.2, 'P': 0.6, 'Q': -0.2, 'R': -0.4,
            'S': 0.1, 'T': 0.4, 'V': 1.0, 'W': 0.9, 'Y': 0.7
        }

        # Hydrophobicity scale (Kyte-Doolittle)
        self.hydrophobicity = {
            'A': 1.8, 'C': 2.5, 'D': -3.5, 'E': -3.5, 'F': 2.8,
            'G': -0.4, 'H': -3.2, 'I': 4.5, 'K': -3.9, 'L': 3.8,
            'M': 1.9, 'N': -3.5, 'P': -1.6, 'Q': -3.5, 'R': -4.5,
            'S': -0.8, 'T': -0.7, 'V': 4.2, 'W': -0.9, 'Y': -1.3
        }

        # Helix propensity
        self.helix_propensity = {
            'A': 1.42, 'C': 0.70, 'D': 1.01, 'E': 1.51, 'F': 1.13,
            'G': 0.57, 'H': 1.00, 'I': 1.08, 'K': 1.16, 'L': 1.21,
            'M': 1.45, 'N': 0.67, 'P': 0.57, 'Q': 1.11, 'R': 0.98,
            'S': 0.77, 'T': 0.83, 'V': 1.06, 'W': 1.08, 'Y': 0.69
        }

        # Sheet propensity
        self.sheet_propensity = {
            'A': 0.83, 'C': 1.19, 'D': 0.54, 'E': 0.37, 'F': 1.38,
            'G': 0.75, 'H': 0.87, 'I': 1.60, 'K': 0.74, 'L': 1.30,
            'M': 1.05, 'N': 0.89, 'P': 0.55, 'Q': 1.10, 'R': 0.93,
            'S': 0.75, 'T': 1.19, 'V': 1.70, 'W': 1.37, 'Y': 1.47
        }

    def calculate_stability_score(self, sequence: str) -> float:
        """
        Calculate overall stability score for peptide sequence

        Args:
            sequence: Amino acid sequence

        Returns:
            Stability score (higher is better)
        """
        if not sequence:
            return 0.0

        scores = [self.stability_scores.get(aa, 0) for aa in sequence]
        return sum(scores) / len(scores)

    def calculate_hydrophobic_moment(self, sequence: str, window: int = 11) -> float:
        """
        Calculate hydrophobic moment (indicator of amphipathicity)

        Args:
            sequence: Amino acid sequence
            window: Window size for calculation

        Returns:
            Hydrophobic moment
        """
        if len(sequence) < window:
            window = len(sequence)

        moments = []
        for i in range(len(sequence) - window + 1):
            segment = sequence[i:i + window]

            # Calculate moment vector
            angle_step = 100  # degrees for alpha helix
            x_sum = 0.0
            y_sum = 0.0

            for j, aa in enumerate(segment):
                h = self.hydrophobicity.get(aa, 0)
                angle = np.radians(j * angle_step)
                x_sum += h * np.cos(angle)
                y_sum += h * np.sin(angle)

            moment = np.sqrt(x_sum ** 2 + y_sum ** 2) / window
            moments.append(moment)

        return max(moments) if moments else 0.0

    def calculate_secondary_structure_propensity(self, sequence: str) -> Dict[str, float]:
        """
        Calculate propensity for secondary structure formation

        Args:
            sequence: Amino acid sequence

        Returns:
            Dictionary with helix and sheet propensities
        """
        helix_score = np.mean([self.helix_propensity.get(aa, 1.0) for aa in sequence])
        sheet_score = np.mean([self.sheet_propensity.get(aa, 1.0) for aa in sequence])

        return {
            'helix_propensity': round(helix_score, 3),
            'sheet_propensity': round(sheet_score, 3),
            'predicted_structure': 'helix' if helix_score > sheet_score else 'sheet'
        }

    def analyze_sequence(self, sequence: str) -> Dict:
        """
        Comprehensive sequence analysis

        Args:
            sequence: Amino acid sequence

        Returns:
            Dictionary with analysis results
        """
        # Basic properties
        length = len(sequence)
        hydrophobic = sum(1 for aa in sequence if self.hydrophobicity.get(aa, 0) > 0)
        charged = sum(1 for aa in sequence if aa in 'DEKR')

        # Stability metrics
        stability_score = self.calculate_stability_score(sequence)
        hydrophobic_moment = self.calculate_hydrophobic_moment(sequence)
        ss_propensity = self.calculate_secondary_structure_propensity(sequence)

        # Net charge
        positive = sum(1 for aa in sequence if aa in 'KRH')
        negative = sum(1 for aa in sequence if aa in 'DE')
        net_charge = positive - negative

        # Therapeutic properties
        therapeutic_score = self._calculate_therapeutic_score(sequence)

        return {
            'length': length,
            'stability_score': round(stability_score, 3),
            'hydrophobic_moment': round(hydrophobic_moment, 3),
            'hydrophobic_residues': hydrophobic,
            'charged_residues': charged,
            'net_charge': net_charge,
            'secondary_structure': ss_propensity,
            'therapeutic_score': therapeutic_score,
            'aggregation_propensity': self._calculate_aggregation_propensity(sequence)
        }

    def _calculate_therapeutic_score(self, sequence: str) -> Dict[str, float]:
        """
        Calculate therapeutic potential score

        Args:
            sequence: Amino acid sequence

        Returns:
            Dictionary with therapeutic metrics
        """
        # Cell penetration (positive charge helps)
        positive_charge = sum(1 for aa in sequence if aa in 'KR')
        cell_penetration = min(positive_charge / len(sequence) * 10, 1.0)

        # Proteolytic stability (avoid certain cleavage sites)
        protease_sites = sum(1 for i in range(len(sequence) - 1)
                           if sequence[i:i+2] in ['KK', 'RR', 'KR', 'RK'])
        proteolytic_stability = max(0, 1 - protease_sites / max(1, len(sequence) - 1))

        # Overall therapeutic score
        overall = (cell_penetration + proteolytic_stability) / 2

        return {
            'cell_penetration': round(cell_penetration, 3),
            'proteolytic_stability': round(proteolytic_stability, 3),
            'overall': round(overall, 3)
        }

    def _calculate_aggregation_propensity(self, sequence: str) -> Dict[str, float]:
        """
        Calculate aggregation propensity

        Args:
            sequence: Amino acid sequence

        Returns:
            Aggregation metrics
        """
        # Hydrophobic clusters increase aggregation
        hydrophobic_aa = 'VILMFYW'
        max_cluster = 0
        current_cluster = 0

        for aa in sequence:
            if aa in hydrophobic_aa:
                current_cluster += 1
                max_cluster = max(max_cluster, current_cluster)
            else:
                current_cluster = 0

        aggregation_score = min(max_cluster / 5.0, 1.0)

        return {
            'score': round(aggregation_score, 3),
            'max_hydrophobic_cluster': max_cluster,
            'risk': 'high' if aggregation_score > 0.6 else 'medium' if aggregation_score > 0.3 else 'low'
        }


class PeptideOptimizer:
    """
    Optimizes peptide sequences for stability and therapeutic properties
    """

    def __init__(self):
        self.analyzer = PeptideStabilityAnalyzer()
        self.amino_acids = list('ACDEFGHIKLMNPQRSTVWY')

    def suggest_mutations(self, sequence: str, n_suggestions: int = 5) -> List[Dict]:
        """
        Suggest mutations to improve stability

        Args:
            sequence: Original amino acid sequence
            n_suggestions: Number of suggestions to generate

        Returns:
            List of mutation suggestions with scores
        """
        suggestions = []
        original_analysis = self.analyzer.analyze_sequence(sequence)
        original_score = original_analysis['stability_score']

        # Try single point mutations
        for position in range(len(sequence)):
            original_aa = sequence[position]

            for new_aa in self.amino_acids:
                if new_aa == original_aa:
                    continue

                # Create mutant sequence
                mutant = sequence[:position] + new_aa + sequence[position + 1:]

                # Analyze mutant
                mutant_analysis = self.analyzer.analyze_sequence(mutant)
                mutant_score = mutant_analysis['stability_score']

                if mutant_score > original_score:
                    improvement = mutant_score - original_score

                    suggestions.append({
                        'position': position + 1,
                        'original': original_aa,
                        'mutation': new_aa,
                        'mutant_sequence': mutant,
                        'original_score': round(original_score, 3),
                        'mutant_score': round(mutant_score, 3),
                        'improvement': round(improvement, 3),
                        'mutant_analysis': mutant_analysis
                    })

        # Sort by improvement and return top suggestions
        suggestions.sort(key=lambda x: x['improvement'], reverse=True)

        return suggestions[:n_suggestions]

    def optimize_sequence(self, sequence: str, max_iterations: int = 10,
                         target_property: str = 'stability') -> Dict:
        """
        Optimize sequence iteratively

        Args:
            sequence: Initial sequence
            max_iterations: Maximum optimization iterations
            target_property: Property to optimize ('stability', 'therapeutic', 'helix')

        Returns:
            Optimization results
        """
        current_sequence = sequence
        optimization_history = []

        for iteration in range(max_iterations):
            # Analyze current sequence
            analysis = self.analyzer.analyze_sequence(current_sequence)

            # Get score based on target property
            if target_property == 'stability':
                current_score = analysis['stability_score']
            elif target_property == 'therapeutic':
                current_score = analysis['therapeutic_score']['overall']
            elif target_property == 'helix':
                current_score = analysis['secondary_structure']['helix_propensity']
            else:
                current_score = analysis['stability_score']

            optimization_history.append({
                'iteration': iteration,
                'sequence': current_sequence,
                'score': round(current_score, 3),
                'analysis': analysis
            })

            # Get mutation suggestions
            suggestions = self.suggest_mutations(current_sequence, n_suggestions=1)

            if not suggestions:
                print(f"No beneficial mutations found at iteration {iteration}")
                break

            # Apply best mutation
            best_suggestion = suggestions[0]
            current_sequence = best_suggestion['mutant_sequence']

            print(f"Iteration {iteration}: {best_suggestion['original']}{best_suggestion['position']}{best_suggestion['mutation']}, "
                  f"Score: {best_suggestion['original_score']} -> {best_suggestion['mutant_score']}")

        return {
            'original_sequence': sequence,
            'optimized_sequence': current_sequence,
            'original_analysis': optimization_history[0]['analysis'],
            'final_analysis': optimization_history[-1]['analysis'],
            'optimization_history': optimization_history,
            'total_iterations': len(optimization_history)
        }

    def design_therapeutic_peptide(self, length: int = 10, target: str = 'antimicrobial') -> Dict:
        """
        Design a therapeutic peptide from scratch

        Args:
            length: Desired peptide length
            target: Target application ('antimicrobial', 'cell_penetrating', 'stable')

        Returns:
            Designed peptide and analysis
        """
        # Design rules based on target
        if target == 'antimicrobial':
            # Antimicrobial peptides: positive charge, amphipathic
            aa_pool = list('KKRRLLIIVVFFWW')
        elif target == 'cell_penetrating':
            # Cell penetrating peptides: high positive charge
            aa_pool = list('RRKKGGFFWW')
        elif target == 'stable':
            # Stable peptides: helix-forming, non-aggregating
            aa_pool = list('AAEELLLKKK')
        else:
            aa_pool = self.amino_acids

        # Generate random sequences and select best
        best_sequence = None
        best_score = -999

        for _ in range(100):
            sequence = ''.join(random.choices(aa_pool, k=length))
            analysis = self.analyzer.analyze_sequence(sequence)

            # Score based on target
            if target == 'antimicrobial':
                score = (analysis['net_charge'] / length +
                        analysis['hydrophobic_moment'])
            elif target == 'cell_penetrating':
                score = analysis['therapeutic_score']['cell_penetration']
            elif target == 'stable':
                score = analysis['stability_score']
            else:
                score = analysis['stability_score']

            if score > best_score:
                best_score = score
                best_sequence = sequence

        # Optimize the designed sequence
        optimization_result = self.optimize_sequence(best_sequence, max_iterations=5)

        return {
            'designed_sequence': optimization_result['optimized_sequence'],
            'target': target,
            'length': length,
            'analysis': optimization_result['final_analysis'],
            'design_score': round(best_score, 3)
        }


if __name__ == "__main__":
    # Test the optimizer
    print("Testing Peptide Optimizer...")

    analyzer = PeptideStabilityAnalyzer()
    optimizer = PeptideOptimizer()

    # Test sequence
    test_sequence = "GIGKFLHSAKKF"
    print(f"\nAnalyzing sequence: {test_sequence}")

    analysis = analyzer.analyze_sequence(test_sequence)
    print(f"\nStability Score: {analysis['stability_score']}")
    print(f"Therapeutic Score: {analysis['therapeutic_score']}")
    print(f"Secondary Structure: {analysis['secondary_structure']}")

    # Test optimization
    print("\n\nOptimizing sequence...")
    result = optimizer.optimize_sequence(test_sequence, max_iterations=5)
    print(f"\nOriginal: {result['original_sequence']}")
    print(f"Optimized: {result['optimized_sequence']}")
    print(f"Improvement: {result['final_analysis']['stability_score'] - result['original_analysis']['stability_score']:.3f}")
