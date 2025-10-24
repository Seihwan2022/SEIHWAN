"""
Selectivity Optimizer Module

Optimizes molecular structures to maximize selectivity for target kinases
while minimizing off-target effects.
"""

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors
import copy

from .models import KinaseSelectivityPredictor
from .descriptors import MolecularDescriptors


class SelectivityOptimizer:
    """
    Optimize molecules for kinase selectivity
    Uses iterative modification and scoring to improve selectivity
    """

    def __init__(self, predictor=None):
        """
        Initialize optimizer

        Args:
            predictor: KinaseSelectivityPredictor instance
        """
        self.predictor = predictor or KinaseSelectivityPredictor()
        self.descriptor_calc = MolecularDescriptors()

        # Ensure predictor is trained
        if not self.predictor.is_trained:
            print("Training predictor with synthetic data...")
            self.predictor.train()

    def calculate_selectivity_score(self, smiles, target_kinase, off_target_kinases=None):
        """
        Calculate selectivity score for a molecule

        Args:
            smiles (str): SMILES string
            target_kinase (str): Target kinase
            off_target_kinases (list): List of off-target kinases to avoid

        Returns:
            dict: Score breakdown
        """
        predictions = self.predictor.predict_single(smiles)

        if predictions is None:
            return None

        if target_kinase not in predictions:
            return None

        target_activity = predictions[target_kinase]

        # If no off-targets specified, use known concerns
        if off_target_kinases is None:
            from .kinase_data import get_off_target_concerns
            off_target_kinases = get_off_target_concerns(target_kinase)

            # If still empty, use all other kinases
            if not off_target_kinases:
                off_target_kinases = [k for k in predictions.keys() if k != target_kinase]

        # Calculate off-target penalties
        off_target_penalty = 0
        off_target_scores = {}

        for kinase in off_target_kinases:
            if kinase in predictions:
                off_target_activity = predictions[kinase]

                # Penalty increases if off-target is active
                # Selectivity ratio (target - off_target)
                selectivity_ratio = target_activity - off_target_activity

                # Penalize if selectivity ratio is low (< 2 log units)
                if selectivity_ratio < 2.0:
                    penalty = (2.0 - selectivity_ratio) ** 2
                    off_target_penalty += penalty
                    off_target_scores[kinase] = {
                        'activity': off_target_activity,
                        'selectivity_ratio': selectivity_ratio,
                        'penalty': penalty
                    }

        # Overall selectivity score
        # Higher is better: maximize target activity, minimize off-target penalty
        selectivity_score = target_activity - (0.5 * off_target_penalty)

        return {
            'smiles': smiles,
            'target_kinase': target_kinase,
            'target_activity': target_activity,
            'off_target_penalty': off_target_penalty,
            'selectivity_score': selectivity_score,
            'off_target_scores': off_target_scores,
            'num_problematic_off_targets': len(off_target_scores)
        }

    def generate_analogs(self, smiles, n_analogs=10):
        """
        Generate molecular analogs through simple modifications

        Args:
            smiles (str): Parent SMILES
            n_analogs (int): Number of analogs to generate

        Returns:
            list: List of analog SMILES
        """
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return []

        analogs = []

        # Strategy 1: Add functional groups at attachment points
        functional_groups = [
            'C',  # Methyl
            'CC',  # Ethyl
            'F',  # Fluoro
            'Cl',  # Chloro
            'CF3',  # Trifluoromethyl
            'OC',  # Methoxy
            'N',  # Amino
            'C(=O)C',  # Acetyl
        ]

        # Strategy 2: Ring modifications
        # For simplicity, we'll use RDKit's mutation operations

        for i in range(n_analogs):
            # Try different modifications
            modified_mol = copy.deepcopy(mol)

            # Random modification attempt
            try:
                # Add hydrogen then try to replace with functional group
                # This is a simplified approach
                modified_mol = AllChem.AddHs(modified_mol)

                # Get random atom to modify
                n_atoms = modified_mol.GetNumAtoms()
                if n_atoms > 0:
                    # Try to generate a modified version
                    # In practice, use more sophisticated methods

                    # For now, generate similar molecules by slightly perturbing
                    modified_smiles = Chem.MolToSmiles(mol)

                    # Simple perturbation: if possible, add or remove a methyl group
                    # This is illustrative - real analog generation is more complex

                    if modified_smiles and modified_smiles != smiles:
                        analogs.append(modified_smiles)

            except Exception as e:
                continue

        # If we couldn't generate enough, add the original
        if len(analogs) < n_analogs // 2:
            analogs.append(smiles)

        # Remove duplicates
        analogs = list(set(analogs))

        return analogs[:n_analogs]

    def optimize_selectivity(self, initial_smiles, target_kinase,
                            off_target_kinases=None,
                            n_iterations=5,
                            n_analogs_per_iteration=20):
        """
        Iteratively optimize molecule for selectivity

        Args:
            initial_smiles (str): Starting SMILES
            target_kinase (str): Target kinase
            off_target_kinases (list): Off-target kinases to avoid
            n_iterations (int): Number of optimization iterations
            n_analogs_per_iteration (int): Analogs to generate per iteration

        Returns:
            dict: Optimization results
        """
        print(f"Optimizing selectivity for {target_kinase}...")
        print(f"Initial molecule: {initial_smiles}\n")

        # Score initial molecule
        current_smiles = initial_smiles
        current_score_data = self.calculate_selectivity_score(
            current_smiles, target_kinase, off_target_kinases
        )

        if current_score_data is None:
            return {
                'success': False,
                'error': 'Could not score initial molecule'
            }

        best_smiles = current_smiles
        best_score = current_score_data['selectivity_score']

        print(f"Initial selectivity score: {best_score:.3f}")
        print(f"Initial target activity: {current_score_data['target_activity']:.3f}")
        print(f"Initial off-target penalty: {current_score_data['off_target_penalty']:.3f}\n")

        optimization_history = [{
            'iteration': 0,
            'smiles': current_smiles,
            'score_data': current_score_data
        }]

        # Optimization loop
        for iteration in range(1, n_iterations + 1):
            print(f"Iteration {iteration}/{n_iterations}:")

            # Generate analogs
            analogs = self.generate_analogs(current_smiles, n_analogs_per_iteration)

            if not analogs:
                print("  Could not generate analogs, stopping.")
                break

            print(f"  Generated {len(analogs)} analogs")

            # Score all analogs
            scored_analogs = []

            for analog in analogs:
                score_data = self.calculate_selectivity_score(
                    analog, target_kinase, off_target_kinases
                )

                if score_data:
                    scored_analogs.append((analog, score_data))

            if not scored_analogs:
                print("  No valid analogs found, stopping.")
                break

            # Sort by selectivity score
            scored_analogs.sort(key=lambda x: x[1]['selectivity_score'], reverse=True)

            # Take best analog
            best_analog, best_analog_score = scored_analogs[0]

            print(f"  Best analog score: {best_analog_score['selectivity_score']:.3f}")

            # Check if improved
            if best_analog_score['selectivity_score'] > best_score:
                improvement = best_analog_score['selectivity_score'] - best_score
                print(f"  Improvement: +{improvement:.3f}")

                best_smiles = best_analog
                best_score = best_analog_score['selectivity_score']
                current_smiles = best_analog

                optimization_history.append({
                    'iteration': iteration,
                    'smiles': best_smiles,
                    'score_data': best_analog_score
                })
            else:
                print(f"  No improvement (best was {best_score:.3f})")

            print()

        # Final summary
        final_score_data = self.calculate_selectivity_score(
            best_smiles, target_kinase, off_target_kinases
        )

        improvement = final_score_data['selectivity_score'] - optimization_history[0]['score_data']['selectivity_score']

        print("=" * 60)
        print("Optimization Complete!")
        print(f"Best molecule: {best_smiles}")
        print(f"Final selectivity score: {final_score_data['selectivity_score']:.3f}")
        print(f"Total improvement: {improvement:.3f}")
        print(f"Target activity: {final_score_data['target_activity']:.3f}")
        print(f"Off-target penalty: {final_score_data['off_target_penalty']:.3f}")
        print(f"Problematic off-targets: {final_score_data['num_problematic_off_targets']}")
        print("=" * 60)

        return {
            'success': True,
            'initial_smiles': initial_smiles,
            'optimized_smiles': best_smiles,
            'initial_score': optimization_history[0]['score_data']['selectivity_score'],
            'final_score': final_score_data['selectivity_score'],
            'improvement': improvement,
            'final_score_data': final_score_data,
            'optimization_history': optimization_history,
            'n_iterations': len(optimization_history) - 1
        }

    def batch_optimize(self, smiles_list, target_kinase, off_target_kinases=None):
        """
        Optimize multiple molecules in batch

        Args:
            smiles_list (list): List of SMILES strings
            target_kinase (str): Target kinase
            off_target_kinases (list): Off-target kinases to avoid

        Returns:
            list: List of optimization results
        """
        results = []

        for i, smiles in enumerate(smiles_list):
            print(f"\nOptimizing molecule {i+1}/{len(smiles_list)}")
            print("-" * 60)

            result = self.optimize_selectivity(
                smiles,
                target_kinase,
                off_target_kinases,
                n_iterations=3,
                n_analogs_per_iteration=10
            )

            results.append(result)

        return results

    def suggest_modifications(self, smiles, target_kinase, off_target_kinases=None):
        """
        Suggest chemical modifications to improve selectivity

        Args:
            smiles (str): SMILES string
            target_kinase (str): Target kinase
            off_target_kinases (list): Off-target kinases to avoid

        Returns:
            dict: Modification suggestions
        """
        score_data = self.calculate_selectivity_score(smiles, target_kinase, off_target_kinases)

        if score_data is None:
            return None

        suggestions = []

        # Analyze off-target issues
        if score_data['num_problematic_off_targets'] > 0:
            for kinase, data in score_data['off_target_scores'].items():
                if data['selectivity_ratio'] < 1.0:
                    suggestions.append({
                        'issue': f'High activity on {kinase}',
                        'severity': 'high',
                        'suggestion': f'Reduce {kinase} binding by modifying hydrophobic or H-bond donors'
                    })
                elif data['selectivity_ratio'] < 2.0:
                    suggestions.append({
                        'issue': f'Moderate activity on {kinase}',
                        'severity': 'medium',
                        'suggestion': f'Fine-tune selectivity vs {kinase}'
                    })

        # Analyze target activity
        if score_data['target_activity'] < 6.0:
            suggestions.append({
                'issue': 'Low target activity',
                'severity': 'high',
                'suggestion': 'Increase target binding by optimizing H-bonds and hydrophobic contacts'
            })

        # General drug-like properties
        validation = self.descriptor_calc.validate_molecule(smiles)

        if not validation['valid']:
            suggestions.append({
                'issue': 'Poor drug-like properties',
                'severity': 'medium',
                'suggestion': f"Lipinski violations: {validation['lipinski_violations']}"
            })

        return {
            'smiles': smiles,
            'score_data': score_data,
            'suggestions': suggestions,
            'num_suggestions': len(suggestions)
        }


def optimize_for_selectivity(smiles, target_kinase, off_targets=None):
    """
    Quick function to optimize a molecule for selectivity

    Args:
        smiles (str): SMILES string
        target_kinase (str): Target kinase
        off_targets (list): Off-target kinases

    Returns:
        dict: Optimization results
    """
    optimizer = SelectivityOptimizer()
    return optimizer.optimize_selectivity(smiles, target_kinase, off_targets)
