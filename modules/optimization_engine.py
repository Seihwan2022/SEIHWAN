"""
Multi-Objective Optimization Engine
Optimizes molecules across multiple objectives simultaneously
"""

from typing import List, Dict, Callable, Optional, Tuple
import numpy as np
from dataclasses import dataclass
import random
from collections import defaultdict


@dataclass
class OptimizationObjective:
    """Represents a single optimization objective"""
    name: str
    score_function: Callable
    weight: float = 1.0
    maximize: bool = True  # True to maximize, False to minimize


@dataclass
class MoleculeCandidate:
    """Represents a candidate molecule in the optimization"""
    smiles: str
    scores: Dict[str, float]
    overall_score: float
    generation: int
    parent_smiles: Optional[str] = None


class OptimizationEngine:
    """
    Multi-objective optimization engine using genetic algorithm approaches
    """

    def __init__(self, objectives: List[OptimizationObjective],
                 population_size: int = 100,
                 mutation_rate: float = 0.3,
                 crossover_rate: float = 0.5):
        """
        Initialize optimization engine

        Args:
            objectives: List of optimization objectives
            population_size: Size of population per generation
            mutation_rate: Probability of mutation
            crossover_rate: Probability of crossover
        """
        self.objectives = objectives
        self.population_size = population_size
        self.mutation_rate = mutation_rate
        self.crossover_rate = crossover_rate

        self.population = []
        self.history = []
        self.best_molecules = []

    def evaluate_molecule(self, smiles: str, generation: int = 0,
                         parent_smiles: Optional[str] = None) -> MoleculeCandidate:
        """
        Evaluate a molecule against all objectives

        Args:
            smiles: SMILES string
            generation: Generation number
            parent_smiles: Parent molecule SMILES

        Returns:
            MoleculeCandidate with scores
        """
        scores = {}

        # Calculate score for each objective
        for objective in self.objectives:
            try:
                score = objective.score_function(smiles)
                scores[objective.name] = score
            except Exception as e:
                scores[objective.name] = 0.0

        # Calculate overall weighted score
        overall_score = self._calculate_overall_score(scores)

        return MoleculeCandidate(
            smiles=smiles,
            scores=scores,
            overall_score=overall_score,
            generation=generation,
            parent_smiles=parent_smiles
        )

    def _calculate_overall_score(self, scores: Dict[str, float]) -> float:
        """
        Calculate overall score from individual objective scores

        Args:
            scores: Dictionary of objective scores

        Returns:
            Overall weighted score
        """
        total_score = 0.0
        total_weight = 0.0

        for objective in self.objectives:
            score = scores.get(objective.name, 0.0)

            # Normalize score to 0-1 range (assuming scores are 0-100)
            normalized_score = score / 100.0

            # Invert if we want to minimize
            if not objective.maximize:
                normalized_score = 1.0 - normalized_score

            weighted_score = normalized_score * objective.weight
            total_score += weighted_score
            total_weight += objective.weight

        # Normalize by total weight
        if total_weight > 0:
            final_score = (total_score / total_weight) * 100
        else:
            final_score = 0.0

        return round(final_score, 2)

    def initialize_population(self, seed_molecules: List[str]):
        """
        Initialize population with seed molecules

        Args:
            seed_molecules: List of starting SMILES strings
        """
        self.population = []

        for smiles in seed_molecules[:self.population_size]:
            candidate = self.evaluate_molecule(smiles, generation=0)
            self.population.append(candidate)

        # Sort by overall score
        self.population.sort(key=lambda x: x.overall_score, reverse=True)

    def select_parents(self, n_parents: int) -> List[MoleculeCandidate]:
        """
        Select parents for next generation using tournament selection

        Args:
            n_parents: Number of parents to select

        Returns:
            List of selected parent molecules
        """
        parents = []

        for _ in range(n_parents):
            # Tournament selection
            tournament_size = min(5, len(self.population))
            tournament = random.sample(self.population, tournament_size)

            # Select best from tournament
            winner = max(tournament, key=lambda x: x.overall_score)
            parents.append(winner)

        return parents

    def calculate_pareto_front(self) -> List[MoleculeCandidate]:
        """
        Calculate Pareto front of non-dominated solutions

        Returns:
            List of molecules on the Pareto front
        """
        if not self.population:
            return []

        pareto_front = []

        for candidate in self.population:
            is_dominated = False

            for other in self.population:
                if candidate.smiles == other.smiles:
                    continue

                # Check if other dominates candidate
                dominates = True
                for objective in self.objectives:
                    obj_name = objective.name

                    candidate_score = candidate.scores.get(obj_name, 0)
                    other_score = other.scores.get(obj_name, 0)

                    if objective.maximize:
                        if other_score <= candidate_score:
                            dominates = False
                            break
                    else:
                        if other_score >= candidate_score:
                            dominates = False
                            break

                if dominates:
                    is_dominated = True
                    break

            if not is_dominated:
                pareto_front.append(candidate)

        return pareto_front

    def get_diversity_score(self, candidate: MoleculeCandidate) -> float:
        """
        Calculate diversity score relative to current population

        Args:
            candidate: Molecule candidate

        Returns:
            Diversity score (higher means more diverse)
        """
        if not self.population:
            return 1.0

        # Simple diversity based on SMILES string difference
        # In a real implementation, use molecular fingerprints
        smiles_set = set(c.smiles for c in self.population)

        if candidate.smiles in smiles_set:
            return 0.0

        # Calculate average edit distance (simplified)
        avg_distance = 1.0  # Placeholder

        return avg_distance

    def update_population(self, new_candidates: List[MoleculeCandidate]):
        """
        Update population with new candidates

        Args:
            new_candidates: New molecule candidates
        """
        # Combine current population with new candidates
        all_candidates = self.population + new_candidates

        # Remove duplicates
        unique_candidates = {}
        for candidate in all_candidates:
            if candidate.smiles not in unique_candidates:
                unique_candidates[candidate.smiles] = candidate
            else:
                # Keep the one with better score
                if candidate.overall_score > unique_candidates[candidate.smiles].overall_score:
                    unique_candidates[candidate.smiles] = candidate

        all_candidates = list(unique_candidates.values())

        # Sort by score
        all_candidates.sort(key=lambda x: x.overall_score, reverse=True)

        # Keep top molecules (elitism)
        elite_size = max(10, self.population_size // 10)
        elite = all_candidates[:elite_size]

        # Fill rest with diverse molecules
        remaining = all_candidates[elite_size:]
        random.shuffle(remaining)

        self.population = elite + remaining[:self.population_size - elite_size]

    def get_statistics(self) -> Dict[str, any]:
        """
        Get statistics about current population

        Returns:
            Dictionary with statistics
        """
        if not self.population:
            return {}

        overall_scores = [c.overall_score for c in self.population]

        stats = {
            'population_size': len(self.population),
            'best_score': max(overall_scores),
            'mean_score': np.mean(overall_scores),
            'median_score': np.median(overall_scores),
            'std_score': np.std(overall_scores),
            'worst_score': min(overall_scores)
        }

        # Statistics per objective
        objective_stats = {}
        for objective in self.objectives:
            obj_name = objective.name
            obj_scores = [c.scores.get(obj_name, 0) for c in self.population]

            objective_stats[obj_name] = {
                'best': max(obj_scores),
                'mean': np.mean(obj_scores),
                'worst': min(obj_scores)
            }

        stats['objectives'] = objective_stats

        return stats

    def get_top_molecules(self, n: int = 10) -> List[MoleculeCandidate]:
        """
        Get top N molecules by overall score

        Args:
            n: Number of molecules to return

        Returns:
            List of top molecules
        """
        sorted_pop = sorted(self.population, key=lambda x: x.overall_score, reverse=True)
        return sorted_pop[:n]

    def get_best_per_objective(self) -> Dict[str, MoleculeCandidate]:
        """
        Get best molecule for each objective

        Returns:
            Dictionary mapping objective name to best molecule
        """
        best_per_objective = {}

        for objective in self.objectives:
            obj_name = objective.name

            if objective.maximize:
                best = max(self.population, key=lambda x: x.scores.get(obj_name, 0))
            else:
                best = min(self.population, key=lambda x: x.scores.get(obj_name, float('inf')))

            best_per_objective[obj_name] = best

        return best_per_objective

    def analyze_optimization_progress(self) -> Dict[str, any]:
        """
        Analyze progress of optimization across generations

        Returns:
            Dictionary with progress analysis
        """
        if not self.history:
            return {'message': 'No history available'}

        generations = defaultdict(list)

        for candidate in self.history:
            generations[candidate.generation].append(candidate)

        progress = []
        for gen_num in sorted(generations.keys()):
            gen_candidates = generations[gen_num]
            scores = [c.overall_score for c in gen_candidates]

            progress.append({
                'generation': gen_num,
                'best_score': max(scores),
                'mean_score': np.mean(scores),
                'population_size': len(gen_candidates)
            })

        return {
            'total_generations': len(generations),
            'progress': progress,
            'improvement': progress[-1]['best_score'] - progress[0]['best_score'] if len(progress) > 1 else 0
        }

    def export_results(self) -> Dict[str, any]:
        """
        Export optimization results

        Returns:
            Dictionary with all results
        """
        return {
            'statistics': self.get_statistics(),
            'top_molecules': [
                {
                    'smiles': m.smiles,
                    'scores': m.scores,
                    'overall_score': m.overall_score,
                    'generation': m.generation
                }
                for m in self.get_top_molecules(20)
            ],
            'pareto_front': [
                {
                    'smiles': m.smiles,
                    'scores': m.scores,
                    'overall_score': m.overall_score
                }
                for m in self.calculate_pareto_front()
            ],
            'best_per_objective': {
                name: {
                    'smiles': mol.smiles,
                    'scores': mol.scores,
                    'overall_score': mol.overall_score
                }
                for name, mol in self.get_best_per_objective().items()
            },
            'optimization_config': {
                'population_size': self.population_size,
                'mutation_rate': self.mutation_rate,
                'crossover_rate': self.crossover_rate,
                'objectives': [
                    {
                        'name': obj.name,
                        'weight': obj.weight,
                        'maximize': obj.maximize
                    }
                    for obj in self.objectives
                ]
            }
        }

    def save_generation_history(self):
        """Save current population to history"""
        self.history.extend(self.population)

    def reset(self):
        """Reset optimization engine"""
        self.population = []
        self.history = []
        self.best_molecules = []
