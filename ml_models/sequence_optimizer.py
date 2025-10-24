"""
Sequence Optimizer using Genetic Algorithms and Gradient-based Methods

This module implements optimization algorithms to improve peptide sequences
for multi-target binding.
"""

import numpy as np
from typing import List, Dict, Tuple, Optional, Callable
from dataclasses import dataclass
import random


@dataclass
class OptimizationResult:
    """Container for optimization results."""
    optimized_sequence: str
    initial_score: float
    final_score: float
    iterations: int
    score_history: List[float]
    improvements: List[Tuple[int, str, str]]  # (iteration, mutation, score_change)


class SequenceOptimizer:
    """
    Optimize peptide sequences for multi-target binding.

    Implements multiple optimization strategies:
    - Genetic Algorithm (GA)
    - Simulated Annealing (SA)
    - Hill Climbing
    - Evolutionary Strategies
    """

    AMINO_ACIDS = 'ACDEFGHIKLMNPQRSTVWY'

    def __init__(self,
                 scoring_function: Callable[[str], float],
                 mutation_rate: float = 0.1,
                 max_iterations: int = 100):
        """
        Initialize the sequence optimizer.

        Args:
            scoring_function: Function that takes a sequence and returns a score
            mutation_rate: Probability of mutation per position
            max_iterations: Maximum number of optimization iterations
        """
        self.scoring_function = scoring_function
        self.mutation_rate = mutation_rate
        self.max_iterations = max_iterations

    def optimize_genetic_algorithm(self,
                                   initial_sequence: str,
                                   population_size: int = 50,
                                   elite_size: int = 10,
                                   tournament_size: int = 5) -> OptimizationResult:
        """
        Optimize sequence using Genetic Algorithm.

        Args:
            initial_sequence: Starting peptide sequence
            population_size: Number of sequences in population
            elite_size: Number of top sequences to preserve
            tournament_size: Size of tournament selection

        Returns:
            OptimizationResult with optimized sequence and metrics
        """
        # Initialize population
        population = self._initialize_population(initial_sequence, population_size)

        initial_score = self.scoring_function(initial_sequence)
        best_sequence = initial_sequence
        best_score = initial_score

        score_history = [initial_score]
        improvements = []

        for iteration in range(self.max_iterations):
            # Evaluate fitness
            fitness_scores = [(seq, self.scoring_function(seq)) for seq in population]
            fitness_scores.sort(key=lambda x: x[1], reverse=True)

            # Track best sequence
            if fitness_scores[0][1] > best_score:
                improvement = fitness_scores[0][1] - best_score
                improvements.append((iteration, best_sequence, fitness_scores[0][0]))
                best_sequence = fitness_scores[0][0]
                best_score = fitness_scores[0][1]

            score_history.append(best_score)

            # Elitism - keep top performers
            next_population = [seq for seq, _ in fitness_scores[:elite_size]]

            # Generate offspring
            while len(next_population) < population_size:
                # Tournament selection
                parent1 = self._tournament_selection(fitness_scores, tournament_size)
                parent2 = self._tournament_selection(fitness_scores, tournament_size)

                # Crossover
                if random.random() < 0.7:  # Crossover probability
                    child1, child2 = self._crossover(parent1, parent2)
                else:
                    child1, child2 = parent1, parent2

                # Mutation
                child1 = self._mutate(child1, self.mutation_rate)
                child2 = self._mutate(child2, self.mutation_rate)

                next_population.extend([child1, child2])

            population = next_population[:population_size]

            # Early stopping if no improvement
            if len(score_history) > 20:
                recent_improvement = best_score - score_history[-20]
                if recent_improvement < 0.001:
                    break

        return OptimizationResult(
            optimized_sequence=best_sequence,
            initial_score=initial_score,
            final_score=best_score,
            iterations=iteration + 1,
            score_history=score_history,
            improvements=improvements
        )

    def optimize_simulated_annealing(self,
                                     initial_sequence: str,
                                     initial_temp: float = 1.0,
                                     cooling_rate: float = 0.95,
                                     min_temp: float = 0.01) -> OptimizationResult:
        """
        Optimize sequence using Simulated Annealing.

        Args:
            initial_sequence: Starting peptide sequence
            initial_temp: Initial temperature
            cooling_rate: Temperature reduction factor (0-1)
            min_temp: Minimum temperature (stopping criterion)

        Returns:
            OptimizationResult with optimized sequence and metrics
        """
        current_sequence = initial_sequence
        current_score = self.scoring_function(initial_sequence)

        best_sequence = current_sequence
        best_score = current_score

        temperature = initial_temp
        score_history = [current_score]
        improvements = []
        iteration = 0

        while temperature > min_temp and iteration < self.max_iterations:
            # Generate neighbor
            neighbor = self._generate_neighbor(current_sequence)
            neighbor_score = self.scoring_function(neighbor)

            # Calculate acceptance probability
            delta = neighbor_score - current_score

            if delta > 0 or random.random() < np.exp(delta / temperature):
                current_sequence = neighbor
                current_score = neighbor_score

                # Update best if improved
                if current_score > best_score:
                    improvements.append((iteration, best_sequence, current_sequence))
                    best_sequence = current_sequence
                    best_score = current_score

            score_history.append(best_score)

            # Cool down
            temperature *= cooling_rate
            iteration += 1

        return OptimizationResult(
            optimized_sequence=best_sequence,
            initial_score=score_history[0],
            final_score=best_score,
            iterations=iteration,
            score_history=score_history,
            improvements=improvements
        )

    def optimize_hill_climbing(self,
                               initial_sequence: str,
                               num_neighbors: int = 20) -> OptimizationResult:
        """
        Optimize sequence using Hill Climbing.

        Args:
            initial_sequence: Starting peptide sequence
            num_neighbors: Number of neighbors to generate per iteration

        Returns:
            OptimizationResult with optimized sequence and metrics
        """
        current_sequence = initial_sequence
        current_score = self.scoring_function(initial_sequence)

        score_history = [current_score]
        improvements = []
        iteration = 0

        for iteration in range(self.max_iterations):
            # Generate neighbors
            neighbors = [self._generate_neighbor(current_sequence)
                        for _ in range(num_neighbors)]

            # Evaluate neighbors
            neighbor_scores = [(seq, self.scoring_function(seq))
                              for seq in neighbors]
            neighbor_scores.sort(key=lambda x: x[1], reverse=True)

            best_neighbor, best_neighbor_score = neighbor_scores[0]

            # Move to best neighbor if better
            if best_neighbor_score > current_score:
                improvements.append((iteration, current_sequence, best_neighbor))
                current_sequence = best_neighbor
                current_score = best_neighbor_score
            else:
                # No improvement - stop
                break

            score_history.append(current_score)

        return OptimizationResult(
            optimized_sequence=current_sequence,
            initial_score=score_history[0],
            final_score=current_score,
            iterations=iteration + 1,
            score_history=score_history,
            improvements=improvements
        )

    def optimize_multi_objective(self,
                                 initial_sequence: str,
                                 objectives: Dict[str, Callable[[str], float]],
                                 weights: Optional[Dict[str, float]] = None) -> OptimizationResult:
        """
        Optimize sequence for multiple objectives simultaneously.

        Args:
            initial_sequence: Starting peptide sequence
            objectives: Dictionary of {name: scoring_function}
            weights: Optional weights for each objective

        Returns:
            OptimizationResult with Pareto-optimal sequence
        """
        if weights is None:
            weights = {name: 1.0 for name in objectives.keys()}

        # Normalize weights
        total_weight = sum(weights.values())
        weights = {name: w / total_weight for name, w in weights.items()}

        # Create combined scoring function
        def combined_score(sequence: str) -> float:
            total = 0.0
            for name, objective in objectives.items():
                score = objective(sequence)
                total += score * weights[name]
            return total

        # Use genetic algorithm with combined objective
        original_scoring = self.scoring_function
        self.scoring_function = combined_score

        result = self.optimize_genetic_algorithm(initial_sequence)

        # Restore original scoring function
        self.scoring_function = original_scoring

        return result

    def _initialize_population(self,
                               initial_sequence: str,
                               size: int) -> List[str]:
        """Initialize population with variations of initial sequence."""
        population = [initial_sequence]

        for _ in range(size - 1):
            # Generate variant with random mutations
            mutated = self._mutate(initial_sequence, mutation_rate=0.3)
            population.append(mutated)

        return population

    def _mutate(self, sequence: str, mutation_rate: float) -> str:
        """Apply random mutations to sequence."""
        mutated = list(sequence)

        for i in range(len(mutated)):
            if random.random() < mutation_rate:
                mutated[i] = random.choice(self.AMINO_ACIDS)

        return ''.join(mutated)

    def _crossover(self, seq1: str, seq2: str) -> Tuple[str, str]:
        """Perform genetic crossover between two sequences."""
        if len(seq1) != len(seq2):
            # Align sequences to same length
            min_len = min(len(seq1), len(seq2))
            seq1 = seq1[:min_len]
            seq2 = seq2[:min_len]

        # Single-point crossover
        point = random.randint(1, len(seq1) - 1)
        child1 = seq1[:point] + seq2[point:]
        child2 = seq2[:point] + seq1[point:]

        return child1, child2

    def _generate_neighbor(self, sequence: str) -> str:
        """Generate a neighboring sequence with small mutation."""
        mutated = list(sequence)

        # Mutate 1-3 random positions
        num_mutations = random.randint(1, min(3, len(sequence)))
        positions = random.sample(range(len(sequence)), num_mutations)

        for pos in positions:
            mutated[pos] = random.choice(self.AMINO_ACIDS)

        return ''.join(mutated)

    def _tournament_selection(self,
                               fitness_scores: List[Tuple[str, float]],
                               tournament_size: int) -> str:
        """Select sequence using tournament selection."""
        tournament = random.sample(fitness_scores, tournament_size)
        tournament.sort(key=lambda x: x[1], reverse=True)
        return tournament[0][0]

    def batch_optimize(self,
                      sequences: List[str],
                      method: str = 'genetic') -> List[OptimizationResult]:
        """
        Optimize multiple sequences in batch.

        Args:
            sequences: List of peptide sequences to optimize
            method: Optimization method ('genetic', 'annealing', 'hill_climbing')

        Returns:
            List of OptimizationResults
        """
        results = []

        optimize_func = {
            'genetic': self.optimize_genetic_algorithm,
            'annealing': self.optimize_simulated_annealing,
            'hill_climbing': self.optimize_hill_climbing
        }.get(method, self.optimize_genetic_algorithm)

        for sequence in sequences:
            result = optimize_func(sequence)
            results.append(result)

        return results
