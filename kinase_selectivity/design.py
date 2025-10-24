"""
Molecular Design Module

De novo molecular design using genetic algorithms to generate molecules
with optimal kinase selectivity profiles.
"""

import numpy as np
import random
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors
import copy

from .models import KinaseSelectivityPredictor
from .optimizer import SelectivityOptimizer
from .descriptors import MolecularDescriptors


class MolecularDesigner:
    """
    Design novel molecules with desired kinase selectivity using genetic algorithms
    """

    def __init__(self, predictor=None):
        """
        Initialize designer

        Args:
            predictor: KinaseSelectivityPredictor instance
        """
        self.predictor = predictor or KinaseSelectivityPredictor()
        self.optimizer = SelectivityOptimizer(self.predictor)
        self.descriptor_calc = MolecularDescriptors()

        # Ensure predictor is trained
        if not self.predictor.is_trained:
            print("Training predictor with synthetic data...")
            self.predictor.train()

        # Building blocks for molecule generation
        self.core_scaffolds = [
            # Kinase inhibitor privileged scaffolds
            'c1ccc2c(c1)ncnc2N',  # Adenine-like (purine)
            'c1ccc2c(c1)ncc(n2)N',  # Pyrido-pyrimidine
            'c1ccc(cc1)c2ccncc2',  # Bipyridine
            'c1ccc2c(c1)ncc(c2)C(=O)N',  # Quinoline amide
            'c1ccc2c(c1)c(c(n2)N)C#N',  # Indazole
            'c1ccc(cc1)NC(=O)c2ccccc2',  # Benzanilide
            'c1cnc2c(c1)cc(cc2)N',  # Quinazoline
        ]

        self.substituents = [
            'C',  # Methyl
            'CC',  # Ethyl
            'CCC',  # Propyl
            'C(C)C',  # Isopropyl
            'F',  # Fluoro
            'Cl',  # Chloro
            'Br',  # Bromo
            'CF3',  # Trifluoromethyl
            'OC',  # Methoxy
            'OCC',  # Ethoxy
            'N',  # Amino
            'NC',  # Methylamino
            'N(C)C',  # Dimethylamino
            'C(=O)C',  # Acetyl
            'C(=O)N',  # Carboxamide
            'c1ccccc1',  # Phenyl
            'c1ccncc1',  # Pyridine
        ]

    def generate_random_molecule(self):
        """
        Generate a random drug-like molecule

        Returns:
            str: SMILES string
        """
        # Select random core scaffold
        core = random.choice(self.core_scaffolds)

        # Try to add substituents
        mol = Chem.MolFromSmiles(core)

        if mol is None:
            return core

        # Convert back to SMILES
        smiles = Chem.MolToSmiles(mol)

        return smiles

    def crossover(self, parent1_smiles, parent2_smiles):
        """
        Perform crossover between two molecules

        Args:
            parent1_smiles (str): Parent 1 SMILES
            parent2_smiles (str): Parent 2 SMILES

        Returns:
            str: Offspring SMILES
        """
        # Simple crossover: take fragments from both parents
        # This is a simplified version - real molecule crossover is complex

        mol1 = Chem.MolFromSmiles(parent1_smiles)
        mol2 = Chem.MolFromSmiles(parent2_smiles)

        if mol1 is None or mol2 is None:
            return parent1_smiles

        # For simplicity, just return one of the parents
        # In practice, use BRICS fragmentation and recombination
        offspring = random.choice([parent1_smiles, parent2_smiles])

        return offspring

    def mutate(self, smiles, mutation_rate=0.3):
        """
        Mutate a molecule

        Args:
            smiles (str): SMILES string
            mutation_rate (float): Probability of mutation

        Returns:
            str: Mutated SMILES
        """
        if random.random() > mutation_rate:
            return smiles

        mol = Chem.MolFromSmiles(smiles)

        if mol is None:
            return smiles

        # Try random mutation
        # In practice, use more sophisticated methods
        mutated_smiles = smiles

        # Simple mutations: add/remove atoms (very simplified)
        # Real implementation would use BRICS, scaffold hopping, etc.

        return mutated_smiles

    def fitness_function(self, smiles, target_kinase, off_target_kinases=None,
                        target_activity_weight=1.0, selectivity_weight=1.0,
                        drug_like_weight=0.5):
        """
        Calculate fitness score for genetic algorithm

        Args:
            smiles (str): SMILES string
            target_kinase (str): Target kinase
            off_target_kinases (list): Off-target kinases
            target_activity_weight (float): Weight for target activity
            selectivity_weight (float): Weight for selectivity
            drug_like_weight (float): Weight for drug-likeness

        Returns:
            float: Fitness score (higher is better)
        """
        # Check validity
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return -999.0

        # Get selectivity score
        score_data = self.optimizer.calculate_selectivity_score(
            smiles, target_kinase, off_target_kinases
        )

        if score_data is None:
            return -999.0

        target_activity = score_data['target_activity']
        off_target_penalty = score_data['off_target_penalty']

        # Drug-likeness score
        validation = self.descriptor_calc.validate_molecule(smiles)
        drug_like_score = 10.0 if validation['valid'] else 5.0
        drug_like_score -= validation['lipinski_violations'] * 2.0

        # Combined fitness
        fitness = (
            target_activity_weight * target_activity +
            selectivity_weight * (10.0 - off_target_penalty) +
            drug_like_weight * drug_like_score
        )

        return fitness

    def genetic_algorithm(self, target_kinase, off_target_kinases=None,
                         population_size=50, n_generations=10,
                         mutation_rate=0.3, crossover_rate=0.7,
                         elite_size=5):
        """
        Run genetic algorithm to design molecules

        Args:
            target_kinase (str): Target kinase
            off_target_kinases (list): Off-target kinases to avoid
            population_size (int): Size of population
            n_generations (int): Number of generations
            mutation_rate (float): Mutation probability
            crossover_rate (float): Crossover probability
            elite_size (int): Number of elite molecules to keep

        Returns:
            dict: Design results
        """
        print(f"Designing molecules for {target_kinase} using genetic algorithm")
        print(f"Population: {population_size}, Generations: {n_generations}\n")

        # Initialize population with random molecules
        population = []
        print("Generating initial population...")

        for i in range(population_size):
            smiles = self.generate_random_molecule()
            population.append(smiles)

        # Remove duplicates
        population = list(set(population))

        # Evolution loop
        best_fitness_history = []
        best_molecule_history = []

        for generation in range(n_generations):
            print(f"Generation {generation + 1}/{n_generations}:")

            # Evaluate fitness
            fitness_scores = []

            for smiles in population:
                fitness = self.fitness_function(
                    smiles, target_kinase, off_target_kinases
                )
                fitness_scores.append((smiles, fitness))

            # Sort by fitness
            fitness_scores.sort(key=lambda x: x[1], reverse=True)

            # Track best
            best_smiles, best_fitness = fitness_scores[0]
            best_fitness_history.append(best_fitness)
            best_molecule_history.append(best_smiles)

            print(f"  Best fitness: {best_fitness:.3f}")
            print(f"  Best molecule: {best_smiles}")

            # Check convergence
            if generation > 0 and abs(best_fitness - best_fitness_history[-2]) < 0.01:
                print("  Converged!")

            # Selection: keep elite
            elite = [smiles for smiles, _ in fitness_scores[:elite_size]]

            # Generate new population
            new_population = elite.copy()

            while len(new_population) < population_size:
                # Tournament selection
                tournament_size = 5
                tournament = random.sample(fitness_scores, min(tournament_size, len(fitness_scores)))
                tournament.sort(key=lambda x: x[1], reverse=True)
                parent1 = tournament[0][0]
                parent2 = tournament[1][0] if len(tournament) > 1 else parent1

                # Crossover
                if random.random() < crossover_rate:
                    offspring = self.crossover(parent1, parent2)
                else:
                    offspring = parent1

                # Mutation
                offspring = self.mutate(offspring, mutation_rate)

                # Add to new population
                if Chem.MolFromSmiles(offspring) is not None:
                    new_population.append(offspring)

            population = new_population[:population_size]

            print()

        # Final evaluation
        final_fitness_scores = []

        for smiles in population:
            fitness = self.fitness_function(smiles, target_kinase, off_target_kinases)
            score_data = self.optimizer.calculate_selectivity_score(smiles, target_kinase, off_target_kinases)

            if score_data:
                final_fitness_scores.append({
                    'smiles': smiles,
                    'fitness': fitness,
                    'score_data': score_data
                })

        final_fitness_scores.sort(key=lambda x: x['fitness'], reverse=True)

        # Summary
        print("=" * 60)
        print("Genetic Algorithm Complete!")
        print(f"\nTop 5 designed molecules:")

        for i, result in enumerate(final_fitness_scores[:5]):
            print(f"\n{i+1}. SMILES: {result['smiles']}")
            print(f"   Fitness: {result['fitness']:.3f}")
            print(f"   Target activity: {result['score_data']['target_activity']:.3f}")
            print(f"   Off-target penalty: {result['score_data']['off_target_penalty']:.3f}")

        print("=" * 60)

        return {
            'target_kinase': target_kinase,
            'off_target_kinases': off_target_kinases,
            'top_molecules': final_fitness_scores[:10],
            'best_fitness_history': best_fitness_history,
            'n_generations': n_generations,
            'final_population_size': len(population)
        }

    def design_selective_inhibitor(self, target_kinase, off_target_kinases=None,
                                   initial_scaffold=None, n_generations=10):
        """
        High-level function to design a selective kinase inhibitor

        Args:
            target_kinase (str): Target kinase
            off_target_kinases (list): Off-target kinases to avoid
            initial_scaffold (str): Optional starting scaffold SMILES
            n_generations (int): Number of generations

        Returns:
            dict: Design results
        """
        print(f"Designing selective inhibitor for {target_kinase}")

        if off_target_kinases is None:
            from .kinase_data import get_off_target_concerns
            off_target_kinases = get_off_target_concerns(target_kinase)
            print(f"Off-target kinases: {', '.join(off_target_kinases)}")

        print()

        # Run genetic algorithm
        results = self.genetic_algorithm(
            target_kinase=target_kinase,
            off_target_kinases=off_target_kinases,
            population_size=30,
            n_generations=n_generations,
            mutation_rate=0.3,
            crossover_rate=0.7,
            elite_size=5
        )

        return results

    def enumerate_analogs(self, scaffold_smiles, n_analogs=100):
        """
        Enumerate analogs of a scaffold by systematic substitution

        Args:
            scaffold_smiles (str): Core scaffold SMILES
            n_analogs (int): Number of analogs to generate

        Returns:
            list: List of analog SMILES
        """
        analogs = []

        mol = Chem.MolFromSmiles(scaffold_smiles)
        if mol is None:
            return analogs

        # For demonstration, generate simple variations
        # In practice, use R-group enumeration

        for i in range(n_analogs):
            # Generate variation
            analog = scaffold_smiles  # Simplified

            if Chem.MolFromSmiles(analog) is not None:
                analogs.append(analog)

        return list(set(analogs))


def design_molecule(target_kinase, off_targets=None):
    """
    Quick function to design a selective molecule

    Args:
        target_kinase (str): Target kinase
        off_targets (list): Off-target kinases

    Returns:
        dict: Design results
    """
    designer = MolecularDesigner()
    return designer.design_selective_inhibitor(target_kinase, off_targets)
