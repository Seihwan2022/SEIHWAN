"""
Lead Optimizer - Main Workflow Integration
Integrates all modules for automated lead optimization
"""

from typing import List, Dict, Optional, Callable
import time
from tqdm import tqdm

from .molecule_generator import MoleculeGenerator
from .admet_predictor import ADMETPredictor
from .synthetic_accessibility import SyntheticAccessibilityScorer
from .activity_predictor import ActivityPredictor
from .optimization_engine import OptimizationEngine, OptimizationObjective, MoleculeCandidate


class LeadOptimizer:
    """
    Main lead optimization workflow that integrates all components
    """

    def __init__(self, config: Optional[Dict] = None):
        """
        Initialize Lead Optimizer

        Args:
            config: Configuration dictionary
        """
        self.config = config or {}

        # Initialize all modules
        self.mol_generator = MoleculeGenerator(seed=self.config.get('seed', 42))
        self.admet_predictor = ADMETPredictor()
        self.sa_scorer = SyntheticAccessibilityScorer()
        self.activity_predictor = ActivityPredictor()

        # Optimization parameters
        self.population_size = self.config.get('population_size', 50)
        self.n_generations = self.config.get('n_generations', 10)
        self.n_neighbors = self.config.get('n_neighbors', 5)

        # Reference compounds for activity prediction
        self.reference_compounds = self.config.get('reference_compounds', [])

        # Optimization engine (initialized during run)
        self.optimization_engine = None

        # Results storage
        self.results = {}
        self.iteration_history = []

    def setup_objectives(self, custom_objectives: Optional[List[OptimizationObjective]] = None) -> List[OptimizationObjective]:
        """
        Setup optimization objectives

        Args:
            custom_objectives: Optional custom objectives

        Returns:
            List of optimization objectives
        """
        if custom_objectives:
            return custom_objectives

        # Default objectives
        objectives = [
            OptimizationObjective(
                name='activity',
                score_function=self._score_activity,
                weight=3.0,
                maximize=True
            ),
            OptimizationObjective(
                name='admet',
                score_function=self._score_admet,
                weight=2.0,
                maximize=True
            ),
            OptimizationObjective(
                name='synthetic_accessibility',
                score_function=self._score_synthetic_accessibility,
                weight=1.5,
                maximize=True
            ),
            OptimizationObjective(
                name='drug_likeness',
                score_function=self._score_drug_likeness,
                weight=1.0,
                maximize=True
            )
        ]

        return objectives

    def _score_activity(self, smiles: str) -> float:
        """
        Score molecule for biological activity

        Args:
            smiles: SMILES string

        Returns:
            Activity score (0-100)
        """
        try:
            # Use comprehensive activity prediction
            result = self.activity_predictor.comprehensive_activity_prediction(
                smiles, self.reference_compounds
            )

            return result.get('overall_activity_score', 50.0)
        except:
            return 50.0

    def _score_admet(self, smiles: str) -> float:
        """
        Score molecule for ADMET properties

        Args:
            smiles: SMILES string

        Returns:
            ADMET score (0-100)
        """
        try:
            result = self.admet_predictor.predict_all(smiles)
            return result.get('overall_score', 50.0)
        except:
            return 50.0

    def _score_synthetic_accessibility(self, smiles: str) -> float:
        """
        Score molecule for synthetic accessibility

        Args:
            smiles: SMILES string

        Returns:
            SA score (0-100, inverted so higher is better)
        """
        try:
            sa_score = self.sa_scorer.calculate_sa_score(smiles)
            # Invert score (1-10 -> 100-0)
            inverted_score = (10 - sa_score) * 10
            return max(0, min(100, inverted_score))
        except:
            return 50.0

    def _score_drug_likeness(self, smiles: str) -> float:
        """
        Score molecule for drug-likeness

        Args:
            smiles: SMILES string

        Returns:
            Drug-likeness score (0-100)
        """
        try:
            qed = self.activity_predictor.calculate_qed_score(smiles)
            return qed * 100
        except:
            return 50.0

    def optimize(self, seed_molecules: List[str],
                objectives: Optional[List[OptimizationObjective]] = None,
                progress_callback: Optional[Callable] = None) -> Dict:
        """
        Run the optimization workflow

        Args:
            seed_molecules: Starting molecules (SMILES)
            objectives: Optional custom objectives
            progress_callback: Optional callback for progress updates

        Returns:
            Dictionary with optimization results
        """
        print("Starting Lead Optimization Workflow...")
        print(f"Seed molecules: {len(seed_molecules)}")
        print(f"Generations: {self.n_generations}")
        print(f"Population size: {self.population_size}")

        # Setup objectives
        objectives = self.setup_objectives(objectives)

        # Initialize optimization engine
        self.optimization_engine = OptimizationEngine(
            objectives=objectives,
            population_size=self.population_size
        )

        # Initialize population
        print("\nInitializing population...")
        initial_candidates = []

        for smiles in tqdm(seed_molecules, desc="Evaluating seed molecules"):
            candidate = self.optimization_engine.evaluate_molecule(smiles, generation=0)
            initial_candidates.append(candidate)

        self.optimization_engine.population = initial_candidates
        self.optimization_engine.save_generation_history()

        # Run optimization iterations
        print(f"\nRunning optimization for {self.n_generations} generations...")

        for generation in range(1, self.n_generations + 1):
            print(f"\n--- Generation {generation}/{self.n_generations} ---")

            # Generate new candidates
            new_candidates = self._generate_new_candidates(generation)

            # Evaluate new candidates
            evaluated_candidates = []
            for smiles, parent_smiles in tqdm(new_candidates, desc=f"Evaluating gen {generation}"):
                candidate = self.optimization_engine.evaluate_molecule(
                    smiles, generation, parent_smiles
                )
                evaluated_candidates.append(candidate)

            # Update population
            self.optimization_engine.update_population(evaluated_candidates)
            self.optimization_engine.save_generation_history()

            # Get statistics
            stats = self.optimization_engine.get_statistics()
            print(f"Best score: {stats['best_score']:.2f}")
            print(f"Mean score: {stats['mean_score']:.2f}")

            # Store iteration history
            self.iteration_history.append({
                'generation': generation,
                'statistics': stats,
                'top_molecules': self.optimization_engine.get_top_molecules(5)
            })

            # Progress callback
            if progress_callback:
                progress_callback(generation, stats)

        # Generate final results
        print("\nOptimization complete! Generating results...")
        self.results = self._generate_results()

        return self.results

    def _generate_new_candidates(self, generation: int) -> List[tuple]:
        """
        Generate new candidate molecules for the next generation

        Args:
            generation: Current generation number

        Returns:
            List of (smiles, parent_smiles) tuples
        """
        new_candidates = []

        # Select parents from current population
        n_parents = min(20, len(self.optimization_engine.population))
        parents = self.optimization_engine.select_parents(n_parents)

        # Generate neighbors for each parent
        for parent in parents:
            try:
                neighbors = self.mol_generator.generate_neighbors(
                    parent.smiles,
                    n_neighbors=self.n_neighbors
                )

                for neighbor_smiles in neighbors:
                    if self.mol_generator.is_valid_molecule(
                        self.mol_generator.smiles_to_mol(neighbor_smiles)
                    ):
                        new_candidates.append((neighbor_smiles, parent.smiles))

            except Exception as e:
                continue

        # Add some random exploration (fragment recombination)
        if generation % 3 == 0:  # Every 3 generations
            try:
                parent_smiles = [p.smiles for p in parents[:10]]
                recombined = self.mol_generator.fragment_and_recombine(parent_smiles)

                for smiles in recombined[:10]:
                    new_candidates.append((smiles, None))
            except:
                pass

        return new_candidates

    def _generate_results(self) -> Dict:
        """
        Generate comprehensive results

        Returns:
            Dictionary with all results
        """
        # Get basic optimization results
        opt_results = self.optimization_engine.export_results()

        # Add detailed analysis for top molecules
        top_molecules = self.optimization_engine.get_top_molecules(20)

        detailed_molecules = []
        for candidate in top_molecules:
            smiles = candidate.smiles

            # Get detailed predictions
            activity = self.activity_predictor.comprehensive_activity_prediction(
                smiles, self.reference_compounds
            )
            admet = self.admet_predictor.predict_all(smiles)
            sa_analysis = self.sa_scorer.calculate_retrosynthetic_score(smiles)
            mol_props = self.mol_generator.calculate_molecular_properties(smiles)

            detailed_molecules.append({
                'smiles': smiles,
                'overall_score': candidate.overall_score,
                'objective_scores': candidate.scores,
                'generation': candidate.generation,
                'parent_smiles': candidate.parent_smiles,
                'activity': activity,
                'admet': admet,
                'synthetic_accessibility': sa_analysis,
                'molecular_properties': mol_props
            })

        # Compile final results
        results = {
            'optimization_summary': opt_results,
            'top_molecules': detailed_molecules,
            'iteration_history': self.iteration_history,
            'configuration': {
                'population_size': self.population_size,
                'n_generations': self.n_generations,
                'n_neighbors': self.n_neighbors
            },
            'statistics': {
                'total_molecules_evaluated': len(self.optimization_engine.history),
                'unique_molecules': len(set(c.smiles for c in self.optimization_engine.history)),
                'generations_completed': self.n_generations
            }
        }

        return results

    def get_best_molecules(self, n: int = 10) -> List[Dict]:
        """
        Get the best N molecules with detailed information

        Args:
            n: Number of molecules to return

        Returns:
            List of molecule dictionaries
        """
        if not self.results:
            return []

        return self.results.get('top_molecules', [])[:n]

    def get_optimization_summary(self) -> str:
        """
        Get a human-readable summary of optimization results

        Returns:
            Summary string
        """
        if not self.results:
            return "No optimization results available"

        stats = self.results['statistics']
        top_mol = self.results['top_molecules'][0] if self.results['top_molecules'] else None

        summary = "=" * 60 + "\n"
        summary += "LEAD OPTIMIZATION SUMMARY\n"
        summary += "=" * 60 + "\n\n"

        summary += f"Generations: {stats['generations_completed']}\n"
        summary += f"Total molecules evaluated: {stats['total_molecules_evaluated']}\n"
        summary += f"Unique molecules: {stats['unique_molecules']}\n\n"

        if top_mol:
            summary += "BEST MOLECULE:\n"
            summary += f"SMILES: {top_mol['smiles']}\n"
            summary += f"Overall Score: {top_mol['overall_score']:.2f}/100\n\n"

            summary += "Objective Scores:\n"
            for obj_name, score in top_mol['objective_scores'].items():
                summary += f"  - {obj_name.replace('_', ' ').title()}: {score:.2f}/100\n"

            summary += f"\nMolecular Properties:\n"
            props = top_mol['molecular_properties']
            summary += f"  - Molecular Weight: {props.get('molecular_weight', 0):.2f}\n"
            summary += f"  - LogP: {props.get('logp', 0):.2f}\n"
            summary += f"  - HBD: {props.get('hbd', 0)}\n"
            summary += f"  - HBA: {props.get('hba', 0)}\n"

            summary += f"\nADMET:\n"
            admet = top_mol['admet']
            if 'absorption' in admet:
                abs_data = admet['absorption']
                summary += f"  - Oral Bioavailability: {abs_data.get('oral_bioavailability', 'N/A')}\n"
            if 'toxicity' in admet:
                tox_data = admet['toxicity']
                summary += f"  - Toxicity Score: {tox_data.get('toxicity_score', 0):.2f}/100 (lower is better)\n"

            summary += f"\nSynthetic Accessibility:\n"
            sa = top_mol['synthetic_accessibility']
            summary += f"  - SA Score: {sa.get('sa_score', 0):.2f}/10\n"
            summary += f"  - Feasibility: {sa.get('feasibility', 'N/A')}\n"
            summary += f"  - Estimated Steps: {sa.get('estimated_steps', 0)}\n"

        summary += "\n" + "=" * 60 + "\n"

        return summary

    def export_to_file(self, filepath: str, format: str = 'json'):
        """
        Export results to file

        Args:
            filepath: Output file path
            format: Output format ('json', 'csv', 'txt')
        """
        import json
        import csv

        if format == 'json':
            with open(filepath, 'w') as f:
                json.dump(self.results, f, indent=2)

        elif format == 'csv':
            with open(filepath, 'w', newline='') as f:
                writer = csv.writer(f)

                # Header
                writer.writerow([
                    'SMILES', 'Overall Score', 'Activity', 'ADMET',
                    'Synthetic Accessibility', 'Drug Likeness', 'Generation'
                ])

                # Data
                for mol in self.results.get('top_molecules', []):
                    writer.writerow([
                        mol['smiles'],
                        mol['overall_score'],
                        mol['objective_scores'].get('activity', 0),
                        mol['objective_scores'].get('admet', 0),
                        mol['objective_scores'].get('synthetic_accessibility', 0),
                        mol['objective_scores'].get('drug_likeness', 0),
                        mol['generation']
                    ])

        elif format == 'txt':
            with open(filepath, 'w') as f:
                f.write(self.get_optimization_summary())
