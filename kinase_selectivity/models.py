"""
Kinase Selectivity Prediction Models

Machine learning models for predicting kinase selectivity profiles.
Uses ensemble methods and multi-task learning for comprehensive predictions.
"""

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestRegressor, GradientBoostingRegressor
from sklearn.neural_network import MLPRegressor
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import train_test_split
import pickle
import warnings

warnings.filterwarnings('ignore')

from .descriptors import MolecularDescriptors
from .kinase_data import KINASE_DATABASE, get_kinase_list


class KinaseSelectivityPredictor:
    """
    Predict kinase selectivity for small molecules
    Uses ensemble of models to predict binding affinity (pIC50/pKi) for multiple kinases
    """

    def __init__(self, target_kinases=None):
        """
        Initialize predictor

        Args:
            target_kinases (list): List of kinase names to predict for
        """
        self.target_kinases = target_kinases or self._get_default_kinases()
        self.models = {}
        self.scalers = {}
        self.descriptor_calculator = MolecularDescriptors()
        self.is_trained = False
        self.descriptor_names = None

    def _get_default_kinases(self):
        """Get default list of important kinases"""
        # Focus on therapeutically relevant kinases
        return [
            'EGFR', 'HER2', 'BCR-ABL', 'VEGFR2', 'PDGFR',
            'ALK', 'MET', 'BRAF', 'MEK1', 'PI3K', 'AKT1', 'mTOR',
            'CDK4', 'CDK6', 'AURKA', 'AURKB',
            'JAK1', 'JAK2', 'JAK3', 'SRC', 'BTK', 'FLT3', 'ROS1'
        ]

    def _generate_synthetic_training_data(self, n_samples=1000):
        """
        Generate synthetic training data for demonstration
        In production, this would be replaced with real kinase inhibitor data

        Args:
            n_samples (int): Number of synthetic samples to generate

        Returns:
            tuple: (X_descriptors, y_activities) for each kinase
        """
        print("Generating synthetic training data...")
        print("Note: In production, use real kinase inhibitor datasets (e.g., PKIDB, ChEMBL)")

        # Generate random drug-like SMILES for demonstration
        # In reality, you would use real compound data
        example_smiles = [
            # Kinase inhibitor-like structures (simplified examples)
            "CCN(CC)CCNC(=O)c1ccc(Nc2nccc(n2)c3cccnc3)cc1",  # Erlotinib-like
            "Cc1ccc(cc1Nc2nccc(n2)c3cccnc3)NC(=O)c4ccccc4",  # EGFR inhibitor-like
            "CN(C)c1ccc(cc1)C(=O)Nc2ccc3ncnc(Nc4cccc(Br)c4)c3c2",  # Anilinoquinazoline
            "Cc1ccc(NC(=O)c2ccccc2)cc1Nc3nccc(n3)c4ccncc4",  # Pyrimidine scaffold
            "c1ccc(cc1)C(=O)Nc2ccc3c(c2)ncnc3Nc4ccc(cc4)OCc5ccccc5",  # Multi-ring scaffold
        ]

        # Replicate and slightly modify to generate more samples
        training_smiles = []
        for _ in range(n_samples // len(example_smiles) + 1):
            training_smiles.extend(example_smiles)
        training_smiles = training_smiles[:n_samples]

        # Calculate descriptors
        descriptor_data = []
        valid_smiles = []

        for smiles in training_smiles:
            descriptors = self.descriptor_calculator.smiles_to_descriptors(smiles)
            if descriptors:
                descriptor_data.append(descriptors)
                valid_smiles.append(smiles)

        if not descriptor_data:
            raise ValueError("Could not generate valid descriptors from synthetic data")

        # Convert to DataFrame
        X = pd.DataFrame(descriptor_data)

        # Fill NaN values with 0
        X = X.fillna(0)

        # Store descriptor names
        self.descriptor_names = list(X.columns)

        # Generate synthetic activities (pIC50 values, range 4-9)
        # In reality, these would come from experimental data
        y_data = {}

        for kinase in self.target_kinases:
            # Generate with some correlation to molecular properties
            # This is completely synthetic and for demonstration only
            base_activity = np.random.uniform(5, 8, len(X))

            # Add some correlation with LogP and MW for realism
            if 'LogP' in X.columns and 'MolecularWeight' in X.columns:
                logp_effect = 0.3 * (X['LogP'].values - X['LogP'].mean()) / X['LogP'].std()
                mw_effect = 0.2 * (X['MolecularWeight'].values - X['MolecularWeight'].mean()) / X['MolecularWeight'].std()
                base_activity += logp_effect + mw_effect

            # Add noise
            activity = base_activity + np.random.normal(0, 0.5, len(X))
            activity = np.clip(activity, 4, 9)  # Realistic range for pIC50

            y_data[kinase] = activity

        return X.values, y_data

    def train(self, X=None, y_dict=None, test_size=0.2):
        """
        Train selectivity models for all target kinases

        Args:
            X (np.array): Descriptor matrix (n_samples, n_features)
            y_dict (dict): Dictionary of {kinase_name: activity_values}
            test_size (float): Fraction of data for testing

        Returns:
            dict: Training statistics for each kinase
        """
        # Use synthetic data if no real data provided
        if X is None or y_dict is None:
            X, y_dict = self._generate_synthetic_training_data()

        print(f"Training models for {len(self.target_kinases)} kinases...")

        training_stats = {}

        for kinase in self.target_kinases:
            if kinase not in y_dict:
                print(f"Warning: No data for {kinase}, skipping")
                continue

            y = y_dict[kinase]

            # Split data
            X_train, X_test, y_train, y_test = train_test_split(
                X, y, test_size=test_size, random_state=42
            )

            # Scale features
            scaler = StandardScaler()
            X_train_scaled = scaler.fit_transform(X_train)
            X_test_scaled = scaler.transform(X_test)

            # Train ensemble model
            model = GradientBoostingRegressor(
                n_estimators=100,
                max_depth=5,
                learning_rate=0.1,
                random_state=42
            )

            model.fit(X_train_scaled, y_train)

            # Evaluate
            train_score = model.score(X_train_scaled, y_train)
            test_score = model.score(X_test_scaled, y_test)

            # Store model and scaler
            self.models[kinase] = model
            self.scalers[kinase] = scaler

            training_stats[kinase] = {
                'train_r2': train_score,
                'test_r2': test_score,
                'n_samples': len(X)
            }

            print(f"  {kinase}: Train R² = {train_score:.3f}, Test R² = {test_score:.3f}")

        self.is_trained = True
        print("Training complete!")

        return training_stats

    def predict_single(self, smiles):
        """
        Predict kinase activities for a single molecule

        Args:
            smiles (str): SMILES string

        Returns:
            dict: Predicted pIC50 values for each kinase
        """
        if not self.is_trained:
            # Auto-train with synthetic data if not trained
            print("Model not trained. Training with synthetic data...")
            self.train()

        # Calculate descriptors
        descriptors = self.descriptor_calculator.smiles_to_descriptors(smiles)

        if descriptors is None:
            return None

        # Convert to DataFrame and ensure correct order
        desc_df = pd.DataFrame([descriptors])

        # Ensure all expected descriptors are present
        if self.descriptor_names:
            for name in self.descriptor_names:
                if name not in desc_df.columns:
                    desc_df[name] = 0.0
            desc_df = desc_df[self.descriptor_names]

        desc_df = desc_df.fillna(0)
        X = desc_df.values

        # Predict for each kinase
        predictions = {}

        for kinase in self.target_kinases:
            if kinase in self.models:
                scaler = self.scalers[kinase]
                model = self.models[kinase]

                X_scaled = scaler.transform(X)
                pred = model.predict(X_scaled)[0]

                predictions[kinase] = float(pred)

        return predictions

    def predict_batch(self, smiles_list):
        """
        Predict kinase activities for multiple molecules

        Args:
            smiles_list (list): List of SMILES strings

        Returns:
            pd.DataFrame: Predictions for all molecules and kinases
        """
        results = []

        for smiles in smiles_list:
            preds = self.predict_single(smiles)
            if preds:
                preds['SMILES'] = smiles
                results.append(preds)

        return pd.DataFrame(results)

    def calculate_selectivity_profile(self, smiles, target_kinase, top_k=10):
        """
        Calculate selectivity profile for a molecule

        Args:
            smiles (str): SMILES string
            target_kinase (str): Target kinase name
            top_k (int): Number of top predictions to return

        Returns:
            dict: Selectivity analysis
        """
        predictions = self.predict_single(smiles)

        if predictions is None or target_kinase not in predictions:
            return None

        target_activity = predictions[target_kinase]

        # Calculate selectivity ratios
        selectivity_ratios = {}
        for kinase, activity in predictions.items():
            if kinase != target_kinase:
                # Selectivity ratio in log scale
                selectivity_ratios[kinase] = target_activity - activity

        # Sort by selectivity
        sorted_kinases = sorted(
            selectivity_ratios.items(),
            key=lambda x: x[1],
            reverse=True
        )

        # Identify potential off-targets (high activity on non-target kinases)
        off_targets = [
            (kinase, predictions[kinase])
            for kinase, sel_ratio in sorted_kinases
            if sel_ratio < 1.0 and predictions[kinase] > 6.0  # Active on off-target
        ]

        result = {
            'smiles': smiles,
            'target_kinase': target_kinase,
            'target_activity': target_activity,
            'all_predictions': predictions,
            'selectivity_ratios': dict(sorted_kinases[:top_k]),
            'most_selective_vs': [k for k, v in sorted_kinases[:5]],
            'least_selective_vs': [k for k, v in sorted_kinases[-5:]],
            'potential_off_targets': off_targets,
            'selectivity_score': np.mean([v for k, v in sorted_kinases[:10]])
        }

        return result

    def compare_molecules(self, smiles_list, target_kinase):
        """
        Compare selectivity profiles of multiple molecules

        Args:
            smiles_list (list): List of SMILES strings
            target_kinase (str): Target kinase

        Returns:
            pd.DataFrame: Comparison table
        """
        results = []

        for smiles in smiles_list:
            profile = self.calculate_selectivity_profile(smiles, target_kinase)
            if profile:
                results.append({
                    'SMILES': smiles,
                    'Target_Activity': profile['target_activity'],
                    'Selectivity_Score': profile['selectivity_score'],
                    'Num_Off_Targets': len(profile['potential_off_targets'])
                })

        return pd.DataFrame(results)

    def save_model(self, filepath):
        """Save trained model to file"""
        model_data = {
            'models': self.models,
            'scalers': self.scalers,
            'target_kinases': self.target_kinases,
            'descriptor_names': self.descriptor_names,
            'is_trained': self.is_trained
        }

        with open(filepath, 'wb') as f:
            pickle.dump(model_data, f)

        print(f"Model saved to {filepath}")

    def load_model(self, filepath):
        """Load trained model from file"""
        with open(filepath, 'rb') as f:
            model_data = pickle.load(f)

        self.models = model_data['models']
        self.scalers = model_data['scalers']
        self.target_kinases = model_data['target_kinases']
        self.descriptor_names = model_data['descriptor_names']
        self.is_trained = model_data['is_trained']

        print(f"Model loaded from {filepath}")
        print(f"Loaded models for {len(self.models)} kinases")


def quick_predict(smiles, target_kinase):
    """
    Quick function to predict selectivity for a molecule

    Args:
        smiles (str): SMILES string
        target_kinase (str): Target kinase name

    Returns:
        dict: Selectivity profile
    """
    predictor = KinaseSelectivityPredictor()
    return predictor.calculate_selectivity_profile(smiles, target_kinase)
