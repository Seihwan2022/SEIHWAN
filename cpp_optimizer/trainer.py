"""
Training Pipeline for CPP Optimization System

This module provides end-to-end training functionality for both the
prediction model and the RL agent.
"""

import numpy as np
import os
from typing import Optional, Dict
import json

from .feature_extractor import CPPFeatureExtractor
from .prediction_model import CPPPredictionModel
from .rl_environment import CPPEnvironment
from .rl_agent import CPPAgent
from .data_loader import CPPDataset, create_synthetic_dataset, load_known_cpp_sequences, augment_dataset


class CPPTrainer:
    """
    End-to-end trainer for CPP optimization system
    """

    def __init__(self, model_dir: str = "models"):
        """
        Initialize trainer

        Args:
            model_dir: Directory to save/load models
        """
        self.model_dir = model_dir
        os.makedirs(model_dir, exist_ok=True)

        self.feature_extractor = CPPFeatureExtractor()
        self.prediction_model = None
        self.rl_agent = None
        self.rl_env = None

    def prepare_dataset(
        self,
        n_synthetic: int = 1000,
        augment_factor: int = 3,
        random_seed: int = 42
    ) -> Dict[str, CPPDataset]:
        """
        Prepare complete dataset for training

        Args:
            n_synthetic: Number of synthetic samples
            augment_factor: Augmentation factor
            random_seed: Random seed

        Returns:
            Dictionary with train/val/test datasets
        """
        print("Creating synthetic dataset...")
        synthetic_dataset = create_synthetic_dataset(
            n_samples=n_synthetic,
            random_seed=random_seed
        )

        print("Loading known CPP sequences...")
        known_dataset = load_known_cpp_sequences()

        # Combine datasets
        combined_dataset = CPPDataset()
        combined_dataset.sequences = synthetic_dataset.sequences + known_dataset.sequences
        combined_dataset.labels = list(synthetic_dataset.labels) + list(known_dataset.labels)
        combined_dataset.metadata = synthetic_dataset.metadata + known_dataset.metadata

        print(f"Combined dataset size: {len(combined_dataset)}")

        # Augment dataset
        print("Augmenting dataset...")
        augmented_dataset = augment_dataset(combined_dataset, augment_factor)
        print(f"Augmented dataset size: {len(augmented_dataset)}")

        # Split dataset
        print("Splitting dataset...")
        train_dataset, val_dataset, test_dataset = augmented_dataset.split_train_val_test(
            train_ratio=0.7,
            val_ratio=0.15,
            test_ratio=0.15,
            shuffle=True,
            random_seed=random_seed
        )

        print(f"Train: {len(train_dataset)}, Val: {len(val_dataset)}, Test: {len(test_dataset)}")

        return {
            'train': train_dataset,
            'val': val_dataset,
            'test': test_dataset
        }

    def train_prediction_model(
        self,
        train_dataset: CPPDataset,
        val_dataset: CPPDataset,
        epochs: int = 100,
        batch_size: int = 32,
        learning_rate: float = 0.001
    ) -> CPPPredictionModel:
        """
        Train penetration efficiency prediction model

        Args:
            train_dataset: Training dataset
            val_dataset: Validation dataset
            epochs: Number of training epochs
            batch_size: Batch size
            learning_rate: Learning rate

        Returns:
            Trained prediction model
        """
        print("\n" + "="*50)
        print("Training Prediction Model")
        print("="*50)

        # Extract features
        print("Extracting features from training data...")
        x_train = self.feature_extractor.batch_extract_features(train_dataset.sequences)
        y_train = np.array(train_dataset.labels).reshape(-1, 1)

        print("Extracting features from validation data...")
        x_val = self.feature_extractor.batch_extract_features(val_dataset.sequences)
        y_val = np.array(val_dataset.labels).reshape(-1, 1)

        print(f"Training features shape: {x_train.shape}")
        print(f"Training labels shape: {y_train.shape}")

        # Initialize model
        self.prediction_model = CPPPredictionModel(
            input_dim=x_train.shape[1],
            hidden_dims=[128, 64, 32],
            learning_rate=learning_rate
        )

        # Train model
        print("\nTraining...")
        self.prediction_model.fit(
            x_train, y_train,
            x_val, y_val,
            epochs=epochs,
            batch_size=batch_size,
            verbose=True
        )

        # Save model
        model_path = os.path.join(self.model_dir, "prediction_model.json")
        self.prediction_model.save(model_path)
        print(f"\nModel saved to {model_path}")

        return self.prediction_model

    def evaluate_prediction_model(
        self,
        test_dataset: CPPDataset
    ) -> Dict[str, float]:
        """
        Evaluate prediction model on test set

        Args:
            test_dataset: Test dataset

        Returns:
            Dictionary with evaluation metrics
        """
        if self.prediction_model is None:
            raise ValueError("Prediction model not trained yet")

        print("\n" + "="*50)
        print("Evaluating Prediction Model")
        print("="*50)

        # Extract features
        x_test = self.feature_extractor.batch_extract_features(test_dataset.sequences)
        y_test = np.array(test_dataset.labels).reshape(-1, 1)

        # Predict
        y_pred = self.prediction_model.predict(x_test)

        # Calculate metrics
        mse = np.mean((y_test - y_pred) ** 2)
        mae = np.mean(np.abs(y_test - y_pred))
        rmse = np.sqrt(mse)

        # R-squared
        ss_res = np.sum((y_test - y_pred) ** 2)
        ss_tot = np.sum((y_test - np.mean(y_test)) ** 2)
        r2 = 1 - (ss_res / ss_tot)

        metrics = {
            'mse': float(mse),
            'mae': float(mae),
            'rmse': float(rmse),
            'r2': float(r2)
        }

        print(f"MSE: {mse:.4f}")
        print(f"MAE: {mae:.4f}")
        print(f"RMSE: {rmse:.4f}")
        print(f"R²: {r2:.4f}")

        return metrics

    def train_rl_agent(
        self,
        n_episodes: int = 1000,
        max_steps: int = 50,
        learning_rate: float = 0.001
    ) -> CPPAgent:
        """
        Train RL agent for sequence optimization

        Args:
            n_episodes: Number of training episodes
            max_steps: Maximum steps per episode
            learning_rate: Learning rate

        Returns:
            Trained RL agent
        """
        if self.prediction_model is None:
            raise ValueError("Must train prediction model first")

        print("\n" + "="*50)
        print("Training RL Agent")
        print("="*50)

        # Initialize environment
        self.rl_env = CPPEnvironment(
            prediction_model=self.prediction_model,
            max_length=30,
            min_length=5
        )

        # Initialize agent
        state_dim = self.rl_env.get_state().shape[0]
        action_dim = self.rl_env.get_action_space_size()

        self.rl_agent = CPPAgent(
            state_dim=state_dim,
            action_dim=action_dim,
            hidden_dims=[128, 64],
            learning_rate=learning_rate
        )

        # Train agent
        print(f"\nTraining for {n_episodes} episodes...")
        self.rl_agent.train(
            self.rl_env,
            n_episodes=n_episodes,
            max_steps=max_steps,
            verbose=True
        )

        # Save agent
        agent_path = os.path.join(self.model_dir, "rl_agent.json")
        self.rl_agent.save(agent_path)
        print(f"\nAgent saved to {agent_path}")

        return self.rl_agent

    def optimize_sequence(
        self,
        initial_sequence: str,
        n_iterations: int = 100
    ) -> Dict:
        """
        Optimize a specific sequence using trained RL agent

        Args:
            initial_sequence: Starting sequence
            n_iterations: Number of optimization iterations

        Returns:
            Dictionary with optimization results
        """
        if self.rl_agent is None or self.rl_env is None:
            raise ValueError("Must train RL agent first")

        print("\n" + "="*50)
        print("Optimizing Sequence")
        print("="*50)

        # Initial evaluation
        initial_score = self.rl_env._evaluate_sequence(initial_sequence)
        print(f"Initial sequence: {initial_sequence}")
        print(f"Initial score: {initial_score:.4f}")

        # Optimize
        optimized_sequence, optimized_score = self.rl_agent.optimize_sequence(
            self.rl_env,
            initial_sequence,
            n_iterations
        )

        print(f"\nOptimized sequence: {optimized_sequence}")
        print(f"Optimized score: {optimized_score:.4f}")
        print(f"Improvement: {optimized_score - initial_score:.4f}")

        return {
            'initial_sequence': initial_sequence,
            'initial_score': float(initial_score),
            'optimized_sequence': optimized_sequence,
            'optimized_score': float(optimized_score),
            'improvement': float(optimized_score - initial_score)
        }

    def load_models(self):
        """Load trained models from disk"""
        # Load prediction model
        model_path = os.path.join(self.model_dir, "prediction_model.json")
        if os.path.exists(model_path):
            self.prediction_model = CPPPredictionModel()
            self.prediction_model.load(model_path)
            print(f"Loaded prediction model from {model_path}")

            # Initialize environment
            self.rl_env = CPPEnvironment(
                prediction_model=self.prediction_model,
                max_length=30,
                min_length=5
            )

        # Load RL agent
        agent_path = os.path.join(self.model_dir, "rl_agent.json")
        if os.path.exists(agent_path):
            self.rl_agent = CPPAgent()
            self.rl_agent.load(agent_path)
            print(f"Loaded RL agent from {agent_path}")

    def full_training_pipeline(
        self,
        n_synthetic: int = 1000,
        prediction_epochs: int = 100,
        rl_episodes: int = 1000
    ) -> Dict:
        """
        Run complete training pipeline

        Args:
            n_synthetic: Number of synthetic samples
            prediction_epochs: Epochs for prediction model
            rl_episodes: Episodes for RL agent

        Returns:
            Dictionary with training results
        """
        print("="*70)
        print("CPP OPTIMIZATION SYSTEM - FULL TRAINING PIPELINE")
        print("="*70)

        # Prepare dataset
        datasets = self.prepare_dataset(n_synthetic=n_synthetic)

        # Train prediction model
        self.train_prediction_model(
            datasets['train'],
            datasets['val'],
            epochs=prediction_epochs
        )

        # Evaluate prediction model
        test_metrics = self.evaluate_prediction_model(datasets['test'])

        # Train RL agent
        self.train_rl_agent(n_episodes=rl_episodes)

        # Test optimization on some sequences
        print("\n" + "="*50)
        print("Testing Sequence Optimization")
        print("="*50)

        test_sequences = [
            'KKKKKKK',
            'RRRRRRRR',
            'AAAAAA',
            'RWRWRWRW'
        ]

        optimization_results = []
        for seq in test_sequences:
            result = self.optimize_sequence(seq, n_iterations=50)
            optimization_results.append(result)

        results = {
            'test_metrics': test_metrics,
            'optimization_examples': optimization_results
        }

        # Save results
        results_path = os.path.join(self.model_dir, "training_results.json")
        with open(results_path, 'w') as f:
            json.dump(results, f, indent=2)

        print(f"\nTraining results saved to {results_path}")
        print("\n" + "="*70)
        print("TRAINING COMPLETE!")
        print("="*70)

        return results
