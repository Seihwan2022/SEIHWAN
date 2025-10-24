"""
Target Validation Priority Prediction Model

This module implements machine learning models to predict clinical success
probability for drug targets and optimize target validation order.
"""

import numpy as np
import pandas as pd
from typing import Dict, List, Tuple, Any, Optional
from sklearn.ensemble import RandomForestClassifier, GradientBoostingClassifier
from sklearn.model_selection import cross_val_score, train_test_split
from sklearn.metrics import (
    accuracy_score, precision_score, recall_score, f1_score,
    roc_auc_score, classification_report
)
import pickle
import os
import json
from datetime import datetime

from models.feature_engineering import TargetFeatureExtractor, FeatureTransformer


class ClinicalSuccessPredictor:
    """
    Predicts clinical success probability for drug targets using ensemble ML models.

    Uses Random Forest and Gradient Boosting classifiers in an ensemble
    to predict the likelihood of clinical success for a given drug target.
    """

    def __init__(self,
                 n_estimators: int = 100,
                 max_depth: int = 10,
                 random_state: int = 42):
        """
        Initialize predictor with ensemble models.

        Args:
            n_estimators: Number of trees in each forest
            max_depth: Maximum depth of trees
            random_state: Random seed for reproducibility
        """
        self.n_estimators = n_estimators
        self.max_depth = max_depth
        self.random_state = random_state

        # Initialize models
        self.rf_model = RandomForestClassifier(
            n_estimators=n_estimators,
            max_depth=max_depth,
            random_state=random_state,
            n_jobs=-1
        )

        self.gb_model = GradientBoostingClassifier(
            n_estimators=n_estimators,
            max_depth=max_depth,
            random_state=random_state
        )

        # Feature extractor and transformer
        self.feature_extractor = TargetFeatureExtractor()
        self.feature_transformer = FeatureTransformer()

        # Model metadata
        self.is_trained = False
        self.training_date = None
        self.feature_importance = None
        self.model_performance = {}

    def train(self,
              X: np.ndarray,
              y: np.ndarray,
              validation_split: float = 0.2) -> Dict[str, float]:
        """
        Train ensemble models on target data.

        Args:
            X: Feature matrix (n_samples, n_features)
            y: Target labels (0: failure, 1: success)
            validation_split: Fraction of data for validation

        Returns:
            Dictionary of performance metrics
        """
        # Split data
        X_train, X_val, y_train, y_val = train_test_split(
            X, y, test_size=validation_split, random_state=self.random_state
        )

        # Fit feature transformer
        X_train_transformed = self.feature_transformer.fit_transform(X_train)
        X_val_transformed = self.feature_transformer.transform(X_val)

        # Train Random Forest
        print("Training Random Forest...")
        self.rf_model.fit(X_train_transformed, y_train)

        # Train Gradient Boosting
        print("Training Gradient Boosting...")
        self.gb_model.fit(X_train_transformed, y_train)

        # Evaluate models
        metrics = self._evaluate_models(
            X_val_transformed, y_val
        )

        # Calculate feature importance
        self.feature_importance = self._calculate_feature_importance()

        # Update metadata
        self.is_trained = True
        self.training_date = datetime.now().isoformat()
        self.model_performance = metrics

        return metrics

    def predict_probability(self, X: np.ndarray) -> np.ndarray:
        """
        Predict clinical success probability for targets.

        Args:
            X: Feature matrix

        Returns:
            Array of success probabilities (0-1)
        """
        if not self.is_trained:
            raise ValueError("Model must be trained before prediction")

        # Transform features
        X_transformed = self.feature_transformer.transform(X)

        # Get predictions from both models
        rf_proba = self.rf_model.predict_proba(X_transformed)[:, 1]
        gb_proba = self.gb_model.predict_proba(X_transformed)[:, 1]

        # Ensemble: weighted average
        ensemble_proba = 0.5 * rf_proba + 0.5 * gb_proba

        return ensemble_proba

    def predict_single_target(self, target_data: Dict[str, Any]) -> Dict[str, Any]:
        """
        Predict clinical success probability for a single target.

        Args:
            target_data: Dictionary containing target information

        Returns:
            Dictionary with prediction results
        """
        # Extract features
        features = self.feature_extractor.extract_features(target_data)
        features = features.reshape(1, -1)

        # Predict probability
        probability = self.predict_probability(features)[0]

        # Get feature importance for this prediction
        feature_names = self.feature_extractor.get_feature_names()

        return {
            'target_id': target_data.get('target_id', 'unknown'),
            'target_name': target_data.get('target_name', 'unknown'),
            'success_probability': float(probability),
            'confidence_level': self._calculate_confidence(probability),
            'risk_category': self._categorize_risk(probability),
            'recommendation': self._generate_recommendation(probability),
            'timestamp': datetime.now().isoformat()
        }

    def predict_batch(self, targets: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
        """
        Predict clinical success probability for multiple targets.

        Args:
            targets: List of target data dictionaries

        Returns:
            List of prediction results
        """
        # Extract features for all targets
        features = self.feature_extractor.extract_batch_features(targets)

        # Predict probabilities
        probabilities = self.predict_probability(features)

        # Create results
        results = []
        for i, target_data in enumerate(targets):
            prob = probabilities[i]
            results.append({
                'target_id': target_data.get('target_id', f'target_{i}'),
                'target_name': target_data.get('target_name', 'unknown'),
                'success_probability': float(prob),
                'confidence_level': self._calculate_confidence(prob),
                'risk_category': self._categorize_risk(prob),
                'recommendation': self._generate_recommendation(prob),
                'timestamp': datetime.now().isoformat()
            })

        return results

    def _evaluate_models(self, X_val: np.ndarray, y_val: np.ndarray) -> Dict[str, float]:
        """Evaluate ensemble models on validation set."""
        # Get predictions directly from models (not using predict_probability to avoid is_trained check)
        rf_proba = self.rf_model.predict_proba(X_val)[:, 1]
        gb_proba = self.gb_model.predict_proba(X_val)[:, 1]

        # Ensemble: weighted average
        y_pred_proba = 0.5 * rf_proba + 0.5 * gb_proba
        y_pred = (y_pred_proba >= 0.5).astype(int)

        # Calculate metrics
        metrics = {
            'accuracy': accuracy_score(y_val, y_pred),
            'precision': precision_score(y_val, y_pred, zero_division=0),
            'recall': recall_score(y_val, y_pred, zero_division=0),
            'f1_score': f1_score(y_val, y_pred, zero_division=0),
            'roc_auc': roc_auc_score(y_val, y_pred_proba)
        }

        return metrics

    def _calculate_feature_importance(self) -> Dict[str, float]:
        """Calculate feature importance from ensemble models."""
        rf_importance = self.rf_model.feature_importances_
        gb_importance = self.gb_model.feature_importances_

        # Average importance
        avg_importance = (rf_importance + gb_importance) / 2

        # Create dictionary
        feature_names = self.feature_extractor.get_feature_names()
        importance_dict = dict(zip(feature_names, avg_importance))

        return importance_dict

    def _calculate_confidence(self, probability: float) -> str:
        """Calculate confidence level based on probability."""
        if probability > 0.7 or probability < 0.3:
            return "high"
        elif probability > 0.6 or probability < 0.4:
            return "medium"
        else:
            return "low"

    def _categorize_risk(self, probability: float) -> str:
        """Categorize risk based on success probability."""
        if probability >= 0.7:
            return "low_risk"
        elif probability >= 0.5:
            return "medium_risk"
        elif probability >= 0.3:
            return "high_risk"
        else:
            return "very_high_risk"

    def _generate_recommendation(self, probability: float) -> str:
        """Generate recommendation based on success probability."""
        if probability >= 0.7:
            return "High priority - proceed with validation"
        elif probability >= 0.5:
            return "Medium priority - consider validation with additional data"
        elif probability >= 0.3:
            return "Low priority - requires significant additional evidence"
        else:
            return "Not recommended - high risk of failure"

    def save_model(self, filepath: str) -> None:
        """
        Save trained model to disk.

        Args:
            filepath: Path to save model
        """
        if not self.is_trained:
            raise ValueError("Cannot save untrained model")

        model_data = {
            'rf_model': self.rf_model,
            'gb_model': self.gb_model,
            'feature_transformer': self.feature_transformer,
            'feature_extractor': self.feature_extractor,
            'metadata': {
                'training_date': self.training_date,
                'n_estimators': self.n_estimators,
                'max_depth': self.max_depth,
                'performance': self.model_performance,
                'feature_importance': self.feature_importance
            }
        }

        os.makedirs(os.path.dirname(filepath), exist_ok=True)
        with open(filepath, 'wb') as f:
            pickle.dump(model_data, f)

        print(f"Model saved to {filepath}")

    def load_model(self, filepath: str) -> None:
        """
        Load trained model from disk.

        Args:
            filepath: Path to load model from
        """
        with open(filepath, 'rb') as f:
            model_data = pickle.load(f)

        self.rf_model = model_data['rf_model']
        self.gb_model = model_data['gb_model']
        self.feature_transformer = model_data['feature_transformer']
        self.feature_extractor = model_data['feature_extractor']

        metadata = model_data['metadata']
        self.training_date = metadata['training_date']
        self.n_estimators = metadata['n_estimators']
        self.max_depth = metadata['max_depth']
        self.model_performance = metadata['performance']
        self.feature_importance = metadata['feature_importance']

        self.is_trained = True
        print(f"Model loaded from {filepath}")

    def get_model_info(self) -> Dict[str, Any]:
        """Get information about the trained model."""
        return {
            'is_trained': self.is_trained,
            'training_date': self.training_date,
            'n_estimators': self.n_estimators,
            'max_depth': self.max_depth,
            'performance': self.model_performance,
            'feature_importance': self.feature_importance,
            'n_features': len(self.feature_extractor.get_feature_names())
        }


def train_model_from_data(data_filepath: str,
                          model_output_path: str) -> ClinicalSuccessPredictor:
    """
    Train model from JSON data file.

    Args:
        data_filepath: Path to training data JSON
        model_output_path: Path to save trained model

    Returns:
        Trained predictor
    """
    # Load training data
    with open(data_filepath, 'r') as f:
        data = json.load(f)

    # Extract features and labels
    extractor = TargetFeatureExtractor()
    X = extractor.extract_batch_features(data['targets'])
    y = np.array([target['clinical_success'] for target in data['targets']])

    # Train model
    predictor = ClinicalSuccessPredictor()
    metrics = predictor.train(X, y)

    print("Training completed!")
    print(f"Performance metrics: {metrics}")

    # Save model
    predictor.save_model(model_output_path)

    return predictor
