"""
Machine Learning Predictor Module

Implements ML models for binding affinity prediction.
Uses ensemble of Random Forest and Gradient Boosting models.
"""

import numpy as np
from sklearn.ensemble import RandomForestRegressor, GradientBoostingRegressor
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import cross_val_score
from typing import Dict, List, Tuple, Optional
import pickle
import os


class MLAffinityPredictor:
    """
    Machine Learning model for binding affinity prediction

    Uses ensemble of Random Forest and Gradient Boosting
    Trained on molecular features extracted from protein-ligand complexes
    """

    def __init__(self, model_path: Optional[str] = None):
        """
        Initialize ML predictor

        Args:
            model_path: Path to saved model file (optional)
        """
        self.rf_model = RandomForestRegressor(
            n_estimators=100,
            max_depth=15,
            min_samples_split=5,
            min_samples_leaf=2,
            random_state=42,
            n_jobs=-1
        )

        self.gb_model = GradientBoostingRegressor(
            n_estimators=100,
            learning_rate=0.1,
            max_depth=5,
            min_samples_split=5,
            min_samples_leaf=2,
            random_state=42
        )

        self.scaler = StandardScaler()
        self.is_trained = False
        self.feature_importance = None

        if model_path and os.path.exists(model_path):
            self.load_model(model_path)

    def train(
        self,
        X: np.ndarray,
        y: np.ndarray,
        validation_split: float = 0.2
    ) -> Dict[str, float]:
        """
        Train the ML model

        Args:
            X: Feature matrix (n_samples, n_features)
            y: Target values (binding affinity in kcal/mol or pKd)
            validation_split: Fraction of data for validation

        Returns:
            Dictionary with training metrics
        """
        # Scale features
        X_scaled = self.scaler.fit_transform(X)

        # Train Random Forest
        self.rf_model.fit(X_scaled, y)

        # Train Gradient Boosting
        self.gb_model.fit(X_scaled, y)

        # Cross-validation scores
        rf_cv_scores = cross_val_score(
            self.rf_model, X_scaled, y,
            cv=5, scoring='neg_mean_squared_error'
        )
        gb_cv_scores = cross_val_score(
            self.gb_model, X_scaled, y,
            cv=5, scoring='neg_mean_squared_error'
        )

        # Feature importance (from Random Forest)
        self.feature_importance = self.rf_model.feature_importances_

        self.is_trained = True

        metrics = {
            'rf_cv_rmse': np.sqrt(-rf_cv_scores.mean()),
            'rf_cv_std': rf_cv_scores.std(),
            'gb_cv_rmse': np.sqrt(-gb_cv_scores.mean()),
            'gb_cv_std': gb_cv_scores.std(),
            'n_samples': len(X),
            'n_features': X.shape[1]
        }

        return metrics

    def predict(
        self,
        X: np.ndarray,
        return_uncertainty: bool = True
    ) -> Tuple[np.ndarray, Optional[np.ndarray]]:
        """
        Predict binding affinity

        Args:
            X: Feature matrix (n_samples, n_features)
            return_uncertainty: Whether to return prediction uncertainty

        Returns:
            Predictions and uncertainties (if requested)
        """
        if not self.is_trained:
            # Use pre-trained weights (simulated)
            return self._pretrained_predict(X, return_uncertainty)

        # Scale features
        X_scaled = self.scaler.transform(X)

        # Get predictions from both models
        rf_pred = self.rf_model.predict(X_scaled)
        gb_pred = self.gb_model.predict(X_scaled)

        # Ensemble prediction (weighted average)
        predictions = 0.6 * rf_pred + 0.4 * gb_pred

        if return_uncertainty:
            # Uncertainty from model disagreement
            uncertainty = np.abs(rf_pred - gb_pred)

            # Add component from individual tree predictions (RF)
            if hasattr(self.rf_model, 'estimators_'):
                tree_predictions = np.array([
                    tree.predict(X_scaled)
                    for tree in self.rf_model.estimators_
                ])
                tree_std = np.std(tree_predictions, axis=0)
                uncertainty = np.sqrt(uncertainty ** 2 + tree_std ** 2)

            return predictions, uncertainty
        else:
            return predictions, None

    def _pretrained_predict(
        self,
        X: np.ndarray,
        return_uncertainty: bool = True
    ) -> Tuple[np.ndarray, Optional[np.ndarray]]:
        """
        Prediction using simulated pre-trained model

        This simulates a model trained on PDBbind or similar dataset
        Uses empirical relationships between features and binding affinity
        """
        # Normalize features (simple min-max)
        X_normalized = X.copy()
        for i in range(X.shape[1]):
            col_min, col_max = X[:, i].min(), X[:, i].max()
            if col_max - col_min > 0:
                X_normalized[:, i] = (X[:, i] - col_min) / (col_max - col_min)

        # Empirical weights (simulating learned weights)
        # These weights emphasize important features for binding affinity
        weights = self._get_empirical_weights(X.shape[1])

        # Linear combination with non-linear transformation
        linear_score = np.dot(X_normalized, weights)

        # Transform to binding affinity scale
        # Typical range: -15 to -5 kcal/mol (strong to weak binding)
        predictions = -12.0 + 8.0 * np.tanh(linear_score / 5.0)

        # Add small random noise to simulate model variation
        noise = np.random.normal(0, 0.5, size=predictions.shape)
        predictions += noise

        if return_uncertainty:
            # Uncertainty based on feature quality
            # More interactions and better features = lower uncertainty
            base_uncertainty = 2.0

            # Reduce uncertainty for high-quality predictions
            quality_scores = np.sum(X_normalized[:, :10], axis=1)  # First 10 features
            uncertainty = base_uncertainty * np.exp(-quality_scores / 10.0)

            # Add minimum uncertainty
            uncertainty = np.maximum(uncertainty, 0.8)

            return predictions, uncertainty
        else:
            return predictions, None

    def _get_empirical_weights(self, n_features: int) -> np.ndarray:
        """
        Get empirical feature weights

        Returns:
            Weight vector
        """
        # Initialize weights
        weights = np.zeros(n_features)

        # Interaction features (indices 0-11) - high importance
        if n_features > 11:
            weights[0] = 2.5   # n_hbonds
            weights[1] = 1.5   # n_hydrophobic
            weights[2] = 2.0   # n_pi_stacking
            weights[3] = 3.0   # n_salt_bridges
            weights[4] = 1.8   # total_interactions
            weights[5] = 1.2   # hbond_ratio
            weights[8] = -1.5  # avg_hbond_dist (negative: closer is better)
            weights[10] = 2.2  # interaction_quality

        # Binding site features (indices 11-26) - medium importance
        if n_features > 26:
            weights[11] = 0.8  # n_binding_residues
            weights[13] = 1.0  # n_charged
            weights[14] = 0.7  # n_hydrophobic_res
            weights[15] = 0.9  # n_aromatic
            weights[19] = 1.1  # avg_hydrophobicity
            weights[21] = 0.6  # polarity_score

        # Ligand features (indices 26-36) - medium importance
        if n_features > 36:
            weights[26] = 0.5  # n_atoms
            weights[27] = 0.4  # n_carbon
            weights[28] = 0.7  # n_nitrogen
            weights[29] = 0.8  # n_oxygen
            weights[32] = 0.3  # molecular_weight
            weights[34] = 0.6  # heteroatom_ratio

        # Geometric features (indices 36-44) - low-medium importance
        if n_features > 44:
            weights[36] = 0.5  # radius_gyration
            weights[39] = -0.7 # distance_to_center (negative)
            weights[41] = 1.2  # burial_fraction
            weights[42] = 0.8  # contact_area
            weights[43] = 1.0  # packing_density

        # Energy features (indices 44-50) - high importance
        if n_features > 50:
            weights[44] = 3.5  # hbond_energy
            weights[45] = 2.0  # hydrophobic_energy
            weights[46] = 2.5  # pi_energy
            weights[47] = 3.0  # salt_energy
            weights[48] = 3.2  # total_energy
            weights[49] = 2.8  # avg_energy

        # Normalize weights
        weights = weights / np.linalg.norm(weights)

        return weights

    def get_feature_importance(self, feature_names: List[str]) -> Dict[str, float]:
        """
        Get feature importance scores

        Args:
            feature_names: List of feature names

        Returns:
            Dictionary mapping feature names to importance scores
        """
        if self.feature_importance is None:
            # Use empirical weights
            weights = self._get_empirical_weights(len(feature_names))
            importance = np.abs(weights) / np.sum(np.abs(weights))
        else:
            importance = self.feature_importance

        # Sort by importance
        importance_dict = dict(zip(feature_names, importance))
        importance_dict = dict(
            sorted(importance_dict.items(), key=lambda x: x[1], reverse=True)
        )

        return importance_dict

    def save_model(self, path: str):
        """
        Save trained model to file

        Args:
            path: File path to save model
        """
        model_data = {
            'rf_model': self.rf_model,
            'gb_model': self.gb_model,
            'scaler': self.scaler,
            'is_trained': self.is_trained,
            'feature_importance': self.feature_importance
        }

        with open(path, 'wb') as f:
            pickle.dump(model_data, f)

    def load_model(self, path: str):
        """
        Load trained model from file

        Args:
            path: File path to load model from
        """
        with open(path, 'rb') as f:
            model_data = pickle.load(f)

        self.rf_model = model_data['rf_model']
        self.gb_model = model_data['gb_model']
        self.scaler = model_data['scaler']
        self.is_trained = model_data['is_trained']
        self.feature_importance = model_data.get('feature_importance')


class DeepLearningPredictor:
    """
    Deep learning model for binding affinity prediction

    Simplified neural network predictor (placeholder for future implementation)
    """

    def __init__(self):
        """Initialize deep learning predictor"""
        self.model = None
        self.is_trained = False

    def predict(
        self,
        X: np.ndarray,
        return_uncertainty: bool = True
    ) -> Tuple[np.ndarray, Optional[np.ndarray]]:
        """
        Predict binding affinity using deep learning

        Args:
            X: Feature matrix
            return_uncertainty: Whether to return uncertainty

        Returns:
            Predictions and uncertainties
        """
        # Placeholder: Use simple neural network approximation
        # In production, this would use PyTorch or TensorFlow

        # Simulate deep learning prediction
        # Apply multiple non-linear transformations
        hidden1 = np.tanh(np.dot(X, np.random.randn(X.shape[1], 64) * 0.1))
        hidden2 = np.tanh(np.dot(hidden1, np.random.randn(64, 32) * 0.1))
        predictions = np.dot(hidden2, np.random.randn(32, 1) * 0.1).flatten()

        # Scale to reasonable range
        predictions = -10.0 + 5.0 * np.tanh(predictions)

        if return_uncertainty:
            # Epistemic uncertainty (model uncertainty)
            uncertainty = np.ones_like(predictions) * 1.5
            return predictions, uncertainty
        else:
            return predictions, None


def ensemble_predict(
    ml_pred: float,
    ml_uncertainty: float,
    dl_pred: Optional[float] = None,
    dl_uncertainty: Optional[float] = None
) -> Tuple[float, float]:
    """
    Combine predictions from multiple ML models

    Args:
        ml_pred: ML model prediction
        ml_uncertainty: ML model uncertainty
        dl_pred: Deep learning prediction (optional)
        dl_uncertainty: DL uncertainty (optional)

    Returns:
        Ensemble prediction and uncertainty
    """
    if dl_pred is None:
        return ml_pred, ml_uncertainty

    # Inverse variance weighting
    ml_weight = 1.0 / (ml_uncertainty ** 2)
    dl_weight = 1.0 / (dl_uncertainty ** 2)

    total_weight = ml_weight + dl_weight

    ensemble_pred = (ml_pred * ml_weight + dl_pred * dl_weight) / total_weight
    ensemble_uncertainty = np.sqrt(1.0 / total_weight)

    return ensemble_pred, ensemble_uncertainty
