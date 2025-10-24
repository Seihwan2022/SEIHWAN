"""
Feature Engineering Module for Target Validation Priority Prediction

This module extracts and processes features from target data to predict
clinical success probability and optimize target validation order.
"""

import numpy as np
import pandas as pd
from typing import Dict, List, Any, Optional
from datetime import datetime


class TargetFeatureExtractor:
    """
    Extracts features from target data for ML model prediction.

    Features include:
    - Gene expression levels
    - Disease association scores
    - Druggability scores
    - Structural information
    - Pathway importance
    - Literature evidence
    - Genetic validation
    - Safety scores
    """

    def __init__(self):
        """Initialize feature extractor with default parameters."""
        self.feature_names = [
            'gene_expression_level',
            'disease_association_score',
            'druggability_score',
            'structural_quality_score',
            'pathway_importance_score',
            'literature_evidence_count',
            'genetic_validation_score',
            'safety_score',
            'tissue_specificity_index',
            'protein_abundance',
            'known_drug_interactions',
            'ppi_network_centrality',
            'conservation_score',
            'mutation_frequency',
            'rna_expression_variance'
        ]

    def extract_features(self, target_data: Dict[str, Any]) -> np.ndarray:
        """
        Extract feature vector from target data.

        Args:
            target_data: Dictionary containing target information

        Returns:
            Feature vector as numpy array
        """
        features = []

        # Gene expression level (0-100)
        features.append(target_data.get('gene_expression_level', 50.0))

        # Disease association score (0-1)
        features.append(target_data.get('disease_association_score', 0.5))

        # Druggability score (0-1)
        features.append(target_data.get('druggability_score', 0.5))

        # Structural quality score (0-1)
        features.append(target_data.get('structural_quality_score', 0.5))

        # Pathway importance score (0-1)
        features.append(target_data.get('pathway_importance_score', 0.5))

        # Literature evidence count (log-scaled)
        lit_count = target_data.get('literature_evidence_count', 10)
        features.append(np.log1p(lit_count))

        # Genetic validation score (0-1)
        features.append(target_data.get('genetic_validation_score', 0.5))

        # Safety score (0-1, higher is safer)
        features.append(target_data.get('safety_score', 0.7))

        # Tissue specificity index (0-1)
        features.append(target_data.get('tissue_specificity_index', 0.5))

        # Protein abundance (log-scaled)
        abundance = target_data.get('protein_abundance', 1000.0)
        features.append(np.log1p(abundance))

        # Known drug interactions count
        drug_interactions = target_data.get('known_drug_interactions', 0)
        features.append(float(drug_interactions))

        # PPI network centrality (0-1)
        features.append(target_data.get('ppi_network_centrality', 0.5))

        # Conservation score (0-1)
        features.append(target_data.get('conservation_score', 0.5))

        # Mutation frequency in disease (0-1)
        features.append(target_data.get('mutation_frequency', 0.1))

        # RNA expression variance across tissues (0-1)
        features.append(target_data.get('rna_expression_variance', 0.3))

        return np.array(features, dtype=np.float32)

    def extract_batch_features(self, targets: List[Dict[str, Any]]) -> np.ndarray:
        """
        Extract features from multiple targets.

        Args:
            targets: List of target data dictionaries

        Returns:
            2D numpy array of feature vectors
        """
        features = [self.extract_features(target) for target in targets]
        return np.array(features, dtype=np.float32)

    def get_feature_names(self) -> List[str]:
        """Return list of feature names."""
        return self.feature_names.copy()

    def validate_target_data(self, target_data: Dict[str, Any]) -> bool:
        """
        Validate target data has required fields.

        Args:
            target_data: Target data dictionary

        Returns:
            True if valid, False otherwise
        """
        required_fields = ['target_id', 'target_name']
        return all(field in target_data for field in required_fields)

    def normalize_features(self, features: np.ndarray) -> np.ndarray:
        """
        Normalize features to 0-1 range.

        Args:
            features: Feature array

        Returns:
            Normalized feature array
        """
        # Avoid division by zero
        min_vals = features.min(axis=0)
        max_vals = features.max(axis=0)
        range_vals = max_vals - min_vals
        range_vals[range_vals == 0] = 1.0

        normalized = (features - min_vals) / range_vals
        return normalized

    def calculate_composite_score(self, features: np.ndarray) -> float:
        """
        Calculate composite score from features using weighted combination.

        Args:
            features: Feature vector

        Returns:
            Composite score (0-1)
        """
        # Define feature weights based on importance
        weights = np.array([
            0.10,  # gene_expression_level
            0.15,  # disease_association_score
            0.12,  # druggability_score
            0.08,  # structural_quality_score
            0.10,  # pathway_importance_score
            0.08,  # literature_evidence_count
            0.15,  # genetic_validation_score
            0.10,  # safety_score
            0.04,  # tissue_specificity_index
            0.03,  # protein_abundance
            0.02,  # known_drug_interactions
            0.05,  # ppi_network_centrality
            0.03,  # conservation_score
            0.03,  # mutation_frequency
            0.02   # rna_expression_variance
        ])

        # Normalize features to 0-1 range for consistent scoring
        normalized_features = np.clip(features / 100.0, 0, 1)

        # Calculate weighted sum
        composite_score = np.dot(normalized_features, weights)
        return float(np.clip(composite_score, 0, 1))


class FeatureTransformer:
    """Transform and preprocess features for ML models."""

    def __init__(self):
        """Initialize transformer with scaling parameters."""
        self.mean = None
        self.std = None
        self.fitted = False

    def fit(self, X: np.ndarray) -> 'FeatureTransformer':
        """
        Fit transformer to training data.

        Args:
            X: Training feature matrix

        Returns:
            Self for method chaining
        """
        self.mean = np.mean(X, axis=0)
        self.std = np.std(X, axis=0)
        # Avoid division by zero
        self.std[self.std == 0] = 1.0
        self.fitted = True
        return self

    def transform(self, X: np.ndarray) -> np.ndarray:
        """
        Transform features using fitted parameters.

        Args:
            X: Feature matrix to transform

        Returns:
            Transformed feature matrix
        """
        if not self.fitted:
            raise ValueError("Transformer must be fitted before transform")

        return (X - self.mean) / self.std

    def fit_transform(self, X: np.ndarray) -> np.ndarray:
        """
        Fit transformer and transform data in one step.

        Args:
            X: Feature matrix

        Returns:
            Transformed feature matrix
        """
        return self.fit(X).transform(X)

    def inverse_transform(self, X: np.ndarray) -> np.ndarray:
        """
        Inverse transform to original scale.

        Args:
            X: Transformed feature matrix

        Returns:
            Original scale feature matrix
        """
        if not self.fitted:
            raise ValueError("Transformer must be fitted before inverse transform")

        return X * self.std + self.mean


def generate_feature_importance_report(
    feature_names: List[str],
    importances: np.ndarray
) -> pd.DataFrame:
    """
    Generate feature importance report.

    Args:
        feature_names: List of feature names
        importances: Feature importance scores

    Returns:
        DataFrame with feature importance report
    """
    df = pd.DataFrame({
        'feature': feature_names,
        'importance': importances
    })
    df = df.sort_values('importance', ascending=False)
    df['cumulative_importance'] = df['importance'].cumsum()
    df['rank'] = range(1, len(df) + 1)

    return df


def calculate_feature_correlations(features: np.ndarray,
                                   feature_names: List[str]) -> pd.DataFrame:
    """
    Calculate correlation matrix for features.

    Args:
        features: Feature matrix
        feature_names: List of feature names

    Returns:
        Correlation matrix as DataFrame
    """
    df = pd.DataFrame(features, columns=feature_names)
    corr_matrix = df.corr()
    return corr_matrix
