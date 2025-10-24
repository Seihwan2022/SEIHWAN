"""
Multi-Omics Data Preprocessing Module
Handles preprocessing of genomics, transcriptomics, and proteomics data
"""

import numpy as np
import pandas as pd
from sklearn.preprocessing import StandardScaler, MinMaxScaler
from sklearn.impute import SimpleImputer
from sklearn.decomposition import PCA
import logging

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)


class MultiOmicsPreprocessor:
    """
    Preprocessor for multi-omics data integration
    Handles genomics, transcriptomics, and proteomics data
    """

    def __init__(self,
                 normalization='standard',
                 imputation_strategy='mean',
                 pca_components=None):
        """
        Initialize the preprocessor

        Args:
            normalization: 'standard' or 'minmax'
            imputation_strategy: Strategy for handling missing values ('mean', 'median', 'most_frequent')
            pca_components: Number of PCA components (None for no PCA)
        """
        self.normalization = normalization
        self.imputation_strategy = imputation_strategy
        self.pca_components = pca_components

        # Initialize scalers
        if normalization == 'standard':
            self.genomics_scaler = StandardScaler()
            self.transcriptomics_scaler = StandardScaler()
            self.proteomics_scaler = StandardScaler()
        else:
            self.genomics_scaler = MinMaxScaler()
            self.transcriptomics_scaler = MinMaxScaler()
            self.proteomics_scaler = MinMaxScaler()

        # Initialize imputers
        self.genomics_imputer = SimpleImputer(strategy=imputation_strategy)
        self.transcriptomics_imputer = SimpleImputer(strategy=imputation_strategy)
        self.proteomics_imputer = SimpleImputer(strategy=imputation_strategy)

        # Initialize PCA if specified
        self.genomics_pca = PCA(n_components=pca_components) if pca_components else None
        self.transcriptomics_pca = PCA(n_components=pca_components) if pca_components else None
        self.proteomics_pca = PCA(n_components=pca_components) if pca_components else None

        self.is_fitted = False

    def fit(self, genomics_data, transcriptomics_data, proteomics_data):
        """
        Fit the preprocessor on the training data

        Args:
            genomics_data: numpy array or pandas DataFrame (n_samples, n_genomic_features)
            transcriptomics_data: numpy array or pandas DataFrame (n_samples, n_transcriptomic_features)
            proteomics_data: numpy array or pandas DataFrame (n_samples, n_proteomic_features)
        """
        logger.info("Fitting multi-omics preprocessor...")

        # Convert to numpy arrays if needed
        genomics_data = self._to_numpy(genomics_data)
        transcriptomics_data = self._to_numpy(transcriptomics_data)
        proteomics_data = self._to_numpy(proteomics_data)

        # Fit imputers
        logger.info("Fitting imputers...")
        genomics_imputed = self.genomics_imputer.fit_transform(genomics_data)
        transcriptomics_imputed = self.transcriptomics_imputer.fit_transform(transcriptomics_data)
        proteomics_imputed = self.proteomics_imputer.fit_transform(proteomics_data)

        # Fit scalers
        logger.info("Fitting scalers...")
        genomics_scaled = self.genomics_scaler.fit_transform(genomics_imputed)
        transcriptomics_scaled = self.transcriptomics_scaler.fit_transform(transcriptomics_imputed)
        proteomics_scaled = self.proteomics_scaler.fit_transform(proteomics_imputed)

        # Fit PCA if specified
        if self.pca_components:
            logger.info(f"Fitting PCA with {self.pca_components} components...")
            self.genomics_pca.fit(genomics_scaled)
            self.transcriptomics_pca.fit(transcriptomics_scaled)
            self.proteomics_pca.fit(proteomics_scaled)

        self.is_fitted = True
        logger.info("Preprocessor fitting complete!")

        return self

    def transform(self, genomics_data, transcriptomics_data, proteomics_data):
        """
        Transform the data using fitted preprocessor

        Args:
            genomics_data: numpy array or pandas DataFrame
            transcriptomics_data: numpy array or pandas DataFrame
            proteomics_data: numpy array or pandas DataFrame

        Returns:
            Tuple of (genomics_processed, transcriptomics_processed, proteomics_processed)
        """
        if not self.is_fitted:
            raise ValueError("Preprocessor must be fitted before transform!")

        logger.info("Transforming multi-omics data...")

        # Convert to numpy arrays if needed
        genomics_data = self._to_numpy(genomics_data)
        transcriptomics_data = self._to_numpy(transcriptomics_data)
        proteomics_data = self._to_numpy(proteomics_data)

        # Impute missing values
        genomics_imputed = self.genomics_imputer.transform(genomics_data)
        transcriptomics_imputed = self.transcriptomics_imputer.transform(transcriptomics_data)
        proteomics_imputed = self.proteomics_imputer.transform(proteomics_data)

        # Scale data
        genomics_scaled = self.genomics_scaler.transform(genomics_imputed)
        transcriptomics_scaled = self.transcriptomics_scaler.transform(transcriptomics_imputed)
        proteomics_scaled = self.proteomics_scaler.transform(proteomics_imputed)

        # Apply PCA if specified
        if self.pca_components:
            genomics_processed = self.genomics_pca.transform(genomics_scaled)
            transcriptomics_processed = self.transcriptomics_pca.transform(transcriptomics_scaled)
            proteomics_processed = self.proteomics_pca.transform(proteomics_scaled)
        else:
            genomics_processed = genomics_scaled
            transcriptomics_processed = transcriptomics_scaled
            proteomics_processed = proteomics_scaled

        logger.info("Data transformation complete!")

        return genomics_processed, transcriptomics_processed, proteomics_processed

    def fit_transform(self, genomics_data, transcriptomics_data, proteomics_data):
        """
        Fit and transform in one step
        """
        self.fit(genomics_data, transcriptomics_data, proteomics_data)
        return self.transform(genomics_data, transcriptomics_data, proteomics_data)

    @staticmethod
    def _to_numpy(data):
        """Convert data to numpy array"""
        if isinstance(data, pd.DataFrame):
            return data.values
        elif isinstance(data, np.ndarray):
            return data
        else:
            return np.array(data)

    def get_feature_importance(self):
        """
        Get feature importance from PCA (if used)

        Returns:
            Dictionary with explained variance ratios for each omics type
        """
        if not self.pca_components:
            return None

        return {
            'genomics': self.genomics_pca.explained_variance_ratio_,
            'transcriptomics': self.transcriptomics_pca.explained_variance_ratio_,
            'proteomics': self.proteomics_pca.explained_variance_ratio_
        }


class DataLoader:
    """
    Utility class for loading multi-omics data from various sources
    """

    @staticmethod
    def load_from_csv(genomics_path, transcriptomics_path, proteomics_path,
                      target_path=None, sample_id_column='sample_id'):
        """
        Load multi-omics data from CSV files

        Args:
            genomics_path: Path to genomics CSV file
            transcriptomics_path: Path to transcriptomics CSV file
            proteomics_path: Path to proteomics CSV file
            target_path: Path to target labels CSV file (optional)
            sample_id_column: Name of the sample ID column

        Returns:
            Dictionary with 'genomics', 'transcriptomics', 'proteomics', and optionally 'target' data
        """
        logger.info("Loading multi-omics data from CSV files...")

        genomics_df = pd.read_csv(genomics_path)
        transcriptomics_df = pd.read_csv(transcriptomics_path)
        proteomics_df = pd.read_csv(proteomics_path)

        # Extract sample IDs and features
        data = {
            'genomics': genomics_df.drop(columns=[sample_id_column]).values,
            'transcriptomics': transcriptomics_df.drop(columns=[sample_id_column]).values,
            'proteomics': proteomics_df.drop(columns=[sample_id_column]).values,
            'sample_ids': genomics_df[sample_id_column].values
        }

        if target_path:
            target_df = pd.read_csv(target_path)
            data['target'] = target_df.drop(columns=[sample_id_column]).values

        logger.info(f"Loaded data - Genomics: {data['genomics'].shape}, "
                   f"Transcriptomics: {data['transcriptomics'].shape}, "
                   f"Proteomics: {data['proteomics'].shape}")

        return data

    @staticmethod
    def generate_sample_data(n_samples=100,
                            n_genomic_features=1000,
                            n_transcriptomic_features=500,
                            n_proteomic_features=300,
                            n_targets=50):
        """
        Generate synthetic multi-omics data for testing

        Returns:
            Dictionary with sample data
        """
        logger.info("Generating synthetic multi-omics data...")

        np.random.seed(42)

        data = {
            'genomics': np.random.randn(n_samples, n_genomic_features),
            'transcriptomics': np.random.randn(n_samples, n_transcriptomic_features),
            'proteomics': np.random.randn(n_samples, n_proteomic_features),
            'target': np.random.randint(0, 2, size=(n_samples, n_targets)).astype(float),
            'sample_ids': [f'Sample_{i:03d}' for i in range(n_samples)]
        }

        # Add some missing values
        for key in ['genomics', 'transcriptomics', 'proteomics']:
            mask = np.random.random(data[key].shape) < 0.05  # 5% missing
            data[key][mask] = np.nan

        logger.info(f"Generated synthetic data - {n_samples} samples")

        return data
