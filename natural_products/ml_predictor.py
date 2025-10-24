"""
Machine Learning Predictor Module

AI 기반 약물성 및 생물활성 예측 모듈
- Random Forest Classifier
- XGBoost Classifier
- 약물성 예측
- 생물활성 예측
"""

from rdkit import Chem, DataStructs
from rdkit.Chem import AllChem, Descriptors, Lipinski, Crippen
import pandas as pd
import numpy as np
from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor
from sklearn.model_selection import train_test_split, cross_val_score
from sklearn.metrics import accuracy_score, roc_auc_score, mean_squared_error, r2_score
import joblib
import os
from typing import List, Dict, Tuple, Optional
import warnings
warnings.filterwarnings('ignore')

try:
    import xgboost as xgb
    XGBOOST_AVAILABLE = True
except ImportError:
    XGBOOST_AVAILABLE = False


class MLPredictor:
    """머신러닝 기반 예측기"""

    def __init__(self, model_type: str = 'random_forest'):
        """
        Initialize ML Predictor

        Args:
            model_type: 'random_forest' or 'xgboost'
        """
        self.model_type = model_type
        self.model = None
        self.feature_names = []

        if model_type == 'xgboost' and not XGBOOST_AVAILABLE:
            print("XGBoost not available, using Random Forest instead")
            self.model_type = 'random_forest'

    def extract_molecular_features(self, mol) -> np.ndarray:
        """
        분자로부터 특징 추출

        Args:
            mol: RDKit molecule object

        Returns:
            Feature vector
        """
        if mol is None:
            return None

        features = []

        # Basic descriptors
        features.append(Descriptors.MolWt(mol))  # Molecular weight
        features.append(Crippen.MolLogP(mol))  # LogP
        features.append(Lipinski.NumHDonors(mol))  # H-bond donors
        features.append(Lipinski.NumHAcceptors(mol))  # H-bond acceptors
        features.append(Descriptors.TPSA(mol))  # Topological polar surface area
        features.append(Lipinski.NumRotatableBonds(mol))  # Rotatable bonds

        # Structural features
        features.append(mol.GetNumAtoms())  # Total atoms
        features.append(mol.GetNumHeavyAtoms())  # Heavy atoms
        features.append(Lipinski.RingCount(mol))  # Ring count
        features.append(Lipinski.NumAromaticRings(mol))  # Aromatic rings
        features.append(Lipinski.NumSaturatedRings(mol))  # Saturated rings
        features.append(Lipinski.NumAliphaticRings(mol))  # Aliphatic rings
        features.append(Lipinski.NumHeteroatoms(mol))  # Heteroatoms

        # Fraction features
        features.append(Lipinski.FractionCSpMol(mol))  # Fraction of sp3 carbons

        # Complexity features
        features.append(len(Chem.FindMolChiralCenters(mol, includeUnassigned=True)))  # Stereocenters

        # Additional descriptors
        features.append(Descriptors.MolMR(mol))  # Molar refractivity
        features.append(Descriptors.BalabanJ(mol))  # Balaban J index
        features.append(Descriptors.BertzCT(mol))  # Bertz complexity

        return np.array(features)

    def get_feature_names(self) -> List[str]:
        """
        특징 이름 반환

        Returns:
            List of feature names
        """
        return [
            'molecular_weight', 'logp', 'h_donors', 'h_acceptors', 'tpsa',
            'rotatable_bonds', 'num_atoms', 'num_heavy_atoms', 'ring_count',
            'aromatic_rings', 'saturated_rings', 'aliphatic_rings', 'heteroatoms',
            'fraction_csp3', 'stereocenters', 'molar_refractivity',
            'balaban_j', 'bertz_complexity'
        ]

    def prepare_dataset(self, df: pd.DataFrame,
                       target_column: str = 'is_drug_like') -> Tuple[np.ndarray, np.ndarray]:
        """
        데이터셋 준비

        Args:
            df: DataFrame with 'mol' column and target column
            target_column: Name of target column

        Returns:
            (X, y) feature matrix and target vector
        """
        X = []
        y = []

        for idx, row in df.iterrows():
            mol = row.get('mol')
            target = row.get(target_column)

            if mol is None or pd.isna(target):
                continue

            features = self.extract_molecular_features(mol)
            if features is not None:
                X.append(features)
                y.append(target)

        return np.array(X), np.array(y)

    def train_classifier(self, X: np.ndarray, y: np.ndarray,
                        test_size: float = 0.2,
                        random_state: int = 42) -> Dict:
        """
        분류 모델 학습

        Args:
            X: Feature matrix
            y: Target vector (binary)
            test_size: Test set size
            random_state: Random seed

        Returns:
            Training results
        """
        # Split data
        X_train, X_test, y_train, y_test = train_test_split(
            X, y, test_size=test_size, random_state=random_state, stratify=y
        )

        # Initialize model
        if self.model_type == 'random_forest':
            self.model = RandomForestClassifier(
                n_estimators=100,
                max_depth=10,
                random_state=random_state,
                n_jobs=-1
            )
        elif self.model_type == 'xgboost':
            self.model = xgb.XGBClassifier(
                n_estimators=100,
                max_depth=6,
                learning_rate=0.1,
                random_state=random_state,
                n_jobs=-1
            )

        # Train model
        self.model.fit(X_train, y_train)

        # Evaluate
        y_pred = self.model.predict(X_test)
        y_pred_proba = self.model.predict_proba(X_test)[:, 1]

        accuracy = accuracy_score(y_test, y_pred)
        auc = roc_auc_score(y_test, y_pred_proba)

        # Cross-validation
        cv_scores = cross_val_score(self.model, X_train, y_train, cv=5)

        results = {
            'accuracy': round(accuracy, 4),
            'auc': round(auc, 4),
            'cv_mean': round(cv_scores.mean(), 4),
            'cv_std': round(cv_scores.std(), 4),
            'train_size': len(X_train),
            'test_size': len(X_test)
        }

        return results

    def train_regressor(self, X: np.ndarray, y: np.ndarray,
                       test_size: float = 0.2,
                       random_state: int = 42) -> Dict:
        """
        회귀 모델 학습

        Args:
            X: Feature matrix
            y: Target vector (continuous)
            test_size: Test set size
            random_state: Random seed

        Returns:
            Training results
        """
        # Split data
        X_train, X_test, y_train, y_test = train_test_split(
            X, y, test_size=test_size, random_state=random_state
        )

        # Initialize model
        if self.model_type == 'random_forest':
            self.model = RandomForestRegressor(
                n_estimators=100,
                max_depth=10,
                random_state=random_state,
                n_jobs=-1
            )
        elif self.model_type == 'xgboost':
            self.model = xgb.XGBRegressor(
                n_estimators=100,
                max_depth=6,
                learning_rate=0.1,
                random_state=random_state,
                n_jobs=-1
            )

        # Train model
        self.model.fit(X_train, y_train)

        # Evaluate
        y_pred = self.model.predict(X_test)

        mse = mean_squared_error(y_test, y_pred)
        rmse = np.sqrt(mse)
        r2 = r2_score(y_test, y_pred)

        # Cross-validation
        cv_scores = cross_val_score(
            self.model, X_train, y_train, cv=5,
            scoring='neg_mean_squared_error'
        )

        results = {
            'rmse': round(rmse, 4),
            'r2': round(r2, 4),
            'cv_mean': round(-cv_scores.mean(), 4),
            'cv_std': round(cv_scores.std(), 4),
            'train_size': len(X_train),
            'test_size': len(X_test)
        }

        return results

    def predict(self, mol) -> float:
        """
        단일 분자 예측

        Args:
            mol: RDKit molecule object

        Returns:
            Prediction (class probability or value)
        """
        if self.model is None:
            raise ValueError("Model not trained yet")

        features = self.extract_molecular_features(mol)
        if features is None:
            return None

        features = features.reshape(1, -1)

        # For classifiers, return probability of positive class
        if hasattr(self.model, 'predict_proba'):
            prediction = self.model.predict_proba(features)[0, 1]
        else:
            prediction = self.model.predict(features)[0]

        return round(float(prediction), 4)

    def predict_batch(self, molecules: List) -> List[float]:
        """
        배치 예측

        Args:
            molecules: List of molecules

        Returns:
            List of predictions
        """
        predictions = []

        for mol in molecules:
            pred = self.predict(mol)
            predictions.append(pred)

        return predictions

    def get_feature_importance(self, top_n: int = 10) -> pd.DataFrame:
        """
        특징 중요도 반환

        Args:
            top_n: Top N features to return

        Returns:
            DataFrame with feature importance
        """
        if self.model is None:
            raise ValueError("Model not trained yet")

        if not hasattr(self.model, 'feature_importances_'):
            return None

        feature_names = self.get_feature_names()
        importances = self.model.feature_importances_

        df = pd.DataFrame({
            'feature': feature_names,
            'importance': importances
        })

        df = df.sort_values('importance', ascending=False).head(top_n)
        df = df.reset_index(drop=True)

        return df

    def save_model(self, filepath: str):
        """
        모델 저장

        Args:
            filepath: Path to save model
        """
        if self.model is None:
            raise ValueError("No model to save")

        joblib.dump({
            'model': self.model,
            'model_type': self.model_type,
            'feature_names': self.get_feature_names()
        }, filepath)

        print(f"Model saved to {filepath}")

    def load_model(self, filepath: str):
        """
        모델 로드

        Args:
            filepath: Path to load model from
        """
        if not os.path.exists(filepath):
            raise FileNotFoundError(f"Model file not found: {filepath}")

        data = joblib.load(filepath)

        self.model = data['model']
        self.model_type = data['model_type']
        self.feature_names = data.get('feature_names', [])

        print(f"Model loaded from {filepath}")


def create_synthetic_training_data(n_samples: int = 1000) -> pd.DataFrame:
    """
    합성 학습 데이터 생성 (데모용)

    약물 유사 분자와 비약물 유사 분자 생성

    Args:
        n_samples: Number of samples to generate

    Returns:
        DataFrame with molecules and labels
    """
    from natural_products.data_loader import NaturalProductLoader
    from natural_products.druggability import DruggabilityAnalyzer

    # Load natural products
    loader = NaturalProductLoader()
    df = loader.search_coconut(limit=n_samples)

    # Analyze druggability
    analyzer = DruggabilityAnalyzer()
    df = analyzer.analyze_dataframe(df)

    # Create binary label based on druggability score
    df['is_drug_like'] = (df['druggability_score'] >= 0.5).astype(int)

    return df


def test_ml_predictor():
    """테스트 함수"""
    print("Creating synthetic training data...")
    df = create_synthetic_training_data(n_samples=100)

    print(f"\nDataset size: {len(df)}")
    print(f"Drug-like: {sum(df['is_drug_like'])} ({sum(df['is_drug_like'])/len(df)*100:.1f}%)")

    # Initialize predictor
    predictor = MLPredictor(model_type='random_forest')

    # Prepare dataset
    X, y = predictor.prepare_dataset(df, target_column='is_drug_like')

    print(f"\nFeature matrix shape: {X.shape}")

    # Train classifier
    print("\nTraining classifier...")
    results = predictor.train_classifier(X, y)

    print(f"Accuracy: {results['accuracy']}")
    print(f"AUC: {results['auc']}")
    print(f"CV Mean: {results['cv_mean']} (+/- {results['cv_std']})")

    # Feature importance
    print("\nTop 10 important features:")
    importance_df = predictor.get_feature_importance(top_n=10)
    print(importance_df)

    # Test prediction
    test_mol = Chem.MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O")  # Aspirin
    prediction = predictor.predict(test_mol)
    print(f"\nPrediction for Aspirin: {prediction:.4f}")


if __name__ == "__main__":
    test_ml_predictor()
