"""
Activity Predictor Module
Predicts biological activity and binding affinity for target proteins
"""

from typing import Dict, Optional, List
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, Lipinski
from rdkit import DataStructs
import numpy as np
from sklearn.ensemble import RandomForestRegressor
import joblib
import os


class ActivityPredictor:
    """
    Predicts biological activity using fingerprint-based similarity
    and QSAR models
    """

    def __init__(self, model_path: Optional[str] = None):
        """
        Initialize activity predictor

        Args:
            model_path: Path to pre-trained model (optional)
        """
        self.model = None
        self.reference_compounds = []

        if model_path and os.path.exists(model_path):
            self.load_model(model_path)

    def calculate_fingerprint(self, smiles: str, fp_type: str = 'morgan') -> Optional[np.ndarray]:
        """
        Calculate molecular fingerprint

        Args:
            smiles: SMILES string
            fp_type: Type of fingerprint ('morgan', 'maccs', 'topological')

        Returns:
            Fingerprint as numpy array
        """
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return None

        if fp_type == 'morgan':
            fp = AllChem.GetMorganFingerprintAsBitVect(mol, radius=2, nBits=2048)
        elif fp_type == 'maccs':
            fp = AllChem.GetMACCSKeysFingerprint(mol)
        elif fp_type == 'topological':
            fp = Chem.RDKFingerprint(mol)
        else:
            fp = AllChem.GetMorganFingerprintAsBitVect(mol, radius=2, nBits=2048)

        # Convert to numpy array
        arr = np.zeros((1,))
        DataStructs.ConvertToNumpyArray(fp, arr)

        return arr

    def calculate_similarity(self, smiles1: str, smiles2: str,
                           similarity_type: str = 'tanimoto') -> float:
        """
        Calculate similarity between two molecules

        Args:
            smiles1: First SMILES string
            smiles2: Second SMILES string
            similarity_type: Type of similarity metric

        Returns:
            Similarity score (0-1)
        """
        mol1 = Chem.MolFromSmiles(smiles1)
        mol2 = Chem.MolFromSmiles(smiles2)

        if mol1 is None or mol2 is None:
            return 0.0

        fp1 = AllChem.GetMorganFingerprintAsBitVect(mol1, radius=2, nBits=2048)
        fp2 = AllChem.GetMorganFingerprintAsBitVect(mol2, radius=2, nBits=2048)

        if similarity_type == 'tanimoto':
            similarity = DataStructs.TanimotoSimilarity(fp1, fp2)
        elif similarity_type == 'dice':
            similarity = DataStructs.DiceSimilarity(fp1, fp2)
        else:
            similarity = DataStructs.TanimotoSimilarity(fp1, fp2)

        return round(similarity, 4)

    def predict_activity_by_similarity(self, smiles: str,
                                      reference_compounds: List[Dict]) -> Dict[str, any]:
        """
        Predict activity based on similarity to reference compounds

        Args:
            smiles: Query SMILES string
            reference_compounds: List of dicts with 'smiles' and 'activity' keys

        Returns:
            Dictionary with activity predictions
        """
        if not reference_compounds:
            return {
                'predicted_activity': None,
                'confidence': 0.0,
                'most_similar_compound': None
            }

        # Calculate similarity to all reference compounds
        similarities = []
        for ref in reference_compounds:
            ref_smiles = ref['smiles']
            activity = ref.get('activity', 0)

            similarity = self.calculate_similarity(smiles, ref_smiles)

            similarities.append({
                'smiles': ref_smiles,
                'similarity': similarity,
                'activity': activity
            })

        # Sort by similarity
        similarities.sort(key=lambda x: x['similarity'], reverse=True)

        # Use weighted average of top 5 most similar compounds
        top_k = min(5, len(similarities))
        top_similar = similarities[:top_k]

        # Calculate weighted activity
        total_weight = sum(s['similarity'] for s in top_similar)
        if total_weight > 0:
            weighted_activity = sum(s['similarity'] * s['activity']
                                  for s in top_similar) / total_weight
        else:
            weighted_activity = 0

        # Confidence based on highest similarity
        confidence = similarities[0]['similarity'] if similarities else 0

        return {
            'predicted_activity': round(weighted_activity, 4),
            'confidence': round(confidence, 4),
            'most_similar_compound': similarities[0] if similarities else None,
            'top_similar_compounds': top_similar
        }

    def calculate_qed_score(self, smiles: str) -> float:
        """
        Calculate Quantitative Estimate of Drug-likeness (QED)

        Args:
            smiles: SMILES string

        Returns:
            QED score (0-1, higher is better)
        """
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return 0.0

        try:
            from rdkit.Chem import QED
            qed_score = QED.qed(mol)
            return round(qed_score, 4)
        except:
            # Simplified QED if RDKit QED is not available
            return self._simplified_qed(mol)

    def _simplified_qed(self, mol: Chem.Mol) -> float:
        """
        Simplified drug-likeness score

        Args:
            mol: RDKit molecule object

        Returns:
            Drug-likeness score (0-1)
        """
        # Calculate descriptors
        mw = Descriptors.MolWt(mol)
        logp = Descriptors.MolLogP(mol)
        hbd = Descriptors.NumHDonors(mol)
        hba = Descriptors.NumHAcceptors(mol)
        tpsa = Descriptors.TPSA(mol)
        rotatable = Descriptors.NumRotatableBonds(mol)

        # Score each property (0-1)
        scores = []

        # Molecular weight (optimal around 300-400)
        if 200 <= mw <= 500:
            mw_score = 1.0 - abs(mw - 350) / 150
        else:
            mw_score = 0.5

        scores.append(max(0, mw_score))

        # LogP (optimal around 2-3)
        if 0 <= logp <= 5:
            logp_score = 1.0 - abs(logp - 2.5) / 2.5
        else:
            logp_score = 0.3

        scores.append(max(0, logp_score))

        # HBD (fewer is better)
        hbd_score = 1.0 - (hbd / 5.0)
        scores.append(max(0, hbd_score))

        # HBA (moderate is better)
        hba_score = 1.0 - abs(hba - 5) / 5.0
        scores.append(max(0, hba_score))

        # TPSA (optimal 40-120)
        if 40 <= tpsa <= 120:
            tpsa_score = 1.0
        else:
            tpsa_score = 0.5

        scores.append(tpsa_score)

        # Rotatable bonds (fewer is better for oral drugs)
        rot_score = 1.0 - (rotatable / 10.0)
        scores.append(max(0, rot_score))

        # Average all scores
        qed = np.mean(scores)

        return round(qed, 4)

    def predict_binding_affinity(self, smiles: str, target_info: Optional[Dict] = None) -> Dict[str, any]:
        """
        Predict binding affinity to target protein

        Args:
            smiles: SMILES string
            target_info: Optional target protein information

        Returns:
            Dictionary with binding affinity predictions
        """
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return {
                'predicted_affinity': None,
                'affinity_class': 'Unknown',
                'confidence': 0.0
            }

        # Calculate molecular descriptors for binding prediction
        descriptors = self._calculate_binding_descriptors(mol)

        # Simplified binding affinity prediction
        # In a real system, this would use a trained ML model
        affinity_score = self._estimate_affinity_from_descriptors(descriptors)

        # Classify affinity
        if affinity_score > 7:
            affinity_class = "High"
        elif affinity_score > 5:
            affinity_class = "Moderate"
        elif affinity_score > 3:
            affinity_class = "Low"
        else:
            affinity_class = "Very Low"

        return {
            'predicted_affinity': round(affinity_score, 2),
            'affinity_class': affinity_class,
            'confidence': 0.7,  # Simplified
            'descriptors': descriptors
        }

    def _calculate_binding_descriptors(self, mol: Chem.Mol) -> Dict[str, float]:
        """
        Calculate descriptors relevant for binding affinity

        Args:
            mol: RDKit molecule object

        Returns:
            Dictionary of descriptors
        """
        return {
            'molecular_weight': Descriptors.MolWt(mol),
            'logp': Descriptors.MolLogP(mol),
            'hbd': Descriptors.NumHDonors(mol),
            'hba': Descriptors.NumHAcceptors(mol),
            'tpsa': Descriptors.TPSA(mol),
            'rotatable_bonds': Descriptors.NumRotatableBonds(mol),
            'aromatic_rings': Descriptors.NumAromaticRings(mol),
            'formal_charge': Chem.GetFormalCharge(mol)
        }

    def _estimate_affinity_from_descriptors(self, descriptors: Dict[str, float]) -> float:
        """
        Estimate binding affinity from molecular descriptors

        Args:
            descriptors: Dictionary of molecular descriptors

        Returns:
            Estimated affinity score (0-10)
        """
        # Simplified scoring function
        # In reality, this would be a trained model

        score = 5.0  # Base score

        # LogP effect (moderate lipophilicity is good)
        logp = descriptors['logp']
        if 1 <= logp <= 4:
            score += 2.0
        elif 0 <= logp <= 5:
            score += 1.0

        # Size effect (moderate size is good)
        mw = descriptors['molecular_weight']
        if 250 <= mw <= 450:
            score += 1.5
        elif 200 <= mw <= 550:
            score += 0.5

        # Hydrogen bonding (important for binding)
        hbd = descriptors['hbd']
        hba = descriptors['hba']
        if 1 <= hbd <= 3 and 2 <= hba <= 6:
            score += 1.5

        # Aromatic rings (important for π-π interactions)
        aromatic = descriptors['aromatic_rings']
        if 1 <= aromatic <= 3:
            score += 1.0

        # Flexibility penalty
        rot = descriptors['rotatable_bonds']
        if rot > 10:
            score -= 1.0

        return max(0, min(10, score))

    def train_qsar_model(self, training_data: List[Dict],
                        save_path: Optional[str] = None):
        """
        Train a QSAR model from training data

        Args:
            training_data: List of dicts with 'smiles' and 'activity'
            save_path: Optional path to save trained model
        """
        # Extract features and labels
        X = []
        y = []

        for compound in training_data:
            smiles = compound['smiles']
            activity = compound['activity']

            # Calculate fingerprint
            fp = self.calculate_fingerprint(smiles)
            if fp is not None:
                X.append(fp)
                y.append(activity)

        if len(X) < 10:
            raise ValueError("Need at least 10 compounds to train model")

        X = np.array(X)
        y = np.array(y)

        # Train Random Forest model
        self.model = RandomForestRegressor(n_estimators=100, random_state=42)
        self.model.fit(X, y)

        # Save model if path provided
        if save_path:
            joblib.dump(self.model, save_path)

    def predict_with_model(self, smiles: str) -> Optional[float]:
        """
        Predict activity using trained QSAR model

        Args:
            smiles: SMILES string

        Returns:
            Predicted activity or None if no model available
        """
        if self.model is None:
            return None

        fp = self.calculate_fingerprint(smiles)
        if fp is None:
            return None

        prediction = self.model.predict([fp])[0]
        return round(float(prediction), 4)

    def load_model(self, model_path: str):
        """
        Load pre-trained QSAR model

        Args:
            model_path: Path to saved model
        """
        if os.path.exists(model_path):
            self.model = joblib.load(model_path)

    def comprehensive_activity_prediction(self, smiles: str,
                                         reference_compounds: Optional[List[Dict]] = None) -> Dict[str, any]:
        """
        Comprehensive activity prediction combining multiple methods

        Args:
            smiles: SMILES string
            reference_compounds: Optional reference compounds for similarity-based prediction

        Returns:
            Dictionary with comprehensive predictions
        """
        results = {
            'smiles': smiles,
            'qed_score': self.calculate_qed_score(smiles),
            'binding_affinity': self.predict_binding_affinity(smiles),
        }

        # Add similarity-based prediction if references available
        if reference_compounds:
            results['similarity_prediction'] = self.predict_activity_by_similarity(
                smiles, reference_compounds
            )

        # Add model-based prediction if model available
        if self.model is not None:
            results['model_prediction'] = self.predict_with_model(smiles)

        # Calculate overall activity score
        results['overall_activity_score'] = self._calculate_overall_activity(results)

        return results

    def _calculate_overall_activity(self, results: Dict) -> float:
        """
        Calculate overall activity score from multiple predictions

        Args:
            results: Dictionary of prediction results

        Returns:
            Overall activity score (0-100)
        """
        score = 50.0  # Base score

        # QED contributes to overall score
        qed = results.get('qed_score', 0.5)
        score += (qed - 0.5) * 40  # +/- 20 points

        # Binding affinity contributes
        binding = results.get('binding_affinity', {})
        affinity = binding.get('predicted_affinity', 5)
        score += (affinity - 5) * 5  # +/- 25 points

        # Model prediction if available
        if 'model_prediction' in results and results['model_prediction'] is not None:
            model_pred = results['model_prediction']
            score += model_pred * 2  # Adjust based on model output range

        return max(0, min(100, round(score, 2)))
