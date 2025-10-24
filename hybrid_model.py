"""
Hybrid FEP + AI Model

Combines physics-based FEP calculations with machine learning predictions
for improved binding affinity estimation.
"""

import numpy as np
from typing import Dict, List, Tuple, Optional
from fep_calculator import FEPCalculator, estimate_binding_affinity_from_interactions
from feature_extractor import MolecularFeatureExtractor
from ml_predictor import MLAffinityPredictor, ensemble_predict


class HybridAffinityPredictor:
    """
    Hybrid model combining FEP and AI predictions

    Uses Bayesian model averaging to combine:
    1. Physics-based FEP/MM-GBSA calculations
    2. Machine learning predictions from molecular features
    3. Deep learning predictions (optional)

    The hybrid approach leverages strengths of both methods:
    - FEP: Physically motivated, interpretable
    - AI: Fast, learns from data patterns
    """

    def __init__(self, ml_model_path: Optional[str] = None):
        """
        Initialize hybrid predictor

        Args:
            ml_model_path: Path to pre-trained ML model (optional)
        """
        self.fep_calculator = FEPCalculator()
        self.feature_extractor = MolecularFeatureExtractor()
        self.ml_predictor = MLAffinityPredictor(ml_model_path)

        # Confidence weights (learned or set empirically)
        self.fep_weight = 0.4
        self.ml_weight = 0.6

    def predict_binding_affinity(
        self,
        interactions: Dict[str, List],
        binding_site: List[Dict],
        ligand_residue,
        structure,
        return_components: bool = True
    ) -> Dict[str, float]:
        """
        Predict binding affinity using hybrid FEP + AI approach

        Args:
            interactions: Dictionary of protein-ligand interactions
            binding_site: List of binding site residues
            ligand_residue: BioPython residue object for ligand
            structure: BioPython structure object
            return_components: Return individual component predictions

        Returns:
            Dictionary with hybrid prediction and components
        """
        # 1. Physics-based FEP calculation
        ligand_atoms = list(ligand_residue.get_atoms())
        fep_results = self.fep_calculator.calculate_binding_free_energy(
            interactions,
            binding_site,
            ligand_atoms
        )

        fep_dG = fep_results['delta_G_bind']
        fep_uncertainty = fep_results['uncertainty']

        # 2. Machine learning prediction
        features = self.feature_extractor.extract_features(
            interactions,
            binding_site,
            ligand_residue,
            structure
        )

        # Reshape for sklearn
        features = features.reshape(1, -1)

        ml_pred, ml_uncertainty = self.ml_predictor.predict(
            features,
            return_uncertainty=True
        )
        ml_dG = ml_pred[0]
        ml_unc = ml_uncertainty[0] if ml_uncertainty is not None else 2.0

        # 3. Hybrid prediction using Bayesian model averaging
        # Inverse variance weighting
        fep_precision = 1.0 / (fep_uncertainty ** 2)
        ml_precision = 1.0 / (ml_unc ** 2)

        total_precision = fep_precision + ml_precision

        hybrid_dG = (fep_dG * fep_precision + ml_dG * ml_precision) / total_precision
        hybrid_uncertainty = np.sqrt(1.0 / total_precision)

        # Calculate hybrid Kd
        RT = 0.593  # kcal/mol at 298K
        hybrid_Kd = np.exp(hybrid_dG / RT) * 1e9  # Convert to nM
        hybrid_pKd = -np.log10(hybrid_Kd / 1e9)

        # Confidence score (0-100%)
        confidence = self._calculate_confidence(
            fep_uncertainty,
            ml_unc,
            interactions,
            binding_site
        )

        # Build result dictionary
        result = {
            'hybrid_dG': round(hybrid_dG, 3),
            'hybrid_Kd_nM': round(hybrid_Kd, 3),
            'hybrid_pKd': round(hybrid_pKd, 3),
            'uncertainty': round(hybrid_uncertainty, 3),
            'confidence': round(confidence, 1),
            'method': 'Hybrid FEP+AI'
        }

        if return_components:
            result['components'] = {
                'fep': {
                    'dG': round(fep_dG, 3),
                    'Kd_nM': fep_results['Kd_nM'],
                    'pKd': fep_results['pKd'],
                    'uncertainty': round(fep_uncertainty, 3),
                    'weight': round(fep_precision / total_precision, 3),
                    'details': {
                        'E_vdw': fep_results['delta_E_vdw'],
                        'E_elec': fep_results['delta_E_elec'],
                        'E_hbond': fep_results['delta_E_hbond'],
                        'G_solv': fep_results['delta_G_solv'],
                        'G_conf': fep_results['delta_G_conf']
                    }
                },
                'ml': {
                    'dG': round(ml_dG, 3),
                    'Kd_nM': round(np.exp(ml_dG / RT) * 1e9, 3),
                    'pKd': round(-np.log10(np.exp(ml_dG / RT)), 3),
                    'uncertainty': round(ml_unc, 3),
                    'weight': round(ml_precision / total_precision, 3)
                }
            }

            # Add feature importance
            feature_names = self.feature_extractor.get_feature_names()
            feature_importance = self.ml_predictor.get_feature_importance(feature_names)
            result['feature_importance'] = dict(list(feature_importance.items())[:10])  # Top 10

        return result

    def predict_with_consensus(
        self,
        interactions: Dict[str, List],
        binding_site: List[Dict],
        ligand_residue,
        structure
    ) -> Dict[str, float]:
        """
        Predict using multiple methods and report consensus

        Args:
            interactions: Dictionary of protein-ligand interactions
            binding_site: List of binding site residues
            ligand_residue: BioPython residue object
            structure: BioPython structure object

        Returns:
            Dictionary with consensus prediction and all method results
        """
        # Get hybrid prediction
        hybrid_result = self.predict_binding_affinity(
            interactions,
            binding_site,
            ligand_residue,
            structure,
            return_components=True
        )

        # Get simple empirical scoring
        empirical_result = estimate_binding_affinity_from_interactions(interactions)

        # Calculate consensus
        predictions = [
            hybrid_result['hybrid_dG'],
            empirical_result['estimated_dG']
        ]

        consensus_dG = np.median(predictions)
        prediction_std = np.std(predictions)

        # Agreement score
        agreement = 1.0 - min(prediction_std / 5.0, 1.0)  # Normalized

        return {
            'consensus_dG': round(consensus_dG, 3),
            'consensus_Kd_nM': round(np.exp(consensus_dG / 0.593) * 1e9, 3),
            'agreement_score': round(agreement * 100, 1),
            'prediction_std': round(prediction_std, 3),
            'methods': {
                'hybrid': hybrid_result,
                'empirical': empirical_result
            }
        }

    def predict_relative_affinity(
        self,
        ligand_A_data: Tuple,
        ligand_B_data: Tuple
    ) -> Dict[str, float]:
        """
        Predict relative binding affinity between two ligands

        Args:
            ligand_A_data: (interactions, binding_site, ligand_residue, structure) for A
            ligand_B_data: (interactions, binding_site, ligand_residue, structure) for B

        Returns:
            Dictionary with relative affinity predictions
        """
        interactions_A, binding_site_A, ligand_A, structure_A = ligand_A_data
        interactions_B, binding_site_B, ligand_B, structure_B = ligand_B_data

        # Predict absolute affinities
        result_A = self.predict_binding_affinity(
            interactions_A,
            binding_site_A,
            ligand_A,
            structure_A,
            return_components=False
        )

        result_B = self.predict_binding_affinity(
            interactions_B,
            binding_site_B,
            ligand_B,
            structure_B,
            return_components=False
        )

        # Calculate relative metrics
        ddG = result_B['hybrid_dG'] - result_A['hybrid_dG']
        Kd_ratio = result_B['hybrid_Kd_nM'] / result_A['hybrid_Kd_nM']

        # Propagate uncertainty
        combined_uncertainty = np.sqrt(
            result_A['uncertainty']**2 + result_B['uncertainty']**2
        )

        return {
            'ligand_A': {
                'dG': result_A['hybrid_dG'],
                'Kd_nM': result_A['hybrid_Kd_nM'],
                'pKd': result_A['hybrid_pKd']
            },
            'ligand_B': {
                'dG': result_B['hybrid_dG'],
                'Kd_nM': result_B['hybrid_Kd_nM'],
                'pKd': result_B['hybrid_pKd']
            },
            'relative': {
                'ddG': round(ddG, 3),
                'Kd_ratio': round(Kd_ratio, 3),
                'fold_change': round(1.0 / Kd_ratio if Kd_ratio > 0 else 0, 2),
                'uncertainty': round(combined_uncertainty, 3),
                'preferred': 'A' if ddG > 0 else 'B'
            }
        }

    def predict_mutation_effect(
        self,
        wild_type_data: Tuple,
        mutant_data: Tuple
    ) -> Dict[str, float]:
        """
        Predict effect of mutation on binding affinity

        Args:
            wild_type_data: Data for wild-type complex
            mutant_data: Data for mutant complex

        Returns:
            Dictionary with mutation effect predictions
        """
        return self.predict_relative_affinity(wild_type_data, mutant_data)

    def _calculate_confidence(
        self,
        fep_uncertainty: float,
        ml_uncertainty: float,
        interactions: Dict[str, List],
        binding_site: List[Dict]
    ) -> float:
        """
        Calculate confidence score for prediction

        Args:
            fep_uncertainty: FEP prediction uncertainty
            ml_uncertainty: ML prediction uncertainty
            interactions: Interaction dictionary
            binding_site: Binding site residues

        Returns:
            Confidence score (0-100%)
        """
        # Base confidence from uncertainty
        avg_uncertainty = (fep_uncertainty + ml_uncertainty) / 2
        uncertainty_confidence = max(0, 100 - (avg_uncertainty / 5.0) * 100)

        # Data quality score
        n_interactions = sum(len(v) for v in interactions.values())
        n_binding_residues = len(binding_site)

        data_quality = min(100, (n_interactions * 5 + n_binding_residues * 2))

        # Model agreement
        uncertainty_diff = abs(fep_uncertainty - ml_uncertainty)
        agreement = max(0, 100 - (uncertainty_diff / 3.0) * 100)

        # Weighted combination
        confidence = (
            0.4 * uncertainty_confidence +
            0.3 * data_quality +
            0.3 * agreement
        )

        return confidence

    def explain_prediction(
        self,
        prediction_result: Dict[str, float]
    ) -> Dict[str, str]:
        """
        Generate human-readable explanation of prediction

        Args:
            prediction_result: Result from predict_binding_affinity

        Returns:
            Dictionary with explanation text
        """
        dG = prediction_result['hybrid_dG']
        Kd_nM = prediction_result['hybrid_Kd_nM']
        confidence = prediction_result['confidence']

        # Classify binding strength
        if dG < -12:
            strength = "very strong"
            classification = "picomolar to low nanomolar"
        elif dG < -10:
            strength = "strong"
            classification = "nanomolar"
        elif dG < -8:
            strength = "moderate"
            classification = "high nanomolar to low micromolar"
        elif dG < -6:
            strength = "weak"
            classification = "micromolar"
        else:
            strength = "very weak"
            classification = "high micromolar to millimolar"

        explanation = {
            'summary': f"Predicted {strength} binding ({classification} affinity)",
            'details': f"ΔG = {dG:.2f} kcal/mol, Kd = {Kd_nM:.2f} nM",
            'confidence_text': self._confidence_text(confidence),
            'reliability': self._reliability_text(prediction_result)
        }

        if 'components' in prediction_result:
            fep_dG = prediction_result['components']['fep']['dG']
            ml_dG = prediction_result['components']['ml']['dG']

            agreement_diff = abs(fep_dG - ml_dG)

            if agreement_diff < 1.0:
                agreement_text = "Excellent agreement between physics-based and ML predictions"
            elif agreement_diff < 2.0:
                agreement_text = "Good agreement between physics-based and ML predictions"
            elif agreement_diff < 3.0:
                agreement_text = "Moderate agreement between methods"
            else:
                agreement_text = "Significant disagreement between methods - interpret with caution"

            explanation['model_agreement'] = agreement_text

        return explanation

    def _confidence_text(self, confidence: float) -> str:
        """Generate confidence description"""
        if confidence >= 80:
            return "High confidence"
        elif confidence >= 60:
            return "Moderate confidence"
        elif confidence >= 40:
            return "Low confidence"
        else:
            return "Very low confidence - use with caution"

    def _reliability_text(self, result: Dict) -> str:
        """Generate reliability assessment"""
        uncertainty = result['uncertainty']

        if uncertainty < 1.0:
            return "Highly reliable prediction (uncertainty < 1 kcal/mol)"
        elif uncertainty < 2.0:
            return "Reliable prediction (typical uncertainty for hybrid methods)"
        elif uncertainty < 3.0:
            return "Moderately reliable (higher uncertainty)"
        else:
            return "Limited reliability (high uncertainty)"


def batch_predict(
    predictor: HybridAffinityPredictor,
    ligand_data_list: List[Tuple]
) -> List[Dict[str, float]]:
    """
    Predict binding affinity for multiple ligands

    Args:
        predictor: HybridAffinityPredictor instance
        ligand_data_list: List of (interactions, binding_site, ligand, structure) tuples

    Returns:
        List of prediction results
    """
    results = []

    for ligand_data in ligand_data_list:
        interactions, binding_site, ligand, structure = ligand_data

        try:
            result = predictor.predict_binding_affinity(
                interactions,
                binding_site,
                ligand,
                structure,
                return_components=True
            )
            results.append(result)
        except Exception as e:
            results.append({
                'error': str(e),
                'hybrid_dG': None,
                'hybrid_Kd_nM': None
            })

    return results
