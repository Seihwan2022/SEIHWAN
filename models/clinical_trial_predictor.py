"""
Clinical Trial Success Prediction Model

Predicts Phase I/II/III success rates based on preclinical data
"""

import numpy as np
from typing import Dict, List, Tuple, Any
import json


class ClinicalTrialPredictor:
    """
    Machine learning-based predictor for clinical trial success rates

    Features considered:
    - Drug properties (molecular weight, lipophilicity, etc.)
    - Preclinical efficacy data
    - Toxicity profiles
    - Target class and mechanism of action
    - Disease indication
    """

    def __init__(self):
        # Base success rates by phase (historical averages)
        self.base_rates = {
            'phase_1': 0.63,  # 63% Phase I success
            'phase_2': 0.31,  # 31% Phase II success
            'phase_3': 0.58,  # 58% Phase III success
            'overall': 0.115  # 11.5% overall success
        }

        # Disease area modifiers
        self.disease_modifiers = {
            'oncology': {'phase_1': -0.05, 'phase_2': -0.10, 'phase_3': -0.08},
            'cardiovascular': {'phase_1': 0.02, 'phase_2': 0.03, 'phase_3': 0.05},
            'neurology': {'phase_1': -0.03, 'phase_2': -0.15, 'phase_3': -0.12},
            'infectious_disease': {'phase_1': 0.05, 'phase_2': 0.08, 'phase_3': 0.10},
            'metabolic': {'phase_1': 0.01, 'phase_2': 0.02, 'phase_3': 0.03},
            'rare_disease': {'phase_1': 0.08, 'phase_2': 0.12, 'phase_3': 0.15},
            'immunology': {'phase_1': 0.00, 'phase_2': -0.05, 'phase_3': -0.03},
            'other': {'phase_1': 0.00, 'phase_2': 0.00, 'phase_3': 0.00}
        }

        # Target class modifiers
        self.target_modifiers = {
            'gpcr': 0.05,
            'kinase': 0.03,
            'ion_channel': 0.02,
            'nuclear_receptor': 0.04,
            'protease': 0.01,
            'unknown': -0.05,
            'other': 0.00
        }

    def calculate_drug_property_score(self, properties: Dict[str, float]) -> float:
        """
        Calculate score based on drug-likeness properties

        Lipinski's Rule of Five and other drug-like properties
        """
        score = 1.0

        # Molecular weight (optimal: 300-500 Da)
        mw = properties.get('molecular_weight', 400)
        if mw < 200:
            score *= 0.7
        elif mw > 600:
            score *= 0.8
        elif 300 <= mw <= 500:
            score *= 1.1

        # LogP (lipophilicity, optimal: 2-3)
        logp = properties.get('logp', 2.5)
        if logp < 0:
            score *= 0.6
        elif logp > 5:
            score *= 0.7
        elif 2 <= logp <= 3:
            score *= 1.1

        # H-bond donors (optimal: <= 5)
        hbd = properties.get('h_donors', 2)
        if hbd > 5:
            score *= 0.8

        # H-bond acceptors (optimal: <= 10)
        hba = properties.get('h_acceptors', 5)
        if hba > 10:
            score *= 0.8

        # Topological polar surface area (optimal: 20-130 Å²)
        tpsa = properties.get('tpsa', 75)
        if tpsa < 20 or tpsa > 140:
            score *= 0.8

        return min(max(score, 0.5), 1.3)

    def calculate_efficacy_score(self, efficacy_data: Dict[str, Any]) -> float:
        """
        Calculate score based on preclinical efficacy
        """
        score = 1.0

        # In vitro potency (IC50/EC50)
        potency = efficacy_data.get('ic50_nm', None)
        if potency:
            if potency < 10:  # Very potent
                score *= 1.2
            elif potency < 100:  # Good potency
                score *= 1.1
            elif potency > 1000:  # Weak
                score *= 0.7

        # Selectivity ratio
        selectivity = efficacy_data.get('selectivity_ratio', 10)
        if selectivity > 100:
            score *= 1.15
        elif selectivity > 50:
            score *= 1.1
        elif selectivity < 10:
            score *= 0.8

        # In vivo efficacy (if available)
        in_vivo_response = efficacy_data.get('in_vivo_response_percent', 50)
        if in_vivo_response > 70:
            score *= 1.2
        elif in_vivo_response > 50:
            score *= 1.1
        elif in_vivo_response < 30:
            score *= 0.7

        # Pharmacokinetic properties
        oral_bioavailability = efficacy_data.get('oral_bioavailability_percent', 30)
        if oral_bioavailability > 50:
            score *= 1.1
        elif oral_bioavailability < 20:
            score *= 0.9

        return min(max(score, 0.5), 1.4)

    def calculate_toxicity_score(self, toxicity_data: Dict[str, Any]) -> float:
        """
        Calculate score based on preclinical toxicity
        Lower toxicity = higher score
        """
        score = 1.0

        # Therapeutic index
        therapeutic_index = toxicity_data.get('therapeutic_index', 10)
        if therapeutic_index > 100:
            score *= 1.2
        elif therapeutic_index > 50:
            score *= 1.15
        elif therapeutic_index < 10:
            score *= 0.7

        # Genotoxicity
        if toxicity_data.get('genotoxic', False):
            score *= 0.5

        # Cardiotoxicity (hERG inhibition)
        herg_ic50 = toxicity_data.get('herg_ic50_um', 10)
        if herg_ic50 < 1:
            score *= 0.6
        elif herg_ic50 > 30:
            score *= 1.1

        # Hepatotoxicity markers
        hepatotoxicity = toxicity_data.get('hepatotoxicity_risk', 'low')
        if hepatotoxicity == 'low':
            score *= 1.1
        elif hepatotoxicity == 'high':
            score *= 0.6

        # NOAEL (No Observed Adverse Effect Level)
        noael = toxicity_data.get('noael_mg_kg', 100)
        if noael > 500:
            score *= 1.15
        elif noael < 50:
            score *= 0.8

        return min(max(score, 0.4), 1.3)

    def predict_phase_success(
        self,
        drug_properties: Dict[str, float],
        efficacy_data: Dict[str, Any],
        toxicity_data: Dict[str, Any],
        disease_area: str,
        target_class: str,
        additional_factors: Dict[str, Any] = None
    ) -> Dict[str, Any]:
        """
        Predict success probability for each clinical trial phase

        Returns:
            Dictionary with success probabilities and risk factors
        """
        # Calculate component scores
        property_score = self.calculate_drug_property_score(drug_properties)
        efficacy_score = self.calculate_efficacy_score(efficacy_data)
        toxicity_score = self.calculate_toxicity_score(toxicity_data)

        # Get modifiers
        disease_mod = self.disease_modifiers.get(disease_area, self.disease_modifiers['other'])
        target_mod = self.target_modifiers.get(target_class, 0.0)

        # Calculate phase-specific probabilities
        phase_1_prob = self.base_rates['phase_1'] + disease_mod['phase_1']
        phase_1_prob *= property_score * toxicity_score

        # Phase II depends more on efficacy
        phase_2_prob = self.base_rates['phase_2'] + disease_mod['phase_2']
        phase_2_prob *= efficacy_score * toxicity_score * 0.9 + property_score * 0.1

        # Phase III depends on all factors
        phase_3_prob = self.base_rates['phase_3'] + disease_mod['phase_3']
        phase_3_prob *= (efficacy_score * 0.5 + toxicity_score * 0.3 + property_score * 0.2)

        # Add target class modifier to all phases
        phase_1_prob += target_mod * 0.5
        phase_2_prob += target_mod
        phase_3_prob += target_mod

        # Apply additional factors if provided
        if additional_factors:
            if additional_factors.get('novel_mechanism', False):
                phase_2_prob += 0.05
                phase_3_prob += 0.03

            if additional_factors.get('biomarker_available', False):
                phase_2_prob += 0.08
                phase_3_prob += 0.10

            if additional_factors.get('prior_clinical_data', False):
                phase_1_prob += 0.10
                phase_2_prob += 0.12

        # Constrain probabilities to [0.05, 0.95]
        phase_1_prob = min(max(phase_1_prob, 0.05), 0.95)
        phase_2_prob = min(max(phase_2_prob, 0.05), 0.95)
        phase_3_prob = min(max(phase_3_prob, 0.05), 0.95)

        # Calculate overall success probability
        overall_prob = phase_1_prob * phase_2_prob * phase_3_prob

        # Identify risk factors
        risk_factors = self._identify_risk_factors(
            drug_properties, efficacy_data, toxicity_data,
            property_score, efficacy_score, toxicity_score
        )

        # Generate confidence intervals (simplified)
        ci_range = 0.10

        return {
            'phase_1': {
                'probability': round(phase_1_prob, 3),
                'confidence_interval': [
                    round(max(phase_1_prob - ci_range, 0.05), 3),
                    round(min(phase_1_prob + ci_range, 0.95), 3)
                ]
            },
            'phase_2': {
                'probability': round(phase_2_prob, 3),
                'confidence_interval': [
                    round(max(phase_2_prob - ci_range, 0.05), 3),
                    round(min(phase_2_prob + ci_range, 0.95), 3)
                ]
            },
            'phase_3': {
                'probability': round(phase_3_prob, 3),
                'confidence_interval': [
                    round(max(phase_3_prob - ci_range, 0.05), 3),
                    round(min(phase_3_prob + ci_range, 0.95), 3)
                ]
            },
            'overall': {
                'probability': round(overall_prob, 3),
                'confidence_interval': [
                    round(max(overall_prob - ci_range, 0.01), 3),
                    round(min(overall_prob + ci_range, 0.50), 3)
                ]
            },
            'risk_factors': risk_factors,
            'scores': {
                'drug_properties': round(property_score, 2),
                'efficacy': round(efficacy_score, 2),
                'toxicity': round(toxicity_score, 2)
            }
        }

    def _identify_risk_factors(
        self,
        drug_properties: Dict[str, float],
        efficacy_data: Dict[str, Any],
        toxicity_data: Dict[str, Any],
        property_score: float,
        efficacy_score: float,
        toxicity_score: float
    ) -> List[Dict[str, str]]:
        """
        Identify major risk factors that could impact success
        """
        risk_factors = []

        # Property-based risks
        if property_score < 0.9:
            mw = drug_properties.get('molecular_weight', 400)
            if mw > 600:
                risk_factors.append({
                    'category': 'Drug Properties',
                    'risk': 'High Molecular Weight',
                    'impact': 'Medium',
                    'description': f'MW: {mw} Da exceeds optimal range (300-500 Da)'
                })

            logp = drug_properties.get('logp', 2.5)
            if logp > 5:
                risk_factors.append({
                    'category': 'Drug Properties',
                    'risk': 'High Lipophilicity',
                    'impact': 'Medium',
                    'description': f'LogP: {logp} may cause poor solubility and PK issues'
                })

        # Efficacy-based risks
        if efficacy_score < 0.95:
            potency = efficacy_data.get('ic50_nm', None)
            if potency and potency > 1000:
                risk_factors.append({
                    'category': 'Efficacy',
                    'risk': 'Low Potency',
                    'impact': 'High',
                    'description': f'IC50: {potency} nM indicates weak target engagement'
                })

            selectivity = efficacy_data.get('selectivity_ratio', 10)
            if selectivity < 10:
                risk_factors.append({
                    'category': 'Efficacy',
                    'risk': 'Poor Selectivity',
                    'impact': 'Medium',
                    'description': f'Selectivity ratio: {selectivity}x may cause off-target effects'
                })

        # Toxicity-based risks
        if toxicity_score < 0.9:
            if toxicity_data.get('genotoxic', False):
                risk_factors.append({
                    'category': 'Safety',
                    'risk': 'Genotoxicity',
                    'impact': 'Critical',
                    'description': 'Genotoxic compounds face regulatory challenges'
                })

            herg_ic50 = toxicity_data.get('herg_ic50_um', 10)
            if herg_ic50 < 1:
                risk_factors.append({
                    'category': 'Safety',
                    'risk': 'Cardiotoxicity Risk',
                    'impact': 'High',
                    'description': f'hERG IC50: {herg_ic50} µM indicates cardiac safety concerns'
                })

            ti = toxicity_data.get('therapeutic_index', 10)
            if ti < 10:
                risk_factors.append({
                    'category': 'Safety',
                    'risk': 'Narrow Therapeutic Window',
                    'impact': 'High',
                    'description': f'Therapeutic index: {ti} limits dosing flexibility'
                })

        return risk_factors

    def generate_recommendations(
        self,
        predictions: Dict[str, Any],
        disease_area: str,
        target_class: str
    ) -> List[Dict[str, str]]:
        """
        Generate strategic recommendations based on predictions
        """
        recommendations = []

        phase_1_prob = predictions['phase_1']['probability']
        phase_2_prob = predictions['phase_2']['probability']
        phase_3_prob = predictions['phase_3']['probability']
        overall_prob = predictions['overall']['probability']

        # Overall assessment
        if overall_prob > 0.20:
            recommendations.append({
                'priority': 'High',
                'recommendation': 'Proceed with Clinical Development',
                'rationale': f'Strong overall success probability ({overall_prob:.1%}) ' +
                           'suggests favorable risk-benefit profile'
            })
        elif overall_prob > 0.10:
            recommendations.append({
                'priority': 'Medium',
                'recommendation': 'Consider Clinical Development with Risk Mitigation',
                'rationale': f'Moderate success probability ({overall_prob:.1%}) ' +
                           'warrants careful planning and risk management'
            })
        else:
            recommendations.append({
                'priority': 'Low',
                'recommendation': 'Additional Preclinical Work Recommended',
                'rationale': f'Low overall probability ({overall_prob:.1%}) ' +
                           'suggests addressing key risk factors before advancing'
            })

        # Phase-specific recommendations
        if phase_1_prob < 0.50:
            recommendations.append({
                'priority': 'High',
                'recommendation': 'Enhance Safety Profile',
                'rationale': f'Phase I probability ({phase_1_prob:.1%}) indicates ' +
                           'potential safety concerns requiring additional toxicity studies'
            })

        if phase_2_prob < 0.30:
            recommendations.append({
                'priority': 'High',
                'recommendation': 'Strengthen Efficacy Data',
                'rationale': f'Phase II probability ({phase_2_prob:.1%}) suggests ' +
                           'need for more robust preclinical efficacy data or biomarkers'
            })

            recommendations.append({
                'priority': 'Medium',
                'recommendation': 'Consider Biomarker-Driven Trial Design',
                'rationale': 'Patient stratification using biomarkers can improve Phase II success rates'
            })

        if phase_3_prob < 0.50:
            recommendations.append({
                'priority': 'Medium',
                'recommendation': 'Plan Adaptive Trial Design',
                'rationale': f'Phase III probability ({phase_3_prob:.1%}) may benefit ' +
                           'from flexible trial designs allowing mid-course adjustments'
            })

        # Risk-based recommendations
        risk_factors = predictions['risk_factors']

        critical_risks = [r for r in risk_factors if r['impact'] == 'Critical']
        if critical_risks:
            recommendations.append({
                'priority': 'Critical',
                'recommendation': 'Address Critical Safety Issues',
                'rationale': 'Critical risk factors identified that must be resolved before clinical entry'
            })

        high_risks = [r for r in risk_factors if r['impact'] == 'High']
        if len(high_risks) >= 2:
            recommendations.append({
                'priority': 'High',
                'recommendation': 'Implement Comprehensive Risk Mitigation Strategy',
                'rationale': f'{len(high_risks)} high-impact risk factors require detailed mitigation plans'
            })

        # Disease-specific recommendations
        if disease_area == 'oncology':
            recommendations.append({
                'priority': 'Medium',
                'recommendation': 'Consider Combination Therapy Strategy',
                'rationale': 'Oncology trials increasingly benefit from combination approaches'
            })
        elif disease_area == 'rare_disease':
            recommendations.append({
                'priority': 'Medium',
                'recommendation': 'Leverage Regulatory Incentives',
                'rationale': 'Orphan drug designation and accelerated pathways available for rare diseases'
            })

        return recommendations
