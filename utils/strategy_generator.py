"""
Development Strategy Generator

Generates detailed development strategies and recommendations
based on clinical trial predictions
"""

from typing import Dict, List, Any


class StrategyGenerator:
    """
    Generates development strategies for drug candidates
    """

    @staticmethod
    def generate_development_timeline(
        predictions: Dict[str, Any],
        disease_area: str
    ) -> Dict[str, Any]:
        """
        Generate estimated development timeline
        """
        # Base timelines (in months)
        base_timeline = {
            'preclinical': 24,
            'phase_1': 12,
            'phase_2': 24,
            'phase_3': 36,
            'review': 12
        }

        # Disease-specific modifiers
        disease_modifiers = {
            'oncology': {'phase_1': 1.1, 'phase_2': 1.2, 'phase_3': 1.3},
            'rare_disease': {'phase_1': 0.9, 'phase_2': 0.8, 'phase_3': 0.7},
            'infectious_disease': {'phase_1': 1.0, 'phase_2': 1.1, 'phase_3': 1.2},
            'cardiovascular': {'phase_1': 1.0, 'phase_2': 1.2, 'phase_3': 1.4},
            'neurology': {'phase_1': 1.1, 'phase_2': 1.3, 'phase_3': 1.5},
        }

        modifier = disease_modifiers.get(disease_area, {'phase_1': 1.0, 'phase_2': 1.0, 'phase_3': 1.0})

        # Adjust based on success probability (lower prob = might need more time)
        phase_1_prob = predictions['phase_1']['probability']
        phase_2_prob = predictions['phase_2']['probability']
        phase_3_prob = predictions['phase_3']['probability']

        timeline = {
            'preclinical_months': base_timeline['preclinical'],
            'phase_1_months': int(base_timeline['phase_1'] * modifier.get('phase_1', 1.0)),
            'phase_2_months': int(base_timeline['phase_2'] * modifier.get('phase_2', 1.0)),
            'phase_3_months': int(base_timeline['phase_3'] * modifier.get('phase_3', 1.0)),
            'review_months': base_timeline['review']
        }

        # Add buffer for lower success probabilities
        if phase_1_prob < 0.6:
            timeline['phase_1_months'] += 3
        if phase_2_prob < 0.3:
            timeline['phase_2_months'] += 6
        if phase_3_prob < 0.5:
            timeline['phase_3_months'] += 9

        # Calculate totals
        timeline['total_months'] = sum([
            timeline['preclinical_months'],
            timeline['phase_1_months'],
            timeline['phase_2_months'],
            timeline['phase_3_months'],
            timeline['review_months']
        ])
        timeline['total_years'] = round(timeline['total_months'] / 12, 1)

        # Add milestones
        current_month = 0
        milestones = []

        milestones.append({
            'month': current_month,
            'milestone': 'Start Preclinical Development',
            'phase': 'Preclinical'
        })

        current_month += timeline['preclinical_months']
        milestones.append({
            'month': current_month,
            'milestone': 'IND Filing',
            'phase': 'Regulatory'
        })

        current_month += 3  # IND review
        milestones.append({
            'month': current_month,
            'milestone': 'Phase I Initiation',
            'phase': 'Phase I'
        })

        current_month += timeline['phase_1_months']
        milestones.append({
            'month': current_month,
            'milestone': 'Phase II Initiation',
            'phase': 'Phase II'
        })

        current_month += timeline['phase_2_months']
        milestones.append({
            'month': current_month,
            'milestone': 'Phase III Initiation',
            'phase': 'Phase III'
        })

        current_month += timeline['phase_3_months']
        milestones.append({
            'month': current_month,
            'milestone': 'NDA/BLA Filing',
            'phase': 'Regulatory'
        })

        current_month += timeline['review_months']
        milestones.append({
            'month': current_month,
            'milestone': 'Potential Approval',
            'phase': 'Approval'
        })

        timeline['milestones'] = milestones

        return timeline

    @staticmethod
    def estimate_development_cost(
        predictions: Dict[str, Any],
        disease_area: str
    ) -> Dict[str, Any]:
        """
        Estimate development costs in millions USD
        """
        # Base costs by phase (in millions USD)
        base_costs = {
            'preclinical': 5.0,
            'phase_1': 15.0,
            'phase_2': 35.0,
            'phase_3': 150.0,
            'review': 10.0
        }

        # Disease-specific cost modifiers
        disease_cost_modifiers = {
            'oncology': 1.3,
            'neurology': 1.4,
            'cardiovascular': 1.2,
            'rare_disease': 0.8,
            'infectious_disease': 1.0,
            'metabolic': 1.1,
            'immunology': 1.2,
            'other': 1.0
        }

        modifier = disease_cost_modifiers.get(disease_area, 1.0)

        # Calculate costs
        costs = {
            'preclinical_cost': base_costs['preclinical'] * modifier,
            'phase_1_cost': base_costs['phase_1'] * modifier,
            'phase_2_cost': base_costs['phase_2'] * modifier,
            'phase_3_cost': base_costs['phase_3'] * modifier,
            'review_cost': base_costs['review']
        }

        # Calculate expected costs accounting for failure
        phase_1_prob = predictions['phase_1']['probability']
        phase_2_prob = predictions['phase_2']['probability']
        phase_3_prob = predictions['phase_3']['probability']

        # Expected cost = cost * (probability of reaching that phase)
        costs['expected_phase_1_cost'] = costs['phase_1_cost']  # Always attempt Phase I
        costs['expected_phase_2_cost'] = costs['phase_2_cost'] * phase_1_prob
        costs['expected_phase_3_cost'] = costs['phase_3_cost'] * phase_1_prob * phase_2_prob
        costs['expected_review_cost'] = costs['review_cost'] * phase_1_prob * phase_2_prob * phase_3_prob

        costs['total_cost_if_successful'] = sum([
            costs['preclinical_cost'],
            costs['phase_1_cost'],
            costs['phase_2_cost'],
            costs['phase_3_cost'],
            costs['review_cost']
        ])

        costs['expected_total_cost'] = sum([
            costs['preclinical_cost'],
            costs['expected_phase_1_cost'],
            costs['expected_phase_2_cost'],
            costs['expected_phase_3_cost'],
            costs['expected_review_cost']
        ])

        # Round values
        for key in costs:
            costs[key] = round(costs[key], 1)

        return costs

    @staticmethod
    def generate_risk_mitigation_plan(
        risk_factors: List[Dict[str, str]]
    ) -> List[Dict[str, Any]]:
        """
        Generate specific mitigation strategies for identified risks
        """
        mitigation_plans = []

        for risk in risk_factors:
            category = risk['category']
            risk_type = risk['risk']
            impact = risk['impact']

            plan = {
                'risk': risk_type,
                'category': category,
                'impact': impact,
                'mitigation_strategies': []
            }

            # Drug Property Risks
            if 'High Molecular Weight' in risk_type:
                plan['mitigation_strategies'] = [
                    'Consider prodrug strategies to improve absorption',
                    'Evaluate alternative formulations (e.g., nanoparticles)',
                    'Assess intravenous or subcutaneous delivery routes'
                ]

            elif 'High Lipophilicity' in risk_type:
                plan['mitigation_strategies'] = [
                    'Develop improved formulations to enhance solubility',
                    'Consider chemical modifications to reduce LogP',
                    'Implement advanced dissolution testing early'
                ]

            # Efficacy Risks
            elif 'Low Potency' in risk_type:
                plan['mitigation_strategies'] = [
                    'Optimize lead compound for improved potency',
                    'Evaluate higher dose levels in preclinical studies',
                    'Consider combination therapy approaches',
                    'Delay clinical development until improved analogs available'
                ]

            elif 'Poor Selectivity' in risk_type:
                plan['mitigation_strategies'] = [
                    'Conduct comprehensive off-target profiling',
                    'Implement careful dose escalation in Phase I',
                    'Monitor for potential off-target adverse events',
                    'Consider structural modifications for improved selectivity'
                ]

            # Safety Risks
            elif 'Genotoxicity' in risk_type:
                plan['mitigation_strategies'] = [
                    'Conduct follow-up genotoxicity studies to understand mechanism',
                    'Evaluate risk-benefit in life-threatening indications only',
                    'Implement extensive preclinical carcinogenicity studies',
                    'Consider alternative compounds if possible'
                ]

            elif 'Cardiotoxicity' in risk_type:
                plan['mitigation_strategies'] = [
                    'Implement comprehensive cardiac safety monitoring (QTc)',
                    'Use cardiac biomarkers in clinical trials',
                    'Consider dose limitations to reduce cardiac exposure',
                    'Evaluate structural modifications to improve hERG margin'
                ]

            elif 'Narrow Therapeutic Window' in risk_type:
                plan['mitigation_strategies'] = [
                    'Implement therapeutic drug monitoring in trials',
                    'Develop controlled-release formulations',
                    'Use conservative starting doses with careful escalation',
                    'Consider biomarker-guided dosing strategies'
                ]

            mitigation_plans.append(plan)

        return mitigation_plans

    @staticmethod
    def generate_trial_design_recommendations(
        predictions: Dict[str, Any],
        disease_area: str,
        target_class: str
    ) -> Dict[str, List[str]]:
        """
        Generate trial design recommendations for each phase
        """
        recommendations = {
            'phase_1': [],
            'phase_2': [],
            'phase_3': []
        }

        phase_1_prob = predictions['phase_1']['probability']
        phase_2_prob = predictions['phase_2']['probability']
        phase_3_prob = predictions['phase_3']['probability']

        # Phase I recommendations
        recommendations['phase_1'].append('Single ascending dose (SAD) followed by multiple ascending dose (MAD)')
        recommendations['phase_1'].append('Food effect study if oral formulation')

        if phase_1_prob < 0.6:
            recommendations['phase_1'].append('Extended safety monitoring and frequent PK sampling')
            recommendations['phase_1'].append('Conservative dose escalation with small cohorts')

        if disease_area == 'oncology':
            recommendations['phase_1'].append('Include dose expansion cohort for preliminary efficacy')

        # Phase II recommendations
        recommendations['phase_2'].append('Randomized, double-blind, placebo-controlled design')

        if phase_2_prob < 0.3:
            recommendations['phase_2'].append('Implement adaptive design with interim analysis')
            recommendations['phase_2'].append('Use biomarkers for patient enrichment')
            recommendations['phase_2'].append('Consider seamless Phase IIb/III design')
        else:
            recommendations['phase_2'].append('Traditional Phase IIa (POC) followed by Phase IIb (dose ranging)')

        if disease_area in ['oncology', 'neurology']:
            recommendations['phase_2'].append('Include biomarker-driven patient stratification')

        # Phase III recommendations
        recommendations['phase_3'].append('Large-scale, pivotal, randomized controlled trials')
        recommendations['phase_3'].append('Use clinically meaningful endpoints approved by regulators')

        if phase_3_prob < 0.5:
            recommendations['phase_3'].append('Consider adaptive design elements (sample size re-estimation)')
            recommendations['phase_3'].append('Plan for interim efficacy analysis with pre-specified stopping rules')

        if disease_area == 'rare_disease':
            recommendations['phase_3'].append('Consider natural history studies as external controls')

        recommendations['phase_3'].append('Include long-term safety extension study')
        recommendations['phase_3'].append('Plan for post-marketing commitment studies')

        return recommendations

    @staticmethod
    def generate_regulatory_strategy(
        predictions: Dict[str, Any],
        disease_area: str
    ) -> Dict[str, Any]:
        """
        Generate regulatory strategy recommendations
        """
        strategy = {
            'pathway': 'Standard',
            'designations': [],
            'key_meetings': [],
            'recommendations': []
        }

        overall_prob = predictions['overall']['probability']

        # Determine pathway
        if disease_area == 'rare_disease':
            strategy['pathway'] = 'Orphan Drug Pathway'
            strategy['designations'].append({
                'designation': 'Orphan Drug Designation',
                'benefits': '7-year market exclusivity, tax credits, fee waivers'
            })

        if overall_prob < 0.15:
            strategy['recommendations'].append(
                'Consider regulatory incentives (e.g., Fast Track, Breakthrough Therapy)'
            )

        # Key meetings
        strategy['key_meetings'] = [
            {
                'meeting': 'Pre-IND Meeting',
                'timing': 'Before IND filing',
                'purpose': 'Discuss preclinical package and Phase I design'
            },
            {
                'meeting': 'End of Phase II Meeting',
                'timing': 'After Phase IIb completion',
                'purpose': 'Align on Phase III design and primary endpoints'
            }
        ]

        if disease_area in ['oncology', 'rare_disease', 'infectious_disease']:
            strategy['key_meetings'].append({
                'meeting': 'Breakthrough Therapy Designation Meeting',
                'timing': 'After Phase I or early Phase II data',
                'purpose': 'Discuss potential for breakthrough designation'
            })

        # General recommendations
        strategy['recommendations'].append('Engage with FDA/EMA early and often')
        strategy['recommendations'].append('Prepare comprehensive briefing documents for all meetings')

        if disease_area == 'rare_disease':
            strategy['recommendations'].append('Leverage patient advocacy groups for natural history data')

        strategy['recommendations'].append('Plan for parallel FDA and EMA submissions')

        return strategy

    @staticmethod
    def generate_comprehensive_strategy(
        predictions: Dict[str, Any],
        disease_area: str,
        target_class: str,
        risk_factors: List[Dict[str, str]]
    ) -> Dict[str, Any]:
        """
        Generate comprehensive development strategy
        """
        return {
            'timeline': StrategyGenerator.generate_development_timeline(predictions, disease_area),
            'cost_estimates': StrategyGenerator.estimate_development_cost(predictions, disease_area),
            'risk_mitigation': StrategyGenerator.generate_risk_mitigation_plan(risk_factors),
            'trial_design': StrategyGenerator.generate_trial_design_recommendations(
                predictions, disease_area, target_class
            ),
            'regulatory_strategy': StrategyGenerator.generate_regulatory_strategy(
                predictions, disease_area
            )
        }
