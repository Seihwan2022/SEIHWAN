"""
Data Processing Utilities for Clinical Trial Prediction

Handles validation, normalization, and preprocessing of preclinical data
"""

from typing import Dict, Any, Tuple, List
import json


class DataProcessor:
    """
    Processes and validates preclinical data for clinical trial prediction
    """

    @staticmethod
    def validate_drug_properties(properties: Dict[str, Any]) -> Tuple[bool, List[str]]:
        """
        Validate drug property data

        Returns:
            Tuple of (is_valid, error_messages)
        """
        errors = []
        required_fields = ['molecular_weight', 'logp']

        # Check required fields
        for field in required_fields:
            if field not in properties:
                errors.append(f"Missing required field: {field}")

        # Validate ranges
        if 'molecular_weight' in properties:
            mw = properties['molecular_weight']
            if not isinstance(mw, (int, float)) or mw <= 0:
                errors.append("Molecular weight must be a positive number")
            elif mw < 100 or mw > 2000:
                errors.append("Molecular weight outside reasonable range (100-2000 Da)")

        if 'logp' in properties:
            logp = properties['logp']
            if not isinstance(logp, (int, float)):
                errors.append("LogP must be a number")
            elif logp < -5 or logp > 10:
                errors.append("LogP outside reasonable range (-5 to 10)")

        if 'h_donors' in properties:
            if not isinstance(properties['h_donors'], int) or properties['h_donors'] < 0:
                errors.append("H-bond donors must be a non-negative integer")

        if 'h_acceptors' in properties:
            if not isinstance(properties['h_acceptors'], int) or properties['h_acceptors'] < 0:
                errors.append("H-bond acceptors must be a non-negative integer")

        if 'tpsa' in properties:
            tpsa = properties['tpsa']
            if not isinstance(tpsa, (int, float)) or tpsa < 0:
                errors.append("TPSA must be a non-negative number")

        return len(errors) == 0, errors

    @staticmethod
    def validate_efficacy_data(efficacy: Dict[str, Any]) -> Tuple[bool, List[str]]:
        """
        Validate efficacy data

        Returns:
            Tuple of (is_valid, error_messages)
        """
        errors = []

        # IC50 validation
        if 'ic50_nm' in efficacy:
            ic50 = efficacy['ic50_nm']
            if not isinstance(ic50, (int, float)) or ic50 <= 0:
                errors.append("IC50 must be a positive number")

        # Selectivity validation
        if 'selectivity_ratio' in efficacy:
            sel = efficacy['selectivity_ratio']
            if not isinstance(sel, (int, float)) or sel < 1:
                errors.append("Selectivity ratio must be >= 1")

        # In vivo response validation
        if 'in_vivo_response_percent' in efficacy:
            response = efficacy['in_vivo_response_percent']
            if not isinstance(response, (int, float)) or response < 0 or response > 100:
                errors.append("In vivo response must be between 0 and 100%")

        # Oral bioavailability validation
        if 'oral_bioavailability_percent' in efficacy:
            ba = efficacy['oral_bioavailability_percent']
            if not isinstance(ba, (int, float)) or ba < 0 or ba > 100:
                errors.append("Oral bioavailability must be between 0 and 100%")

        return len(errors) == 0, errors

    @staticmethod
    def validate_toxicity_data(toxicity: Dict[str, Any]) -> Tuple[bool, List[str]]:
        """
        Validate toxicity data

        Returns:
            Tuple of (is_valid, error_messages)
        """
        errors = []

        # Therapeutic index validation
        if 'therapeutic_index' in toxicity:
            ti = toxicity['therapeutic_index']
            if not isinstance(ti, (int, float)) or ti <= 0:
                errors.append("Therapeutic index must be a positive number")

        # hERG validation
        if 'herg_ic50_um' in toxicity:
            herg = toxicity['herg_ic50_um']
            if not isinstance(herg, (int, float)) or herg <= 0:
                errors.append("hERG IC50 must be a positive number")

        # Genotoxicity validation
        if 'genotoxic' in toxicity:
            if not isinstance(toxicity['genotoxic'], bool):
                errors.append("Genotoxic must be true or false")

        # Hepatotoxicity validation
        if 'hepatotoxicity_risk' in toxicity:
            valid_levels = ['low', 'medium', 'high']
            if toxicity['hepatotoxicity_risk'] not in valid_levels:
                errors.append(f"Hepatotoxicity risk must be one of: {', '.join(valid_levels)}")

        # NOAEL validation
        if 'noael_mg_kg' in toxicity:
            noael = toxicity['noael_mg_kg']
            if not isinstance(noael, (int, float)) or noael <= 0:
                errors.append("NOAEL must be a positive number")

        return len(errors) == 0, errors

    @staticmethod
    def validate_disease_area(disease_area: str) -> Tuple[bool, str]:
        """
        Validate disease area

        Returns:
            Tuple of (is_valid, error_message)
        """
        valid_areas = [
            'oncology', 'cardiovascular', 'neurology', 'infectious_disease',
            'metabolic', 'rare_disease', 'immunology', 'other'
        ]

        if disease_area not in valid_areas:
            return False, f"Invalid disease area. Must be one of: {', '.join(valid_areas)}"

        return True, ""

    @staticmethod
    def validate_target_class(target_class: str) -> Tuple[bool, str]:
        """
        Validate target class

        Returns:
            Tuple of (is_valid, error_message)
        """
        valid_targets = [
            'gpcr', 'kinase', 'ion_channel', 'nuclear_receptor',
            'protease', 'unknown', 'other'
        ]

        if target_class not in valid_targets:
            return False, f"Invalid target class. Must be one of: {', '.join(valid_targets)}"

        return True, ""

    @staticmethod
    def validate_input_data(data: Dict[str, Any]) -> Tuple[bool, List[str]]:
        """
        Validate all input data for clinical trial prediction

        Returns:
            Tuple of (is_valid, error_messages)
        """
        all_errors = []

        # Check required top-level fields
        required_fields = ['drug_properties', 'efficacy_data', 'toxicity_data',
                          'disease_area', 'target_class']

        for field in required_fields:
            if field not in data:
                all_errors.append(f"Missing required field: {field}")

        if all_errors:
            return False, all_errors

        # Validate each component
        valid, errors = DataProcessor.validate_drug_properties(data['drug_properties'])
        all_errors.extend(errors)

        valid, errors = DataProcessor.validate_efficacy_data(data['efficacy_data'])
        all_errors.extend(errors)

        valid, errors = DataProcessor.validate_toxicity_data(data['toxicity_data'])
        all_errors.extend(errors)

        valid, error = DataProcessor.validate_disease_area(data['disease_area'])
        if not valid:
            all_errors.append(error)

        valid, error = DataProcessor.validate_target_class(data['target_class'])
        if not valid:
            all_errors.append(error)

        return len(all_errors) == 0, all_errors

    @staticmethod
    def normalize_input_data(data: Dict[str, Any]) -> Dict[str, Any]:
        """
        Normalize and add default values to input data
        """
        normalized = data.copy()

        # Add defaults for drug properties
        if 'drug_properties' in normalized:
            props = normalized['drug_properties']
            props.setdefault('h_donors', 2)
            props.setdefault('h_acceptors', 5)
            props.setdefault('tpsa', 75)

        # Add defaults for efficacy data
        if 'efficacy_data' in normalized:
            eff = normalized['efficacy_data']
            eff.setdefault('selectivity_ratio', 10)
            eff.setdefault('in_vivo_response_percent', 50)
            eff.setdefault('oral_bioavailability_percent', 30)

        # Add defaults for toxicity data
        if 'toxicity_data' in normalized:
            tox = normalized['toxicity_data']
            tox.setdefault('therapeutic_index', 10)
            tox.setdefault('genotoxic', False)
            tox.setdefault('herg_ic50_um', 10)
            tox.setdefault('hepatotoxicity_risk', 'low')
            tox.setdefault('noael_mg_kg', 100)

        # Add defaults for additional factors
        if 'additional_factors' not in normalized:
            normalized['additional_factors'] = {}

        return normalized

    @staticmethod
    def get_example_data() -> Dict[str, Any]:
        """
        Get example input data for testing
        """
        return {
            'compound_name': 'Example Compound A',
            'drug_properties': {
                'molecular_weight': 425.5,
                'logp': 2.8,
                'h_donors': 3,
                'h_acceptors': 6,
                'tpsa': 85.2
            },
            'efficacy_data': {
                'ic50_nm': 25,
                'selectivity_ratio': 150,
                'in_vivo_response_percent': 65,
                'oral_bioavailability_percent': 45
            },
            'toxicity_data': {
                'therapeutic_index': 85,
                'genotoxic': False,
                'herg_ic50_um': 25,
                'hepatotoxicity_risk': 'low',
                'noael_mg_kg': 250
            },
            'disease_area': 'oncology',
            'target_class': 'kinase',
            'additional_factors': {
                'novel_mechanism': True,
                'biomarker_available': True,
                'prior_clinical_data': False
            }
        }

    @staticmethod
    def get_field_descriptions() -> Dict[str, str]:
        """
        Get descriptions for all input fields
        """
        return {
            'molecular_weight': 'Molecular weight in Daltons (Da). Optimal range: 300-500 Da',
            'logp': 'Lipophilicity (partition coefficient). Optimal range: 2-3',
            'h_donors': 'Number of hydrogen bond donors. Optimal: ≤5',
            'h_acceptors': 'Number of hydrogen bond acceptors. Optimal: ≤10',
            'tpsa': 'Topological polar surface area in Ų. Optimal: 20-130 Ų',
            'ic50_nm': 'Half-maximal inhibitory concentration in nanomolar (nM). Lower is better',
            'selectivity_ratio': 'Target selectivity ratio. Higher indicates better selectivity',
            'in_vivo_response_percent': 'In vivo efficacy response rate (%)',
            'oral_bioavailability_percent': 'Oral bioavailability (%)',
            'therapeutic_index': 'Ratio of toxic dose to effective dose. Higher is safer',
            'genotoxic': 'Indicates genotoxic potential (true/false)',
            'herg_ic50_um': 'hERG channel inhibition IC50 in micromolar (µM). Higher is safer',
            'hepatotoxicity_risk': 'Hepatotoxicity risk level: low, medium, or high',
            'noael_mg_kg': 'No Observed Adverse Effect Level in mg/kg. Higher is better',
            'disease_area': 'Therapeutic area: oncology, cardiovascular, neurology, etc.',
            'target_class': 'Drug target class: GPCR, kinase, ion channel, etc.',
            'novel_mechanism': 'Novel mechanism of action (true/false)',
            'biomarker_available': 'Biomarker available for patient selection (true/false)',
            'prior_clinical_data': 'Prior clinical data available (true/false)'
        }
