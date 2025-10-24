"""
Test Suite for Clinical Trial Prediction System
"""

import sys
import json
from models.clinical_trial_predictor import ClinicalTrialPredictor
from utils.data_processor import DataProcessor
from utils.strategy_generator import StrategyGenerator


def test_data_validation():
    """Test data validation functions"""
    print("\n=== Testing Data Validation ===")

    # Test valid drug properties
    valid_props = {
        'molecular_weight': 400.0,
        'logp': 2.5
    }
    is_valid, errors = DataProcessor.validate_drug_properties(valid_props)
    assert is_valid, f"Valid properties failed: {errors}"
    print("✓ Valid drug properties passed")

    # Test invalid drug properties
    invalid_props = {
        'molecular_weight': -100,  # Invalid: negative
        'logp': 'not_a_number'  # Invalid: not a number
    }
    is_valid, errors = DataProcessor.validate_drug_properties(invalid_props)
    assert not is_valid, "Invalid properties should fail"
    assert len(errors) > 0, "Should have error messages"
    print("✓ Invalid drug properties correctly rejected")

    # Test disease area validation
    is_valid, error = DataProcessor.validate_disease_area('oncology')
    assert is_valid, "Valid disease area should pass"
    print("✓ Valid disease area passed")

    is_valid, error = DataProcessor.validate_disease_area('invalid_area')
    assert not is_valid, "Invalid disease area should fail"
    print("✓ Invalid disease area correctly rejected")

    print("✓ All validation tests passed!")


def test_predictor_basic():
    """Test basic prediction functionality"""
    print("\n=== Testing Basic Prediction ===")

    predictor = ClinicalTrialPredictor()

    # Get example data
    example_data = DataProcessor.get_example_data()

    # Normalize data
    normalized = DataProcessor.normalize_input_data(example_data)

    # Make prediction
    predictions = predictor.predict_phase_success(
        drug_properties=normalized['drug_properties'],
        efficacy_data=normalized['efficacy_data'],
        toxicity_data=normalized['toxicity_data'],
        disease_area=normalized['disease_area'],
        target_class=normalized['target_class'],
        additional_factors=normalized.get('additional_factors', {})
    )

    # Verify predictions structure
    assert 'phase_1' in predictions
    assert 'phase_2' in predictions
    assert 'phase_3' in predictions
    assert 'overall' in predictions
    assert 'risk_factors' in predictions
    assert 'scores' in predictions

    # Verify probability ranges
    for phase in ['phase_1', 'phase_2', 'phase_3', 'overall']:
        prob = predictions[phase]['probability']
        assert 0.0 <= prob <= 1.0, f"{phase} probability out of range: {prob}"
        print(f"✓ {phase} probability: {prob:.1%}")

    # Verify scores
    for score_name, score_value in predictions['scores'].items():
        assert score_value > 0, f"{score_name} score should be positive"
        print(f"✓ {score_name} score: {score_value:.2f}")

    print("✓ Basic prediction test passed!")

    return predictions


def test_recommendations():
    """Test recommendation generation"""
    print("\n=== Testing Recommendations ===")

    predictor = ClinicalTrialPredictor()
    example_data = DataProcessor.get_example_data()
    normalized = DataProcessor.normalize_input_data(example_data)

    predictions = predictor.predict_phase_success(
        drug_properties=normalized['drug_properties'],
        efficacy_data=normalized['efficacy_data'],
        toxicity_data=normalized['toxicity_data'],
        disease_area=normalized['disease_area'],
        target_class=normalized['target_class'],
        additional_factors=normalized.get('additional_factors', {})
    )

    # Generate recommendations
    recommendations = predictor.generate_recommendations(
        predictions,
        normalized['disease_area'],
        normalized['target_class']
    )

    assert len(recommendations) > 0, "Should generate recommendations"
    print(f"✓ Generated {len(recommendations)} recommendations")

    for rec in recommendations:
        assert 'priority' in rec
        assert 'recommendation' in rec
        assert 'rationale' in rec
        print(f"  - [{rec['priority']}] {rec['recommendation']}")

    print("✓ Recommendations test passed!")


def test_strategy_generation():
    """Test development strategy generation"""
    print("\n=== Testing Strategy Generation ===")

    predictor = ClinicalTrialPredictor()
    example_data = DataProcessor.get_example_data()
    normalized = DataProcessor.normalize_input_data(example_data)

    predictions = predictor.predict_phase_success(
        drug_properties=normalized['drug_properties'],
        efficacy_data=normalized['efficacy_data'],
        toxicity_data=normalized['toxicity_data'],
        disease_area=normalized['disease_area'],
        target_class=normalized['target_class'],
        additional_factors=normalized.get('additional_factors', {})
    )

    # Generate comprehensive strategy
    strategy = StrategyGenerator.generate_comprehensive_strategy(
        predictions,
        normalized['disease_area'],
        normalized['target_class'],
        predictions['risk_factors']
    )

    # Verify strategy components
    assert 'timeline' in strategy
    assert 'cost_estimates' in strategy
    assert 'risk_mitigation' in strategy
    assert 'trial_design' in strategy
    assert 'regulatory_strategy' in strategy

    # Test timeline
    timeline = strategy['timeline']
    assert timeline['total_years'] > 0
    print(f"✓ Total development time: {timeline['total_years']} years")

    # Test cost estimates
    costs = strategy['cost_estimates']
    assert costs['total_cost_if_successful'] > 0
    print(f"✓ Total cost (if successful): ${costs['total_cost_if_successful']}M")

    # Test trial design
    trial_design = strategy['trial_design']
    assert 'phase_1' in trial_design
    assert 'phase_2' in trial_design
    assert 'phase_3' in trial_design
    print(f"✓ Trial design recommendations generated for all phases")

    print("✓ Strategy generation test passed!")


def test_edge_cases():
    """Test edge cases and boundary conditions"""
    print("\n=== Testing Edge Cases ===")

    predictor = ClinicalTrialPredictor()

    # Test with minimal data
    minimal_data = {
        'drug_properties': {
            'molecular_weight': 400,
            'logp': 2.5
        },
        'efficacy_data': {},
        'toxicity_data': {},
        'disease_area': 'other',
        'target_class': 'other'
    }

    normalized = DataProcessor.normalize_input_data(minimal_data)
    predictions = predictor.predict_phase_success(
        drug_properties=normalized['drug_properties'],
        efficacy_data=normalized['efficacy_data'],
        toxicity_data=normalized['toxicity_data'],
        disease_area=normalized['disease_area'],
        target_class=normalized['target_class']
    )

    assert predictions is not None
    print("✓ Minimal data test passed")

    # Test with extreme values
    extreme_data = {
        'drug_properties': {
            'molecular_weight': 1000,  # Very high
            'logp': 8.0  # Very high
        },
        'efficacy_data': {
            'ic50_nm': 10000  # Very weak
        },
        'toxicity_data': {
            'therapeutic_index': 2,  # Very low (risky)
            'genotoxic': True  # High risk
        },
        'disease_area': 'oncology',
        'target_class': 'unknown'
    }

    normalized = DataProcessor.normalize_input_data(extreme_data)
    predictions = predictor.predict_phase_success(
        drug_properties=normalized['drug_properties'],
        efficacy_data=normalized['efficacy_data'],
        toxicity_data=normalized['toxicity_data'],
        disease_area=normalized['disease_area'],
        target_class=normalized['target_class']
    )

    # Should have low success rates and many risk factors
    assert predictions['overall']['probability'] < 0.3, "Extreme bad values should have low success"
    assert len(predictions['risk_factors']) > 0, "Should identify risk factors"
    print("✓ Extreme values test passed")

    print("✓ All edge case tests passed!")


def test_different_disease_areas():
    """Test predictions across different disease areas"""
    print("\n=== Testing Different Disease Areas ===")

    predictor = ClinicalTrialPredictor()
    base_data = DataProcessor.get_example_data()

    disease_areas = ['oncology', 'cardiovascular', 'rare_disease', 'neurology']

    for disease in disease_areas:
        base_data['disease_area'] = disease
        normalized = DataProcessor.normalize_input_data(base_data)

        predictions = predictor.predict_phase_success(
            drug_properties=normalized['drug_properties'],
            efficacy_data=normalized['efficacy_data'],
            toxicity_data=normalized['toxicity_data'],
            disease_area=normalized['disease_area'],
            target_class=normalized['target_class']
        )

        print(f"✓ {disease}: Phase I={predictions['phase_1']['probability']:.1%}, "
              f"Phase II={predictions['phase_2']['probability']:.1%}, "
              f"Phase III={predictions['phase_3']['probability']:.1%}")

    print("✓ All disease area tests passed!")


def run_all_tests():
    """Run all test suites"""
    print("=" * 60)
    print("Clinical Trial Prediction System - Test Suite")
    print("=" * 60)

    try:
        test_data_validation()
        predictions = test_predictor_basic()
        test_recommendations()
        test_strategy_generation()
        test_edge_cases()
        test_different_disease_areas()

        print("\n" + "=" * 60)
        print("✓ ALL TESTS PASSED!")
        print("=" * 60)

        # Print example prediction result
        print("\n=== Example Prediction Result ===")
        print(json.dumps({
            'phase_1': predictions['phase_1'],
            'phase_2': predictions['phase_2'],
            'phase_3': predictions['phase_3'],
            'overall': predictions['overall'],
            'num_risk_factors': len(predictions['risk_factors'])
        }, indent=2))

        return True

    except AssertionError as e:
        print(f"\n✗ TEST FAILED: {e}")
        return False
    except Exception as e:
        print(f"\n✗ UNEXPECTED ERROR: {e}")
        import traceback
        traceback.print_exc()
        return False


if __name__ == '__main__':
    success = run_all_tests()
    sys.exit(0 if success else 1)
