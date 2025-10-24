"""
Test script for Target Validation Priority Prediction API

This script demonstrates how to use the prediction API endpoints.
"""

import json
import sys
import os

# Add project root to path
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from models.target_predictor import ClinicalSuccessPredictor
from models.priority_optimizer import TargetPriorityOptimizer


def test_single_prediction():
    """Test single target prediction."""
    print("=" * 60)
    print("TEST 1: Single Target Prediction")
    print("=" * 60)

    # Load model
    predictor = ClinicalSuccessPredictor()
    predictor.load_model('data/trained_model.pkl')

    # Sample target
    target = {
        'target_id': 'EGFR',
        'target_name': 'Epidermal Growth Factor Receptor',
        'gene_expression_level': 75.0,
        'disease_association_score': 0.85,
        'druggability_score': 0.78,
        'structural_quality_score': 0.82,
        'pathway_importance_score': 0.70,
        'literature_evidence_count': 1500,
        'genetic_validation_score': 0.80,
        'safety_score': 0.65,
        'tissue_specificity_index': 0.60,
        'protein_abundance': 5000.0,
        'known_drug_interactions': 15,
        'ppi_network_centrality': 0.72,
        'conservation_score': 0.85,
        'mutation_frequency': 0.35,
        'rna_expression_variance': 0.25
    }

    # Make prediction
    result = predictor.predict_single_target(target)

    print(f"\nTarget: {result['target_name']}")
    print(f"Success Probability: {result['success_probability']:.2%}")
    print(f"Confidence Level: {result['confidence_level']}")
    print(f"Risk Category: {result['risk_category']}")
    print(f"Recommendation: {result['recommendation']}")


def test_batch_prediction():
    """Test batch prediction with test data."""
    print("\n" + "=" * 60)
    print("TEST 2: Batch Prediction")
    print("=" * 60)

    # Load model
    predictor = ClinicalSuccessPredictor()
    predictor.load_model('data/trained_model.pkl')

    # Load test targets
    with open('data/test_targets.json', 'r') as f:
        data = json.load(f)
        test_targets = data['targets'][:5]  # Use first 5

    # Make predictions
    results = predictor.predict_batch(test_targets)

    print(f"\nPredicted {len(results)} targets:")
    print("\n{:<15} {:<15} {:<12} {:<15}".format(
        "Target ID", "Target Name", "Success %", "Risk Category"
    ))
    print("-" * 60)
    for result in results:
        print("{:<15} {:<15} {:<12.1%} {:<15}".format(
            result['target_id'],
            result['target_name'][:15],
            result['success_probability'],
            result['risk_category']
        ))


def test_priority_optimization():
    """Test priority optimization."""
    print("\n" + "=" * 60)
    print("TEST 3: Priority Optimization")
    print("=" * 60)

    # Load model
    predictor = ClinicalSuccessPredictor()
    predictor.load_model('data/trained_model.pkl')

    # Load test targets
    with open('data/test_targets.json', 'r') as f:
        data = json.load(f)
        test_targets = data['targets'][:10]  # Use first 10

    # Make predictions
    predictions = predictor.predict_batch(test_targets)

    # Merge predictions with target data
    targets_with_predictions = []
    for i, target in enumerate(test_targets):
        target_copy = target.copy()
        target_copy['success_probability'] = predictions[i]['success_probability']
        targets_with_predictions.append(target_copy)

    # Optimize priorities
    optimizer = TargetPriorityOptimizer()
    priorities = optimizer.optimize_priorities(
        targets_with_predictions,
        optimize_for='balanced'
    )

    # Display results
    print(f"\nOptimized {len(priorities)} targets:")
    print("\n{:<6} {:<15} {:<12} {:<15}".format(
        "Rank", "Target ID", "Priority", "Success %"
    ))
    print("-" * 60)
    for priority in priorities[:5]:  # Show top 5
        print("{:<6} {:<15} {:<12.2f} {:<15.1%}".format(
            priority.rank,
            priority.target_id,
            priority.priority_score,
            priority.success_probability
        ))

    # Portfolio metrics
    metrics = optimizer.calculate_portfolio_metrics()
    print("\n" + "=" * 60)
    print("Portfolio Metrics:")
    print(f"  Total Targets: {metrics['total_targets']}")
    print(f"  Avg Success Probability: {metrics['average_success_probability']:.2%}")
    print(f"  Total Estimated Cost: ${metrics['total_estimated_cost']:,.0f}")
    print(f"  Avg Duration: {metrics['average_duration_months']:.1f} months")


def test_optimization_strategies():
    """Test different optimization strategies."""
    print("\n" + "=" * 60)
    print("TEST 4: Optimization Strategy Comparison")
    print("=" * 60)

    # Load model
    predictor = ClinicalSuccessPredictor()
    predictor.load_model('data/trained_model.pkl')

    # Load test targets
    with open('data/test_targets.json', 'r') as f:
        data = json.load(f)
        test_targets = data['targets'][:10]

    # Make predictions
    predictions = predictor.predict_batch(test_targets)

    # Merge predictions
    targets_with_predictions = []
    for i, target in enumerate(test_targets):
        target_copy = target.copy()
        target_copy['success_probability'] = predictions[i]['success_probability']
        targets_with_predictions.append(target_copy)

    # Test different strategies
    strategies = ['balanced', 'success', 'cost', 'speed']

    for strategy in strategies:
        optimizer = TargetPriorityOptimizer()
        priorities = optimizer.optimize_priorities(
            targets_with_predictions,
            optimize_for=strategy
        )

        print(f"\n{strategy.upper()} Strategy - Top 3:")
        for i, priority in enumerate(priorities[:3], 1):
            print(f"  {i}. {priority.target_id} "
                  f"(Priority: {priority.priority_score:.2f}, "
                  f"Success: {priority.success_probability:.1%})")


if __name__ == '__main__':
    print("\n" + "=" * 60)
    print("TARGET VALIDATION PRIORITY PREDICTION - API TESTS")
    print("=" * 60)

    try:
        test_single_prediction()
        test_batch_prediction()
        test_priority_optimization()
        test_optimization_strategies()

        print("\n" + "=" * 60)
        print("ALL TESTS COMPLETED SUCCESSFULLY!")
        print("=" * 60 + "\n")

    except Exception as e:
        print(f"\nERROR: {e}")
        import traceback
        traceback.print_exc()
