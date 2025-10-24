#!/usr/bin/env python
"""
Comprehensive test suite for Peptide AI system
Tests all major modules and integration
"""

import sys
from peptide_structure_prediction import predict_peptide_structure
from molecular_dynamics import simulate_peptide_dynamics
from peptide_optimizer import PeptideStabilityAnalyzer, PeptideOptimizer


def test_structure_prediction():
    """Test peptide structure prediction"""
    print("\n" + "="*60)
    print("TEST 1: Structure Prediction")
    print("="*60)

    test_sequence = "GIGKFLHSAKKF"
    print(f"Testing sequence: {test_sequence}")

    # Test with extended structure (fast)
    result = predict_peptide_structure(test_sequence, use_esm=False)

    assert result['success'], "Structure prediction failed"
    assert result['pdb_content'] is not None, "No PDB content generated"
    assert result['metadata']['method'] == 'extended', "Wrong prediction method"

    print(f"✓ Prediction method: {result['metadata']['method']}")
    print(f"✓ Sequence length: {result['properties']['length']}")
    print(f"✓ Hydrophobicity: {result['properties']['hydrophobicity']}%")
    print(f"✓ Net charge: {result['properties']['net_charge']}")

    print("\n✅ Structure Prediction Test PASSED")
    return result


def test_molecular_dynamics(pdb_content):
    """Test molecular dynamics simulation"""
    print("\n" + "="*60)
    print("TEST 2: Molecular Dynamics Simulation")
    print("="*60)

    # Run short simulation
    result = simulate_peptide_dynamics(pdb_content, n_steps=20, temperature=300.0)

    assert result is not None, "MD simulation failed"
    assert 'initial_energy' in result, "Missing energy data"
    assert 'rmsd_trajectory' in result, "Missing RMSD data"

    print(f"✓ Initial energy: {result['initial_energy']['total']} kcal/mol")
    print(f"✓ Final energy: {result['final_energy']['total']} kcal/mol")
    print(f"✓ Mean RMSD: {result['mean_rmsd']} Å")
    print(f"✓ Mean RMSF: {result['mean_rmsf']} Å")
    print(f"✓ Mean Rg: {result['mean_rg']} Å")

    energy_change = result['final_energy']['total'] - result['initial_energy']['total']
    print(f"✓ Energy change: {energy_change:.2f} kcal/mol")

    print("\n✅ Molecular Dynamics Test PASSED")
    return result


def test_stability_analysis():
    """Test peptide stability analysis"""
    print("\n" + "="*60)
    print("TEST 3: Stability Analysis")
    print("="*60)

    test_sequence = "GIGKFLHSAKKF"
    analyzer = PeptideStabilityAnalyzer()

    result = analyzer.analyze_sequence(test_sequence)

    assert result is not None, "Analysis failed"
    assert 'stability_score' in result, "Missing stability score"
    assert 'therapeutic_score' in result, "Missing therapeutic score"

    print(f"✓ Stability score: {result['stability_score']:.3f}")
    print(f"✓ Hydrophobic moment: {result['hydrophobic_moment']:.3f}")
    print(f"✓ Secondary structure: {result['secondary_structure']['predicted_structure']}")
    print(f"✓ Helix propensity: {result['secondary_structure']['helix_propensity']:.3f}")
    print(f"✓ Sheet propensity: {result['secondary_structure']['sheet_propensity']:.3f}")
    print(f"✓ Cell penetration: {result['therapeutic_score']['cell_penetration']:.3f}")
    print(f"✓ Proteolytic stability: {result['therapeutic_score']['proteolytic_stability']:.3f}")
    print(f"✓ Aggregation risk: {result['aggregation_propensity']['risk']}")

    print("\n✅ Stability Analysis Test PASSED")
    return result


def test_optimization():
    """Test sequence optimization"""
    print("\n" + "="*60)
    print("TEST 4: Sequence Optimization")
    print("="*60)

    test_sequence = "AAAA"  # Simple sequence for fast testing
    optimizer = PeptideOptimizer()

    # Test mutation suggestions
    suggestions = optimizer.suggest_mutations(test_sequence, n_suggestions=3)

    assert suggestions is not None, "Mutation suggestions failed"
    assert len(suggestions) > 0, "No mutations suggested"

    print(f"✓ Number of suggestions: {len(suggestions)}")
    for i, sug in enumerate(suggestions[:3], 1):
        print(f"  {i}. {sug['original']}{sug['position']} → {sug['mutation']}: "
              f"+{sug['improvement']:.3f}")

    # Test optimization
    result = optimizer.optimize_sequence(test_sequence, max_iterations=3)

    assert result is not None, "Optimization failed"
    assert result['optimized_sequence'] is not None, "No optimized sequence"

    print(f"\n✓ Original sequence: {result['original_sequence']}")
    print(f"✓ Optimized sequence: {result['optimized_sequence']}")
    print(f"✓ Original score: {result['original_analysis']['stability_score']:.3f}")
    print(f"✓ Final score: {result['final_analysis']['stability_score']:.3f}")
    improvement = (result['final_analysis']['stability_score'] -
                  result['original_analysis']['stability_score'])
    print(f"✓ Improvement: {improvement:.3f}")

    print("\n✅ Optimization Test PASSED")
    return result


def test_peptide_design():
    """Test de novo peptide design"""
    print("\n" + "="*60)
    print("TEST 5: De Novo Peptide Design")
    print("="*60)

    optimizer = PeptideOptimizer()

    # Test antimicrobial peptide design
    result = optimizer.design_therapeutic_peptide(length=8, target='antimicrobial')

    assert result is not None, "Design failed"
    assert result['designed_sequence'] is not None, "No designed sequence"

    print(f"✓ Target: {result['target']}")
    print(f"✓ Designed sequence: {result['designed_sequence']}")
    print(f"✓ Length: {result['length']}")
    print(f"✓ Design score: {result['design_score']:.3f}")
    print(f"✓ Stability score: {result['analysis']['stability_score']:.3f}")
    print(f"✓ Net charge: {result['analysis']['net_charge']}")

    print("\n✅ Peptide Design Test PASSED")
    return result


def test_integration():
    """Test full integration of all modules"""
    print("\n" + "="*60)
    print("TEST 6: Full Integration Test")
    print("="*60)

    test_sequence = "GKFLS"  # Short sequence for fast testing

    # Step 1: Predict structure
    print("\nStep 1: Predicting structure...")
    structure_result = predict_peptide_structure(test_sequence, use_esm=False)
    assert structure_result['success'], "Integration: Structure prediction failed"

    # Step 2: Analyze stability
    print("Step 2: Analyzing stability...")
    analyzer = PeptideStabilityAnalyzer()
    stability = analyzer.analyze_sequence(test_sequence)
    assert stability is not None, "Integration: Stability analysis failed"

    # Step 3: Run MD simulation
    print("Step 3: Running MD simulation...")
    md_result = simulate_peptide_dynamics(structure_result['pdb_content'], n_steps=10)
    assert md_result is not None, "Integration: MD simulation failed"

    # Step 4: Get optimization suggestions
    print("Step 4: Getting optimization suggestions...")
    optimizer = PeptideOptimizer()
    suggestions = optimizer.suggest_mutations(test_sequence, n_suggestions=2)
    assert suggestions is not None, "Integration: Mutation suggestions failed"

    print("\n✓ All integration steps completed successfully")
    print(f"✓ Sequence: {test_sequence}")
    print(f"✓ Stability: {stability['stability_score']:.3f}")
    print(f"✓ Energy: {md_result['final_energy']['total']} kcal/mol")
    print(f"✓ RMSD: {md_result['mean_rmsd']} Å")
    print(f"✓ Suggestions: {len(suggestions)}")

    print("\n✅ Full Integration Test PASSED")


def main():
    """Run all tests"""
    print("\n" + "="*60)
    print("PEPTIDE AI SYSTEM - COMPREHENSIVE TEST SUITE")
    print("="*60)

    try:
        # Test 1: Structure Prediction
        structure_result = test_structure_prediction()

        # Test 2: Molecular Dynamics
        md_result = test_molecular_dynamics(structure_result['pdb_content'])

        # Test 3: Stability Analysis
        stability_result = test_stability_analysis()

        # Test 4: Optimization
        optimization_result = test_optimization()

        # Test 5: De Novo Design
        design_result = test_peptide_design()

        # Test 6: Integration
        test_integration()

        # Summary
        print("\n" + "="*60)
        print("TEST SUMMARY")
        print("="*60)
        print("✅ All tests PASSED!")
        print("\nSystem Status: READY FOR PRODUCTION")
        print("="*60 + "\n")

        return 0

    except AssertionError as e:
        print(f"\n❌ TEST FAILED: {str(e)}")
        return 1
    except Exception as e:
        print(f"\n❌ UNEXPECTED ERROR: {str(e)}")
        import traceback
        traceback.print_exc()
        return 1


if __name__ == "__main__":
    exit_code = main()
    sys.exit(exit_code)
