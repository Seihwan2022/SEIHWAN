"""
Sample Data Generator for Target Validation System

Generates synthetic training data for testing and demonstration.
"""

import numpy as np
import json
from typing import List, Dict, Any
from datetime import datetime


def generate_sample_targets(n_samples: int = 100,
                           success_rate: float = 0.3) -> List[Dict[str, Any]]:
    """
    Generate synthetic target data for training.

    Args:
        n_samples: Number of samples to generate
        success_rate: Overall success rate in the dataset

    Returns:
        List of target data dictionaries
    """
    np.random.seed(42)

    targets = []
    therapeutic_areas = [
        'oncology', 'neurology', 'cardiology', 'immunology',
        'metabolic', 'infectious_disease', 'rare_disease'
    ]

    gene_names = [
        'EGFR', 'TP53', 'KRAS', 'BRCA1', 'BRCA2', 'ALK', 'RET', 'MET',
        'BRAF', 'PIK3CA', 'PTEN', 'AKT1', 'mTOR', 'JAK2', 'BTK',
        'CDK4', 'CDK6', 'FGFR1', 'FGFR2', 'FGFR3', 'VEGFR', 'PDGFR',
        'IGF1R', 'HER2', 'HER3', 'STAT3', 'BCL2', 'MCL1', 'MDM2',
        'HDAC1', 'HDAC2', 'SIRT1', 'PD1', 'PDL1', 'CTLA4', 'IDO1'
    ]

    for i in range(n_samples):
        # Generate correlated features
        # Higher success probability is associated with:
        # - Higher disease association
        # - Higher druggability
        # - Higher genetic validation
        # - Higher safety scores

        # Random success outcome
        clinical_success = int(np.random.random() < success_rate)

        # Generate features correlated with success
        if clinical_success:
            # Successful targets have better features
            disease_association = np.random.beta(8, 2)
            druggability = np.random.beta(7, 3)
            genetic_validation = np.random.beta(7, 3)
            safety_score = np.random.beta(6, 2)
            literature_count = int(np.random.exponential(50) + 20)
        else:
            # Unsuccessful targets have weaker features
            disease_association = np.random.beta(3, 5)
            druggability = np.random.beta(3, 5)
            genetic_validation = np.random.beta(3, 5)
            safety_score = np.random.beta(4, 4)
            literature_count = int(np.random.exponential(15) + 5)

        target = {
            'target_id': f'TGT{i:04d}',
            'target_name': np.random.choice(gene_names) + f'_{i}',
            'gene_expression_level': float(np.random.uniform(10, 90)),
            'disease_association_score': float(disease_association),
            'druggability_score': float(druggability),
            'structural_quality_score': float(np.random.beta(5, 2)),
            'pathway_importance_score': float(np.random.beta(4, 4)),
            'literature_evidence_count': literature_count,
            'genetic_validation_score': float(genetic_validation),
            'safety_score': float(safety_score),
            'tissue_specificity_index': float(np.random.uniform(0.2, 0.8)),
            'protein_abundance': float(np.random.lognormal(7, 1.5)),
            'known_drug_interactions': int(np.random.poisson(2)),
            'ppi_network_centrality': float(np.random.beta(4, 4)),
            'conservation_score': float(np.random.beta(6, 3)),
            'mutation_frequency': float(np.random.beta(2, 8)),
            'rna_expression_variance': float(np.random.uniform(0.1, 0.6)),
            'clinical_success': clinical_success,
            'therapeutic_area': np.random.choice(therapeutic_areas),
            'estimated_cost': float(np.random.uniform(200000, 2000000)),
            'estimated_duration_months': int(np.random.randint(6, 36)),
            'strategic_value': float(np.random.beta(4, 4)),
            'dependencies': [],
            'risk_factors': []
        }

        # Add some dependencies randomly
        if i > 0 and np.random.random() < 0.2:
            n_deps = np.random.randint(1, min(3, i))
            target['dependencies'] = [f'TGT{j:04d}' for j in np.random.choice(i, n_deps, replace=False)]

        # Add risk factors for unsuccessful targets
        if not clinical_success:
            risk_factors = []
            if druggability < 0.4:
                risk_factors.append('low_druggability')
            if safety_score < 0.5:
                risk_factors.append('safety_concerns')
            if genetic_validation < 0.3:
                risk_factors.append('weak_genetic_evidence')
            target['risk_factors'] = risk_factors

        targets.append(target)

    return targets


def save_training_data(filepath: str, n_samples: int = 100) -> None:
    """
    Generate and save training data to JSON file.

    Args:
        filepath: Path to save data
        n_samples: Number of samples to generate
    """
    targets = generate_sample_targets(n_samples)

    data = {
        'metadata': {
            'generated_date': datetime.now().isoformat(),
            'n_samples': n_samples,
            'version': '1.0.0'
        },
        'targets': targets
    }

    with open(filepath, 'w') as f:
        json.dump(data, f, indent=2)

    print(f"Training data saved to {filepath}")
    print(f"Generated {n_samples} target samples")


def generate_test_targets(n_samples: int = 10) -> List[Dict[str, Any]]:
    """
    Generate test targets without labels for prediction.

    Args:
        n_samples: Number of test samples

    Returns:
        List of target data dictionaries
    """
    np.random.seed(123)

    targets = generate_sample_targets(n_samples)

    # Remove clinical_success label
    for target in targets:
        target.pop('clinical_success', None)

    return targets


if __name__ == '__main__':
    # Generate training data
    save_training_data('/home/user/SEIHWAN/data/training_data.json', n_samples=200)

    # Generate test data
    test_targets = generate_test_targets(20)
    with open('/home/user/SEIHWAN/data/test_targets.json', 'w') as f:
        json.dump({'targets': test_targets}, f, indent=2)

    print("Test data saved to /home/user/SEIHWAN/data/test_targets.json")
