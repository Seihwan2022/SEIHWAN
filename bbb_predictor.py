"""
BBB (Blood-Brain Barrier) Permeability Predictor
Predicts the ability of molecules to cross the blood-brain barrier for CNS drug development
"""

from rdkit import Chem
from rdkit.Chem import Descriptors, Lipinski, Crippen, MolSurf, rdMolDescriptors
import numpy as np
from typing import Dict, Tuple, List


class BBBPredictor:
    """
    Predicts BBB permeability based on molecular descriptors and established rules
    """

    # CNS drug criteria (more stringent than Lipinski's Rule of Five)
    CNS_CRITERIA = {
        'MW': (150, 500),           # Molecular Weight (Da)
        'LogP': (1, 5),              # Lipophilicity
        'TPSA': (0, 90),             # Topological Polar Surface Area (Å²)
        'HBD': (0, 3),               # Hydrogen Bond Donors
        'HBA': (0, 8),               # Hydrogen Bond Acceptors
        'RotBonds': (0, 8),          # Rotatable Bonds
        'Aromatic_Rings': (1, 4),    # Aromatic Rings
    }

    # Optimal ranges for BBB penetration
    OPTIMAL_RANGES = {
        'MW': (200, 450),
        'LogP': (2, 4),
        'TPSA': (25, 75),
        'HBD': (0, 2),
        'HBA': (2, 6),
        'RotBonds': (0, 6),
    }

    def __init__(self):
        """Initialize the BBB predictor"""
        pass

    def calculate_molecular_descriptors(self, smiles: str) -> Dict:
        """
        Calculate comprehensive molecular descriptors for BBB prediction

        Args:
            smiles: SMILES string of the molecule

        Returns:
            Dictionary of molecular descriptors
        """
        mol = Chem.MolFromSmiles(smiles)

        if mol is None:
            raise ValueError(f"Invalid SMILES string: {smiles}")

        descriptors = {
            # Basic properties
            'MW': Descriptors.MolWt(mol),
            'LogP': Crippen.MolLogP(mol),
            'TPSA': MolSurf.TPSA(mol),
            'HBD': Lipinski.NumHDonors(mol),
            'HBA': Lipinski.NumHAcceptors(mol),
            'RotBonds': Lipinski.NumRotatableBonds(mol),

            # Structural features
            'Aromatic_Rings': Lipinski.NumAromaticRings(mol),
            'Aliphatic_Rings': Lipinski.NumAliphaticRings(mol),
            'Rings': Lipinski.RingCount(mol),
            'Heteroatoms': Lipinski.NumHeteroatoms(mol),

            # Lipinski's Rule of Five
            'Lipinski_HBA': Lipinski.NumHAcceptors(mol),
            'Lipinski_HBD': Lipinski.NumHDonors(mol),

            # Additional descriptors
            'FractionCsp3': Lipinski.FractionCSP3(mol),
            'Complexity': rdMolDescriptors.BertzCT(mol),
            'MolMR': Crippen.MolMR(mol),  # Molar Refractivity

            # Charge-related
            'Formal_Charge': Chem.GetFormalCharge(mol),

            # SMILES for reference
            'Canonical_SMILES': Chem.MolToSmiles(mol),
        }

        return descriptors

    def predict_bbb_permeability(self, descriptors: Dict) -> Dict:
        """
        Predict BBB permeability based on molecular descriptors

        Args:
            descriptors: Dictionary of molecular descriptors

        Returns:
            Prediction results including score, classification, and details
        """
        score = 0
        max_score = 0
        violations = []
        warnings = []
        favorable_properties = []

        # Evaluate each criterion
        for prop, (min_val, max_val) in self.CNS_CRITERIA.items():
            max_score += 1

            if prop in descriptors:
                value = descriptors[prop]

                if min_val <= value <= max_val:
                    score += 1

                    # Check if in optimal range
                    if prop in self.OPTIMAL_RANGES:
                        opt_min, opt_max = self.OPTIMAL_RANGES[prop]
                        if opt_min <= value <= opt_max:
                            favorable_properties.append(
                                f"{prop}: {value:.2f} (optimal)"
                            )
                        else:
                            warnings.append(
                                f"{prop}: {value:.2f} (acceptable but not optimal)"
                            )
                    else:
                        favorable_properties.append(f"{prop}: {value:.2f} (good)")
                else:
                    violations.append({
                        'property': prop,
                        'value': value,
                        'range': (min_val, max_val),
                        'severity': self._calculate_severity(value, min_val, max_val)
                    })

        # Calculate percentage score
        percentage_score = (score / max_score) * 100

        # Classify BBB permeability
        classification = self._classify_bbb_permeability(percentage_score, violations)

        # Calculate BBB+ score (weighted scoring system)
        bbb_plus_score = self._calculate_bbb_plus_score(descriptors)

        return {
            'score': round(percentage_score, 1),
            'bbb_plus_score': round(bbb_plus_score, 2),
            'classification': classification,
            'meets_criteria': f"{score}/{max_score}",
            'violations': violations,
            'warnings': warnings,
            'favorable_properties': favorable_properties,
            'recommendation': self._generate_recommendation(
                percentage_score, violations, descriptors
            ),
            'penetration_probability': self._estimate_penetration_probability(
                bbb_plus_score, descriptors
            )
        }

    def _calculate_severity(self, value: float, min_val: float, max_val: float) -> str:
        """Calculate violation severity"""
        if value < min_val:
            deviation = (min_val - value) / min_val * 100
        else:
            deviation = (value - max_val) / max_val * 100

        if deviation > 50:
            return 'high'
        elif deviation > 20:
            return 'medium'
        else:
            return 'low'

    def _classify_bbb_permeability(self, score: float, violations: List) -> str:
        """Classify BBB permeability based on score and violations"""
        critical_violations = [v for v in violations if v['severity'] == 'high']

        if score >= 85 and len(critical_violations) == 0:
            return 'Excellent BBB Penetration'
        elif score >= 70 and len(critical_violations) <= 1:
            return 'Good BBB Penetration'
        elif score >= 50 and len(critical_violations) <= 2:
            return 'Moderate BBB Penetration'
        elif score >= 30:
            return 'Poor BBB Penetration'
        else:
            return 'Very Poor BBB Penetration'

    def _calculate_bbb_plus_score(self, descriptors: Dict) -> float:
        """
        Calculate BBB+ score using weighted formula
        Based on: BBB+ = 0.33*LogP - 0.0148*TPSA - 0.139*MW/100 + 0.15
        """
        try:
            logp = descriptors.get('LogP', 0)
            tpsa = descriptors.get('TPSA', 0)
            mw = descriptors.get('MW', 0)

            bbb_plus = 0.33 * logp - 0.0148 * tpsa - 0.139 * (mw / 100) + 0.15
            return bbb_plus
        except Exception:
            return 0.0

    def _estimate_penetration_probability(self, bbb_plus_score: float,
                                         descriptors: Dict) -> Dict:
        """Estimate BBB penetration probability"""
        # BBB+ > 0.3: High penetration
        # BBB+ 0.0 to 0.3: Medium penetration
        # BBB+ < 0.0: Low penetration

        if bbb_plus_score > 0.3:
            probability = min(90, 50 + bbb_plus_score * 100)
            category = 'High'
        elif bbb_plus_score > 0.0:
            probability = 30 + bbb_plus_score * 66.7
            category = 'Medium'
        else:
            probability = max(5, 30 + bbb_plus_score * 50)
            category = 'Low'

        return {
            'probability': round(probability, 1),
            'category': category,
            'confidence': self._calculate_confidence(descriptors)
        }

    def _calculate_confidence(self, descriptors: Dict) -> str:
        """Calculate prediction confidence based on descriptor quality"""
        # Check for unusual or edge-case values
        unusual_count = 0

        if descriptors.get('MW', 0) < 100 or descriptors.get('MW', 0) > 700:
            unusual_count += 1
        if descriptors.get('LogP', 0) < -2 or descriptors.get('LogP', 0) > 7:
            unusual_count += 1
        if descriptors.get('TPSA', 0) > 140:
            unusual_count += 1

        if unusual_count == 0:
            return 'High'
        elif unusual_count <= 1:
            return 'Medium'
        else:
            return 'Low'

    def _generate_recommendation(self, score: float, violations: List,
                                descriptors: Dict) -> str:
        """Generate actionable recommendations"""
        if score >= 85:
            return ("Excellent BBB penetration predicted. This molecule meets all CNS drug criteria. "
                   "Proceed with further optimization and testing.")

        if not violations:
            return ("Good BBB penetration. Consider minor optimizations for improved properties.")

        recommendations = []

        for violation in violations:
            prop = violation['property']
            value = violation['value']
            min_val, max_val = violation['range']

            if prop == 'MW':
                if value > max_val:
                    recommendations.append(
                        f"Reduce molecular weight from {value:.0f} to below {max_val} Da "
                        f"by removing non-essential groups"
                    )
            elif prop == 'LogP':
                if value < min_val:
                    recommendations.append(
                        f"Increase lipophilicity (LogP) from {value:.2f} by adding "
                        f"lipophilic groups (e.g., alkyl, aryl)"
                    )
                elif value > max_val:
                    recommendations.append(
                        f"Decrease lipophilicity (LogP) from {value:.2f} by adding "
                        f"polar groups or reducing aromatic character"
                    )
            elif prop == 'TPSA':
                if value > max_val:
                    recommendations.append(
                        f"Reduce polar surface area from {value:.0f} to below {max_val} Å² "
                        f"by replacing polar groups with non-polar alternatives"
                    )
            elif prop == 'HBD':
                if value > max_val:
                    recommendations.append(
                        f"Reduce hydrogen bond donors from {int(value)} to ≤{int(max_val)} "
                        f"by protecting or replacing NH/OH groups"
                    )
            elif prop == 'HBA':
                if value > max_val:
                    recommendations.append(
                        f"Reduce hydrogen bond acceptors from {int(value)} to ≤{int(max_val)}"
                    )
            elif prop == 'RotBonds':
                if value > max_val:
                    recommendations.append(
                        f"Reduce rotatable bonds from {int(value)} to improve rigidity"
                    )

        if recommendations:
            return "Recommendations: " + "; ".join(recommendations[:3])
        else:
            return "Consider overall structural optimization for improved BBB penetration."

    def analyze_molecule(self, smiles: str) -> Dict:
        """
        Complete BBB analysis for a molecule

        Args:
            smiles: SMILES string of the molecule

        Returns:
            Complete analysis including descriptors and predictions
        """
        descriptors = self.calculate_molecular_descriptors(smiles)
        prediction = self.predict_bbb_permeability(descriptors)

        return {
            'smiles': smiles,
            'descriptors': descriptors,
            'prediction': prediction
        }

    def compare_molecules(self, smiles_list: List[str]) -> List[Dict]:
        """
        Compare BBB permeability of multiple molecules

        Args:
            smiles_list: List of SMILES strings

        Returns:
            List of analysis results sorted by BBB score
        """
        results = []

        for smiles in smiles_list:
            try:
                result = self.analyze_molecule(smiles)
                results.append(result)
            except Exception as e:
                results.append({
                    'smiles': smiles,
                    'error': str(e)
                })

        # Sort by BBB+ score
        results_with_scores = [r for r in results if 'prediction' in r]
        results_with_scores.sort(
            key=lambda x: x['prediction']['bbb_plus_score'],
            reverse=True
        )

        return results_with_scores + [r for r in results if 'error' in r]
