"""
Molecule Optimizer for BBB Permeability
Provides suggestions and strategies to optimize molecules for improved BBB penetration
"""

from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors
from typing import Dict, List, Tuple
import copy


class MoleculeOptimizer:
    """
    Provides optimization strategies for improving BBB permeability
    """

    # Common modifications for BBB optimization
    MODIFICATIONS = {
        'reduce_mw': [
            ('Remove methyl groups', '[CH3]', '[H]'),
            ('Remove ethyl groups', 'CC', 'C'),
            ('Replace propyl with methyl', 'CCC', 'C'),
        ],
        'increase_lipophilicity': [
            ('Add methyl group', '[H]', '[CH3]'),
            ('Add fluorine', '[H]', 'F'),
            ('Replace OH with OCH3', 'O', 'OC'),
        ],
        'decrease_lipophilicity': [
            ('Add hydroxyl group', '[H]', 'O'),
            ('Replace alkyl with smaller group', 'CC', 'C'),
        ],
        'reduce_tpsa': [
            ('Methylate NH', 'N([H])', 'N(C)'),
            ('Methylate OH', 'O[H]', 'OC'),
            ('Replace carbonyl with methylene', 'C(=O)', 'C'),
        ],
        'reduce_hbd': [
            ('Protect NH with methyl', 'N([H])', 'N(C)'),
            ('Protect OH with methyl', 'O[H]', 'OC'),
            ('Replace NH2 with NHMe', 'N([H])[H]', 'N([H])C'),
        ],
        'reduce_flexibility': [
            ('Cyclize to reduce rotatable bonds', None, None),  # Requires complex logic
            ('Add double bond', 'C-C', 'C=C'),
        ]
    }

    # BBB-penetrating scaffolds (privileged structures)
    BBB_PRIVILEGED_SCAFFOLDS = {
        'Benzene': 'c1ccccc1',
        'Pyridine': 'c1ccncc1',
        'Piperidine': 'C1CCNCC1',
        'Morpholine': 'C1COCCN1',
        'Pyrrolidine': 'C1CCNC1',
        'Indole': 'c1ccc2[nH]ccc2c1',
        'Quinoline': 'c1ccc2ncccc2c1',
    }

    def __init__(self, predictor):
        """
        Initialize the optimizer

        Args:
            predictor: BBBPredictor instance
        """
        self.predictor = predictor

    def analyze_optimization_targets(self, smiles: str) -> Dict:
        """
        Analyze molecule and identify optimization targets

        Args:
            smiles: SMILES string of the molecule

        Returns:
            Dictionary of optimization targets and strategies
        """
        # Get current molecular properties
        analysis = self.predictor.analyze_molecule(smiles)
        descriptors = analysis['descriptors']
        prediction = analysis['prediction']

        optimization_targets = {
            'priority': [],
            'secondary': [],
            'strategies': []
        }

        violations = prediction.get('violations', [])

        # Identify priority targets based on violations
        for violation in violations:
            prop = violation['property']
            value = violation['value']
            range_vals = violation['range']
            severity = violation['severity']

            target = {
                'property': prop,
                'current_value': value,
                'target_range': range_vals,
                'severity': severity,
                'strategies': self._get_strategies_for_property(prop, value, range_vals)
            }

            if severity == 'high':
                optimization_targets['priority'].append(target)
            else:
                optimization_targets['secondary'].append(target)

        # Generate overall optimization strategy
        optimization_targets['strategies'] = self._generate_optimization_strategy(
            descriptors, violations
        )

        # Add scaffold suggestions
        optimization_targets['scaffold_suggestions'] = self._suggest_scaffolds(descriptors)

        return optimization_targets

    def _get_strategies_for_property(self, prop: str, value: float,
                                     range_vals: Tuple) -> List[str]:
        """Get specific strategies for optimizing a property"""
        strategies = []
        min_val, max_val = range_vals

        if prop == 'MW':
            if value > max_val:
                strategies.extend([
                    'Remove non-essential substituents',
                    'Replace larger groups with smaller isosteres',
                    'Simplify molecular architecture',
                    'Remove redundant functional groups'
                ])

        elif prop == 'LogP':
            if value < min_val:
                strategies.extend([
                    'Add lipophilic groups (methyl, ethyl, aryl)',
                    'Introduce fluorine atoms',
                    'Reduce polar functional groups',
                    'Add aromatic rings'
                ])
            elif value > max_val:
                strategies.extend([
                    'Add polar groups (OH, NH2)',
                    'Introduce heteroatoms (N, O)',
                    'Replace aromatic with aliphatic',
                    'Add hydrogen bond donors/acceptors'
                ])

        elif prop == 'TPSA':
            if value > max_val:
                strategies.extend([
                    'Methylate NH and OH groups',
                    'Replace polar groups with non-polar alternatives',
                    'Reduce number of heteroatoms',
                    'Protect hydrogen bond donors'
                ])

        elif prop == 'HBD':
            if value > max_val:
                strategies.extend([
                    'N-methylate secondary amines',
                    'O-methylate hydroxyl groups',
                    'Replace NH with N-alkyl',
                    'Use protecting groups'
                ])

        elif prop == 'HBA':
            if value > max_val:
                strategies.extend([
                    'Reduce number of oxygen/nitrogen atoms',
                    'Replace carbonyl with methylene',
                    'Simplify functional groups'
                ])

        elif prop == 'RotBonds':
            if value > max_val:
                strategies.extend([
                    'Introduce ring constraints',
                    'Add double bonds',
                    'Cyclize flexible chains',
                    'Use rigid linkers'
                ])

        return strategies

    def _generate_optimization_strategy(self, descriptors: Dict,
                                       violations: List) -> List[Dict]:
        """Generate comprehensive optimization strategy"""
        strategies = []

        # Prioritize violations by severity
        high_severity = [v for v in violations if v['severity'] == 'high']
        medium_severity = [v for v in violations if v['severity'] == 'medium']

        if high_severity:
            strategies.append({
                'priority': 'High',
                'focus': 'Critical property violations',
                'properties': [v['property'] for v in high_severity],
                'approach': 'Address these properties first as they severely limit BBB penetration'
            })

        if medium_severity:
            strategies.append({
                'priority': 'Medium',
                'focus': 'Secondary optimization targets',
                'properties': [v['property'] for v in medium_severity],
                'approach': 'Optimize after addressing critical violations'
            })

        # Add specific strategic approaches
        mw = descriptors.get('MW', 0)
        logp = descriptors.get('LogP', 0)
        tpsa = descriptors.get('TPSA', 0)

        if mw > 500:
            strategies.append({
                'priority': 'High',
                'focus': 'Molecular weight reduction',
                'approach': 'Fragment-based approach: Identify and remove non-essential substructures'
            })

        if tpsa > 90:
            strategies.append({
                'priority': 'High',
                'focus': 'Polar surface area reduction',
                'approach': 'Protect polar groups through methylation or alternative modifications'
            })

        if logp < 1 or logp > 5:
            strategies.append({
                'priority': 'Medium',
                'focus': 'Lipophilicity balancing',
                'approach': f'Adjust LogP to optimal range (2-4) from current {logp:.2f}'
            })

        return strategies

    def _suggest_scaffolds(self, descriptors: Dict) -> List[Dict]:
        """Suggest BBB-privileged scaffolds"""
        suggestions = []

        for name, scaffold_smiles in self.BBB_PRIVILEGED_SCAFFOLDS.items():
            scaffold_analysis = self.predictor.analyze_molecule(scaffold_smiles)

            suggestions.append({
                'name': name,
                'smiles': scaffold_smiles,
                'bbb_score': scaffold_analysis['prediction']['bbb_plus_score'],
                'description': self._get_scaffold_description(name)
            })

        # Sort by BBB score
        suggestions.sort(key=lambda x: x['bbb_score'], reverse=True)

        return suggestions[:5]  # Return top 5

    def _get_scaffold_description(self, name: str) -> str:
        """Get description for scaffold"""
        descriptions = {
            'Benzene': 'Simple aromatic core, good for lipophilicity',
            'Pyridine': 'Aromatic with moderate polarity, common in CNS drugs',
            'Piperidine': 'Saturated N-heterocycle, excellent BBB penetration',
            'Morpholine': 'Polar heterocycle with balanced properties',
            'Pyrrolidine': 'Small N-heterocycle, good pharmacokinetics',
            'Indole': 'Bicyclic aromatic, privileged CNS scaffold',
            'Quinoline': 'Aromatic N-heterocycle, CNS-active framework',
        }
        return descriptions.get(name, 'CNS-privileged scaffold')

    def suggest_modifications(self, smiles: str, top_n: int = 5) -> List[Dict]:
        """
        Suggest specific molecular modifications

        Args:
            smiles: SMILES string of the molecule
            top_n: Number of suggestions to return

        Returns:
            List of modification suggestions
        """
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return []

        analysis = self.predictor.analyze_molecule(smiles)
        violations = analysis['prediction'].get('violations', [])

        suggestions = []

        # Generate suggestions based on violations
        for violation in violations:
            prop = violation['property']

            if prop == 'MW' and violation['value'] > violation['range'][1]:
                suggestions.extend(self._suggest_mw_reduction(mol))

            elif prop == 'LogP':
                if violation['value'] < violation['range'][0]:
                    suggestions.extend(self._suggest_lipophilicity_increase(mol))
                elif violation['value'] > violation['range'][1]:
                    suggestions.extend(self._suggest_lipophilicity_decrease(mol))

            elif prop == 'TPSA' and violation['value'] > violation['range'][1]:
                suggestions.extend(self._suggest_tpsa_reduction(mol))

            elif prop == 'HBD' and violation['value'] > violation['range'][1]:
                suggestions.extend(self._suggest_hbd_reduction(mol))

        # Remove duplicates and rank
        unique_suggestions = self._rank_suggestions(suggestions)

        return unique_suggestions[:top_n]

    def _suggest_mw_reduction(self, mol) -> List[Dict]:
        """Suggest molecular weight reduction strategies"""
        suggestions = []

        # Find removable substituents
        smiles = Chem.MolToSmiles(mol)

        suggestions.append({
            'type': 'Molecular Weight Reduction',
            'strategy': 'Remove terminal alkyl groups',
            'expected_impact': 'Reduce MW by 14-28 Da per methyl/ethyl group removed',
            'difficulty': 'Medium',
            'priority': 'High'
        })

        suggestions.append({
            'type': 'Molecular Weight Reduction',
            'strategy': 'Replace bulky substituents with smaller bioisosteres',
            'expected_impact': 'Significant MW reduction while maintaining activity',
            'difficulty': 'High',
            'priority': 'High'
        })

        return suggestions

    def _suggest_lipophilicity_increase(self, mol) -> List[Dict]:
        """Suggest strategies to increase lipophilicity"""
        return [{
            'type': 'Lipophilicity Enhancement',
            'strategy': 'Add methyl or fluorine substituents',
            'expected_impact': 'Increase LogP by 0.5-1.0',
            'difficulty': 'Low',
            'priority': 'Medium'
        }, {
            'type': 'Lipophilicity Enhancement',
            'strategy': 'Introduce aromatic rings',
            'expected_impact': 'Increase LogP by 1.5-2.5',
            'difficulty': 'High',
            'priority': 'Medium'
        }]

    def _suggest_lipophilicity_decrease(self, mol) -> List[Dict]:
        """Suggest strategies to decrease lipophilicity"""
        return [{
            'type': 'Lipophilicity Reduction',
            'strategy': 'Add polar functional groups (OH, NH2)',
            'expected_impact': 'Decrease LogP by 0.5-1.5',
            'difficulty': 'Medium',
            'priority': 'Medium'
        }]

    def _suggest_tpsa_reduction(self, mol) -> List[Dict]:
        """Suggest TPSA reduction strategies"""
        return [{
            'type': 'TPSA Reduction',
            'strategy': 'N-methylation of secondary amines',
            'expected_impact': 'Reduce TPSA by ~12 Ų per NH group',
            'difficulty': 'Low',
            'priority': 'High'
        }, {
            'type': 'TPSA Reduction',
            'strategy': 'O-methylation of hydroxyl groups',
            'expected_impact': 'Reduce TPSA by ~20 Ų per OH group',
            'difficulty': 'Low',
            'priority': 'High'
        }]

    def _suggest_hbd_reduction(self, mol) -> List[Dict]:
        """Suggest HBD reduction strategies"""
        return [{
            'type': 'HBD Reduction',
            'strategy': 'Protect NH/OH groups with methyl',
            'expected_impact': 'Reduce HBD count by 1 per protected group',
            'difficulty': 'Low',
            'priority': 'High'
        }]

    def _rank_suggestions(self, suggestions: List[Dict]) -> List[Dict]:
        """Rank suggestions by priority and difficulty"""
        priority_map = {'High': 3, 'Medium': 2, 'Low': 1}
        difficulty_map = {'Low': 3, 'Medium': 2, 'High': 1}

        for suggestion in suggestions:
            priority_score = priority_map.get(suggestion.get('priority', 'Low'), 1)
            difficulty_score = difficulty_map.get(suggestion.get('difficulty', 'High'), 1)
            suggestion['rank_score'] = priority_score * 2 + difficulty_score

        suggestions.sort(key=lambda x: x.get('rank_score', 0), reverse=True)

        return suggestions

    def generate_optimization_report(self, smiles: str) -> Dict:
        """
        Generate comprehensive optimization report

        Args:
            smiles: SMILES string of the molecule

        Returns:
            Complete optimization report
        """
        analysis = self.predictor.analyze_molecule(smiles)
        optimization_targets = self.analyze_optimization_targets(smiles)
        modifications = self.suggest_modifications(smiles, top_n=10)

        report = {
            'molecule': {
                'smiles': smiles,
                'current_score': analysis['prediction']['score'],
                'bbb_plus_score': analysis['prediction']['bbb_plus_score'],
                'classification': analysis['prediction']['classification']
            },
            'optimization_targets': optimization_targets,
            'suggested_modifications': modifications,
            'summary': self._generate_summary(analysis, optimization_targets),
            'action_plan': self._generate_action_plan(optimization_targets, modifications)
        }

        return report

    def _generate_summary(self, analysis: Dict, targets: Dict) -> str:
        """Generate optimization summary"""
        score = analysis['prediction']['score']
        violations = len(analysis['prediction'].get('violations', []))

        if score >= 85:
            return "Molecule shows excellent BBB penetration properties. Minor optimizations may further improve performance."
        elif score >= 70:
            return f"Good BBB penetration with {violations} property violation(s). Focus on addressing priority targets."
        elif score >= 50:
            return f"Moderate BBB penetration. Significant optimization needed for {violations} properties."
        else:
            return f"Poor BBB penetration. Comprehensive redesign recommended to address {violations} critical violations."

    def _generate_action_plan(self, targets: Dict, modifications: List[Dict]) -> List[str]:
        """Generate step-by-step action plan"""
        plan = []

        # Step 1: Address high-priority violations
        high_priority = targets.get('priority', [])
        if high_priority:
            plan.append(
                f"Step 1: Address {len(high_priority)} critical property violation(s): " +
                ", ".join([t['property'] for t in high_priority])
            )

        # Step 2: Apply top modifications
        if modifications:
            top_mod = modifications[0]
            plan.append(
                f"Step 2: Implement {top_mod['strategy']} ({top_mod['expected_impact']})"
            )

        # Step 3: Re-evaluate
        plan.append("Step 3: Re-evaluate BBB properties after modifications")

        # Step 4: Iterate
        plan.append("Step 4: Iterate optimization until target properties are achieved")

        # Step 5: Validate
        plan.append("Step 5: Validate with in vitro BBB permeability assays")

        return plan
