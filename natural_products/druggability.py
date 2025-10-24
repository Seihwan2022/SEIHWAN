"""
Druggability Analyzer

약물성 평가 모듈
- Lipinski's Rule of 5
- Veber's Rule
- QED (Quantitative Estimate of Drug-likeness)
- Synthetic Accessibility Score
- PAINS (Pan Assay Interference Compounds) 필터
"""

from rdkit import Chem
from rdkit.Chem import Descriptors, Lipinski, Crippen, QED
from rdkit.Chem import FilterCatalog
from rdkit.Chem.FilterCatalog import FilterCatalogParams
import pandas as pd
from typing import Dict, List
import numpy as np


class DruggabilityAnalyzer:
    """약물성 분석기"""

    def __init__(self):
        """Initialize Druggability Analyzer"""
        # Initialize PAINS filter
        params = FilterCatalogParams()
        params.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
        self.pains_catalog = FilterCatalog.FilterCatalog(params)

    def lipinski_rule_of_five(self, mol) -> Dict:
        """
        Lipinski's Rule of 5 평가

        규칙:
        - Molecular Weight <= 500 Da
        - LogP <= 5
        - H-bond donors <= 5
        - H-bond acceptors <= 10

        Args:
            mol: RDKit molecule object

        Returns:
            Dict with rule evaluation results
        """
        if mol is None:
            return None

        mw = Descriptors.MolWt(mol)
        logp = Crippen.MolLogP(mol)
        hbd = Lipinski.NumHDonors(mol)
        hba = Lipinski.NumHAcceptors(mol)

        # Evaluate each rule
        mw_pass = mw <= 500
        logp_pass = logp <= 5
        hbd_pass = hbd <= 5
        hba_pass = hba <= 10

        # Overall pass: can violate at most 1 rule
        violations = sum([not mw_pass, not logp_pass, not hbd_pass, not hba_pass])
        ro5_pass = violations <= 1

        return {
            'molecular_weight': round(mw, 2),
            'logp': round(logp, 2),
            'h_bond_donors': hbd,
            'h_bond_acceptors': hba,
            'mw_pass': mw_pass,
            'logp_pass': logp_pass,
            'hbd_pass': hbd_pass,
            'hba_pass': hba_pass,
            'violations': violations,
            'ro5_pass': ro5_pass
        }

    def veber_rule(self, mol) -> Dict:
        """
        Veber's Rule 평가 (경구 생체이용률)

        규칙:
        - Rotatable bonds <= 10
        - Polar Surface Area (PSA) <= 140 Ų

        Args:
            mol: RDKit molecule object

        Returns:
            Dict with rule evaluation results
        """
        if mol is None:
            return None

        rotatable_bonds = Lipinski.NumRotatableBonds(mol)
        psa = Descriptors.TPSA(mol)

        rotatable_pass = rotatable_bonds <= 10
        psa_pass = psa <= 140

        veber_pass = rotatable_pass and psa_pass

        return {
            'rotatable_bonds': rotatable_bonds,
            'psa': round(psa, 2),
            'rotatable_pass': rotatable_pass,
            'psa_pass': psa_pass,
            'veber_pass': veber_pass
        }

    def calculate_qed(self, mol) -> float:
        """
        QED (Quantitative Estimate of Drug-likeness) 계산

        QED는 0-1 범위의 값으로, 1에 가까울수록 약물 유사성이 높음

        Args:
            mol: RDKit molecule object

        Returns:
            QED score (0-1)
        """
        if mol is None:
            return None

        qed_score = QED.qed(mol)
        return round(qed_score, 3)

    def calculate_sa_score(self, mol) -> float:
        """
        Synthetic Accessibility Score 계산

        합성 가능성 점수 (1-10)
        - 1: 매우 쉬움
        - 10: 매우 어려움

        간소화된 버전 사용 (복잡도 기반)

        Args:
            mol: RDKit molecule object

        Returns:
            SA score (1-10)
        """
        if mol is None:
            return None

        # 간소화된 합성 접근성 평가
        # 실제로는 더 복잡한 알고리즘 사용
        num_atoms = mol.GetNumAtoms()
        num_rings = Lipinski.RingCount(mol)
        num_heteroatoms = Lipinski.NumHeteroatoms(mol)
        num_rotatable = Lipinski.NumRotatableBonds(mol)
        num_stereocenters = len(Chem.FindMolChiralCenters(mol, includeUnassigned=True))

        # 간단한 복잡도 계산
        complexity = (
            num_atoms * 0.1 +
            num_rings * 0.5 +
            num_heteroatoms * 0.3 +
            num_rotatable * 0.2 +
            num_stereocenters * 0.4
        )

        # Scale to 1-10 (간소화)
        sa_score = min(10, max(1, complexity / 5))

        return round(sa_score, 2)

    def check_pains(self, mol) -> Dict:
        """
        PAINS (Pan Assay Interference Compounds) 필터 확인

        PAINS는 잘못된 양성 결과를 일으킬 수 있는 화합물 구조

        Args:
            mol: RDKit molecule object

        Returns:
            Dict with PAINS check results
        """
        if mol is None:
            return None

        entry = self.pains_catalog.GetFirstMatch(mol)

        if entry is not None:
            return {
                'is_pains': True,
                'pains_alert': entry.GetDescription(),
                'pains_pass': False
            }
        else:
            return {
                'is_pains': False,
                'pains_alert': None,
                'pains_pass': True
            }

    def calculate_additional_properties(self, mol) -> Dict:
        """
        추가 분자 속성 계산

        Args:
            mol: RDKit molecule object

        Returns:
            Dict with additional properties
        """
        if mol is None:
            return None

        return {
            'num_atoms': mol.GetNumAtoms(),
            'num_heavy_atoms': mol.GetNumHeavyAtoms(),
            'num_aromatic_rings': Lipinski.NumAromaticRings(mol),
            'num_saturated_rings': Lipinski.NumSaturatedRings(mol),
            'num_aliphatic_rings': Lipinski.NumAliphaticRings(mol),
            'fraction_csp3': round(Lipinski.FractionCSpMol(mol), 3),
            'num_stereocenters': len(Chem.FindMolChiralCenters(mol, includeUnassigned=True))
        }

    def analyze_molecule(self, mol) -> Dict:
        """
        분자의 전체 약물성 분석

        Args:
            mol: RDKit molecule object

        Returns:
            Dict with complete druggability analysis
        """
        if mol is None:
            return None

        result = {}

        # Lipinski's Rule of 5
        result.update(self.lipinski_rule_of_five(mol))

        # Veber's Rule
        veber_result = self.veber_rule(mol)
        result.update(veber_result)

        # QED
        result['qed'] = self.calculate_qed(mol)

        # SA Score
        result['sa_score'] = self.calculate_sa_score(mol)

        # PAINS
        pains_result = self.check_pains(mol)
        result.update(pains_result)

        # Additional properties
        additional = self.calculate_additional_properties(mol)
        result.update(additional)

        # Overall druggability score (0-1)
        # Weighted combination of QED, RO5, Veber, and PAINS
        druggability_score = (
            result['qed'] * 0.4 +
            (1 - result['violations'] / 4) * 0.3 +
            (1 if result['veber_pass'] else 0) * 0.2 +
            (1 if result['pains_pass'] else 0) * 0.1
        )
        result['druggability_score'] = round(druggability_score, 3)

        # Classification
        if druggability_score >= 0.7:
            result['druggability_class'] = 'High'
        elif druggability_score >= 0.5:
            result['druggability_class'] = 'Medium'
        else:
            result['druggability_class'] = 'Low'

        return result

    def analyze_dataframe(self, df: pd.DataFrame) -> pd.DataFrame:
        """
        데이터프레임의 모든 분자 분석

        Args:
            df: DataFrame with 'mol' column

        Returns:
            DataFrame with druggability analysis results
        """
        results = []

        for idx, row in df.iterrows():
            mol = row.get('mol')
            analysis = self.analyze_molecule(mol)

            if analysis:
                result_row = row.to_dict()
                result_row.update(analysis)
                results.append(result_row)

        return pd.DataFrame(results)

    def filter_drug_like(self, df: pd.DataFrame,
                        min_qed: float = 0.5,
                        max_violations: int = 1,
                        require_veber: bool = True,
                        exclude_pains: bool = True) -> pd.DataFrame:
        """
        약물 유사 화합물 필터링

        Args:
            df: Analyzed DataFrame
            min_qed: Minimum QED score
            max_violations: Maximum RO5 violations
            require_veber: Require Veber's rule compliance
            exclude_pains: Exclude PAINS compounds

        Returns:
            Filtered DataFrame
        """
        filtered = df.copy()

        # Apply filters
        if 'qed' in filtered.columns:
            filtered = filtered[filtered['qed'] >= min_qed]

        if 'violations' in filtered.columns:
            filtered = filtered[filtered['violations'] <= max_violations]

        if require_veber and 'veber_pass' in filtered.columns:
            filtered = filtered[filtered['veber_pass'] == True]

        if exclude_pains and 'pains_pass' in filtered.columns:
            filtered = filtered[filtered['pains_pass'] == True]

        return filtered


def test_druggability():
    """테스트 함수"""
    analyzer = DruggabilityAnalyzer()

    # Test molecules
    test_smiles = [
        ("CC(=O)Oc1ccccc1C(=O)O", "Aspirin"),
        ("CN1C=NC2=C1C(=O)N(C(=O)N2C)C", "Caffeine"),
        ("Oc1ccc(cc1)/C=C/c2cc(O)cc(O)c2", "Resveratrol"),
    ]

    for smiles, name in test_smiles:
        mol = Chem.MolFromSmiles(smiles)
        print(f"\n{name}:")
        print(f"SMILES: {smiles}")

        result = analyzer.analyze_molecule(mol)
        print(f"Druggability Score: {result['druggability_score']}")
        print(f"QED: {result['qed']}")
        print(f"RO5 Pass: {result['ro5_pass']} (violations: {result['violations']})")
        print(f"Veber Pass: {result['veber_pass']}")
        print(f"PAINS: {result['is_pains']}")
        print(f"Classification: {result['druggability_class']}")


if __name__ == "__main__":
    test_druggability()
