"""
Novelty Checker Module

신규성 및 유사도 분석 모듈
- Tanimoto similarity
- 기존 약물 데이터베이스와 비교
- 신규 화합물 발굴
"""

from rdkit import Chem, DataStructs
from rdkit.Chem import AllChem, Descriptors
import pandas as pd
from typing import List, Dict, Tuple, Optional
import numpy as np
from collections import defaultdict


class NoveltyChecker:
    """신규성 평가기"""

    def __init__(self, reference_molecules: Optional[List] = None):
        """
        Initialize Novelty Checker

        Args:
            reference_molecules: List of reference molecules (known drugs)
        """
        self.reference_molecules = reference_molecules or []
        self.reference_fingerprints = []

        if self.reference_molecules:
            self._generate_reference_fingerprints()

    def _generate_reference_fingerprints(self, fp_type: str = 'morgan'):
        """
        참조 분자의 지문 생성

        Args:
            fp_type: Fingerprint type ('morgan', 'maccs', 'topological')
        """
        self.reference_fingerprints = []

        for mol in self.reference_molecules:
            if mol is None:
                continue

            if fp_type == 'morgan':
                fp = AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048)
            elif fp_type == 'maccs':
                fp = AllChem.GetMACCSKeysFingerprint(mol)
            elif fp_type == 'topological':
                fp = Chem.RDKFingerprint(mol)
            else:
                raise ValueError(f"Unknown fingerprint type: {fp_type}")

            self.reference_fingerprints.append(fp)

    def calculate_tanimoto_similarity(self, mol1, mol2, fp_type: str = 'morgan') -> float:
        """
        두 분자 간 Tanimoto 유사도 계산

        Args:
            mol1: First molecule
            mol2: Second molecule
            fp_type: Fingerprint type

        Returns:
            Tanimoto similarity (0-1)
        """
        if mol1 is None or mol2 is None:
            return 0.0

        # Generate fingerprints
        if fp_type == 'morgan':
            fp1 = AllChem.GetMorganFingerprintAsBitVect(mol1, 2, nBits=2048)
            fp2 = AllChem.GetMorganFingerprintAsBitVect(mol2, 2, nBits=2048)
        elif fp_type == 'maccs':
            fp1 = AllChem.GetMACCSKeysFingerprint(mol1)
            fp2 = AllChem.GetMACCSKeysFingerprint(mol2)
        elif fp_type == 'topological':
            fp1 = Chem.RDKFingerprint(mol1)
            fp2 = Chem.RDKFingerprint(mol2)
        else:
            raise ValueError(f"Unknown fingerprint type: {fp_type}")

        # Calculate Tanimoto similarity
        similarity = DataStructs.TanimotoSimilarity(fp1, fp2)
        return round(similarity, 4)

    def find_most_similar_reference(self, mol, fp_type: str = 'morgan') -> Tuple[float, int]:
        """
        참조 분자 중 가장 유사한 분자 찾기

        Args:
            mol: Query molecule
            fp_type: Fingerprint type

        Returns:
            (max_similarity, index of most similar molecule)
        """
        if not self.reference_fingerprints:
            return 0.0, -1

        # Generate query fingerprint
        if fp_type == 'morgan':
            query_fp = AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048)
        elif fp_type == 'maccs':
            query_fp = AllChem.GetMACCSKeysFingerprint(mol)
        elif fp_type == 'topological':
            query_fp = Chem.RDKFingerprint(mol)
        else:
            raise ValueError(f"Unknown fingerprint type: {fp_type}")

        # Calculate similarities
        similarities = [
            DataStructs.TanimotoSimilarity(query_fp, ref_fp)
            for ref_fp in self.reference_fingerprints
        ]

        max_similarity = max(similarities) if similarities else 0.0
        max_index = similarities.index(max_similarity) if similarities else -1

        return round(max_similarity, 4), max_index

    def calculate_diversity_score(self, molecules: List, fp_type: str = 'morgan') -> float:
        """
        분자 집합의 다양성 점수 계산

        평균 쌍별 유사도를 사용하여 다양성 측정
        다양성 점수 = 1 - 평균 유사도

        Args:
            molecules: List of molecules
            fp_type: Fingerprint type

        Returns:
            Diversity score (0-1), higher is more diverse
        """
        if len(molecules) < 2:
            return 0.0

        # Generate fingerprints
        fingerprints = []
        for mol in molecules:
            if mol is None:
                continue

            if fp_type == 'morgan':
                fp = AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048)
            elif fp_type == 'maccs':
                fp = AllChem.GetMACCSKeysFingerprint(mol)
            elif fp_type == 'topological':
                fp = Chem.RDKFingerprint(mol)
            else:
                raise ValueError(f"Unknown fingerprint type: {fp_type}")

            fingerprints.append(fp)

        # Calculate pairwise similarities
        similarities = []
        for i in range(len(fingerprints)):
            for j in range(i + 1, len(fingerprints)):
                sim = DataStructs.TanimotoSimilarity(fingerprints[i], fingerprints[j])
                similarities.append(sim)

        # Average similarity
        avg_similarity = np.mean(similarities) if similarities else 0.0

        # Diversity = 1 - average similarity
        diversity = 1 - avg_similarity

        return round(diversity, 4)

    def classify_novelty(self, mol, threshold: float = 0.5) -> Dict:
        """
        분자의 신규성 분류

        Args:
            mol: Query molecule
            threshold: Similarity threshold (default 0.5)

        Returns:
            Dict with novelty classification
        """
        max_sim, max_idx = self.find_most_similar_reference(mol)

        if max_sim >= 0.85:
            novelty_class = 'Known/Highly Similar'
            novelty_score = 0.0
        elif max_sim >= 0.70:
            novelty_class = 'Moderately Similar'
            novelty_score = 0.3
        elif max_sim >= threshold:
            novelty_class = 'Somewhat Novel'
            novelty_score = 0.6
        else:
            novelty_class = 'Highly Novel'
            novelty_score = 1.0

        return {
            'max_similarity': max_sim,
            'most_similar_index': max_idx,
            'novelty_class': novelty_class,
            'novelty_score': novelty_score,
            'is_novel': max_sim < threshold
        }

    def analyze_novelty_dataframe(self, df: pd.DataFrame,
                                  threshold: float = 0.5) -> pd.DataFrame:
        """
        데이터프레임의 모든 분자 신규성 분석

        Args:
            df: DataFrame with 'mol' column
            threshold: Similarity threshold

        Returns:
            DataFrame with novelty analysis
        """
        results = []

        for idx, row in df.iterrows():
            mol = row.get('mol')

            if mol is None:
                continue

            novelty = self.classify_novelty(mol, threshold)

            result_row = row.to_dict()
            result_row.update(novelty)
            results.append(result_row)

        return pd.DataFrame(results)

    def find_novel_molecules(self, df: pd.DataFrame,
                            threshold: float = 0.5,
                            min_novelty_score: float = 0.6) -> pd.DataFrame:
        """
        신규 분자 필터링

        Args:
            df: Analyzed DataFrame
            threshold: Similarity threshold
            min_novelty_score: Minimum novelty score

        Returns:
            Filtered DataFrame with novel molecules
        """
        # Analyze if not already done
        if 'novelty_score' not in df.columns:
            df = self.analyze_novelty_dataframe(df, threshold)

        # Filter novel molecules
        novel_df = df[df['novelty_score'] >= min_novelty_score].copy()

        # Sort by novelty score
        novel_df = novel_df.sort_values('novelty_score', ascending=False).reset_index(drop=True)

        return novel_df

    def cluster_by_similarity(self, molecules: List,
                             threshold: float = 0.7,
                             fp_type: str = 'morgan') -> List[List[int]]:
        """
        유사도 기반 클러스터링

        Args:
            molecules: List of molecules
            threshold: Similarity threshold for clustering
            fp_type: Fingerprint type

        Returns:
            List of clusters (each cluster is a list of molecule indices)
        """
        # Generate fingerprints
        fingerprints = []
        for mol in molecules:
            if mol is None:
                fingerprints.append(None)
                continue

            if fp_type == 'morgan':
                fp = AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048)
            elif fp_type == 'maccs':
                fp = AllChem.GetMACCSKeysFingerprint(mol)
            elif fp_type == 'topological':
                fp = Chem.RDKFingerprint(mol)
            else:
                raise ValueError(f"Unknown fingerprint type: {fp_type}")

            fingerprints.append(fp)

        # Simple leader-based clustering
        clusters = []
        assigned = [False] * len(molecules)

        for i in range(len(molecules)):
            if assigned[i] or fingerprints[i] is None:
                continue

            # Start new cluster with this molecule as leader
            cluster = [i]
            assigned[i] = True

            # Find similar molecules
            for j in range(i + 1, len(molecules)):
                if assigned[j] or fingerprints[j] is None:
                    continue

                sim = DataStructs.TanimotoSimilarity(fingerprints[i], fingerprints[j])

                if sim >= threshold:
                    cluster.append(j)
                    assigned[j] = True

            clusters.append(cluster)

        return clusters

    def get_diversity_matrix(self, molecules: List,
                            fp_type: str = 'morgan') -> np.ndarray:
        """
        분자 간 유사도 행렬 계산

        Args:
            molecules: List of molecules
            fp_type: Fingerprint type

        Returns:
            Similarity matrix (n x n)
        """
        n = len(molecules)
        similarity_matrix = np.zeros((n, n))

        # Generate fingerprints
        fingerprints = []
        for mol in molecules:
            if mol is None:
                fingerprints.append(None)
                continue

            if fp_type == 'morgan':
                fp = AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048)
            elif fp_type == 'maccs':
                fp = AllChem.GetMACCSKeysFingerprint(mol)
            elif fp_type == 'topological':
                fp = Chem.RDKFingerprint(mol)
            else:
                raise ValueError(f"Unknown fingerprint type: {fp_type}")

            fingerprints.append(fp)

        # Calculate pairwise similarities
        for i in range(n):
            for j in range(i, n):
                if fingerprints[i] is None or fingerprints[j] is None:
                    sim = 0.0
                else:
                    sim = DataStructs.TanimotoSimilarity(fingerprints[i], fingerprints[j])

                similarity_matrix[i, j] = sim
                similarity_matrix[j, i] = sim

        return similarity_matrix


def test_novelty_checker():
    """테스트 함수"""
    # Reference molecules (known drugs)
    reference_smiles = [
        "CC(=O)Oc1ccccc1C(=O)O",  # Aspirin
        "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",  # Caffeine
    ]

    reference_mols = [Chem.MolFromSmiles(s) for s in reference_smiles]

    # Initialize checker
    checker = NoveltyChecker(reference_molecules=reference_mols)

    # Test molecules
    test_molecules = [
        ("CC(=O)Oc1ccccc1C(=O)O", "Aspirin (exact match)"),
        ("CC(=O)Oc1ccccc1C(=O)OC", "Aspirin derivative"),
        ("Oc1ccc(cc1)/C=C/c2cc(O)cc(O)c2", "Resveratrol (novel)"),
    ]

    print("Novelty Analysis:")
    for smiles, name in test_molecules:
        mol = Chem.MolFromSmiles(smiles)
        novelty = checker.classify_novelty(mol)

        print(f"\n{name}:")
        print(f"  Max Similarity: {novelty['max_similarity']}")
        print(f"  Novelty Class: {novelty['novelty_class']}")
        print(f"  Novelty Score: {novelty['novelty_score']}")
        print(f"  Is Novel: {novelty['is_novel']}")


if __name__ == "__main__":
    test_novelty_checker()
