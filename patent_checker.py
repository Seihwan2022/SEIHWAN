"""
Patent Similarity Checker
특허 유사성 검사 모듈

분자 지문(fingerprint)과 Tanimoto 계수를 사용하여
새로운 분자가 기존 특허와 유사한지 확인합니다.
"""

import json
import os
from typing import List, Dict, Tuple, Optional
from rdkit import Chem
from rdkit.Chem import AllChem, MACCSkeys, DataStructs
from rdkit import DataStructs
import numpy as np


class PatentChecker:
    """특허 유사성 검사 클래스"""

    def __init__(self, patent_db_path: str = "patent_database.json"):
        """
        Args:
            patent_db_path: 특허 데이터베이스 JSON 파일 경로
        """
        self.patent_db_path = patent_db_path
        self.patents = []
        self.patent_fps = []  # 특허 분자의 지문 캐시

        # 특허 데이터베이스 로드
        self.load_patents()

    def load_patents(self):
        """특허 데이터베이스 로드"""
        if os.path.exists(self.patent_db_path):
            try:
                with open(self.patent_db_path, 'r', encoding='utf-8') as f:
                    self.patents = json.load(f)

                # 분자 지문 사전 계산
                self._precompute_fingerprints()

                print(f"Loaded {len(self.patents)} patents from database")
            except Exception as e:
                print(f"Error loading patent database: {e}")
                self.patents = []
        else:
            print(f"Patent database not found: {self.patent_db_path}")
            self.patents = []

    def save_patents(self):
        """특허 데이터베이스 저장"""
        try:
            with open(self.patent_db_path, 'w', encoding='utf-8') as f:
                json.dump(self.patents, f, indent=2, ensure_ascii=False)
            print(f"Saved {len(self.patents)} patents to database")
        except Exception as e:
            print(f"Error saving patent database: {e}")

    def add_patent(self, smiles: str, patent_id: str,
                   patent_title: str = "", patent_date: str = ""):
        """
        특허 추가

        Args:
            smiles: 분자 SMILES
            patent_id: 특허 ID
            patent_title: 특허 제목
            patent_date: 특허 날짜
        """
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            print(f"Invalid SMILES: {smiles}")
            return False

        # 정규화된 SMILES 사용
        canonical_smiles = Chem.MolToSmiles(mol)

        patent_entry = {
            'smiles': canonical_smiles,
            'patent_id': patent_id,
            'title': patent_title,
            'date': patent_date
        }

        self.patents.append(patent_entry)
        self._precompute_fingerprints()

        return True

    def _precompute_fingerprints(self):
        """특허 분자들의 지문을 사전 계산"""
        self.patent_fps = []

        for patent in self.patents:
            mol = Chem.MolFromSmiles(patent['smiles'])
            if mol:
                # ECFP4 (Morgan fingerprint with radius 2)
                fp = AllChem.GetMorganFingerprintAsBitVect(mol, radius=2, nBits=2048)
                self.patent_fps.append(fp)
            else:
                self.patent_fps.append(None)

    def check_similarity(self, smiles: str,
                        similarity_threshold: float = 0.85) -> Dict:
        """
        분자의 특허 유사성 검사

        Args:
            smiles: 검사할 분자 SMILES
            similarity_threshold: 유사성 임계값 (0-1)

        Returns:
            유사성 검사 결과
        """
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return {
                'error': 'Invalid SMILES',
                'is_similar': False
            }

        if not self.patents:
            return {
                'is_similar': False,
                'similar_patents': [],
                'max_similarity': 0.0,
                'message': 'No patents in database'
            }

        # 쿼리 분자의 지문 생성
        query_fp = AllChem.GetMorganFingerprintAsBitVect(mol, radius=2, nBits=2048)

        # 모든 특허와 유사성 계산
        similarities = []
        similar_patents = []

        for i, (patent, patent_fp) in enumerate(zip(self.patents, self.patent_fps)):
            if patent_fp is None:
                continue

            # Tanimoto 계수 계산
            tanimoto = DataStructs.TanimotoSimilarity(query_fp, patent_fp)
            similarities.append(tanimoto)

            # 임계값 이상이면 기록
            if tanimoto >= similarity_threshold:
                similar_patents.append({
                    'patent_id': patent['patent_id'],
                    'title': patent['title'],
                    'date': patent['date'],
                    'smiles': patent['smiles'],
                    'similarity': round(tanimoto, 4)
                })

        # 유사성 순으로 정렬
        similar_patents.sort(key=lambda x: x['similarity'], reverse=True)

        max_similarity = max(similarities) if similarities else 0.0

        # 특허 회피 점수 계산 (1 - max_similarity)
        avoidance_score = 1.0 - max_similarity

        result = {
            'is_similar': len(similar_patents) > 0,
            'similar_patents': similar_patents[:10],  # 상위 10개만
            'max_similarity': round(max_similarity, 4),
            'avoidance_score': round(avoidance_score, 4),
            'status': self._get_status(max_similarity, similarity_threshold)
        }

        return result

    def batch_check(self, smiles_list: List[str],
                   similarity_threshold: float = 0.85) -> List[Dict]:
        """
        여러 분자의 특허 유사성 일괄 검사

        Args:
            smiles_list: 분자 SMILES 리스트
            similarity_threshold: 유사성 임계값

        Returns:
            각 분자의 유사성 검사 결과 리스트
        """
        results = []

        for smiles in smiles_list:
            result = self.check_similarity(smiles, similarity_threshold)
            result['smiles'] = smiles
            results.append(result)

        return results

    def filter_novel_molecules(self, smiles_list: List[str],
                               similarity_threshold: float = 0.85) -> List[str]:
        """
        특허와 유사하지 않은 새로운 분자만 필터링

        Args:
            smiles_list: 분자 SMILES 리스트
            similarity_threshold: 유사성 임계값

        Returns:
            필터링된 분자 SMILES 리스트
        """
        novel_molecules = []

        for smiles in smiles_list:
            result = self.check_similarity(smiles, similarity_threshold)
            if not result.get('is_similar', True):
                novel_molecules.append(smiles)

        return novel_molecules

    def calculate_diversity_score(self, smiles_list: List[str]) -> float:
        """
        분자 집합의 다양성 점수 계산

        Args:
            smiles_list: 분자 SMILES 리스트

        Returns:
            다양성 점수 (0-1)
        """
        if len(smiles_list) < 2:
            return 0.0

        # 각 분자의 지문 생성
        fps = []
        for smiles in smiles_list:
            mol = Chem.MolFromSmiles(smiles)
            if mol:
                fp = AllChem.GetMorganFingerprintAsBitVect(mol, radius=2, nBits=2048)
                fps.append(fp)

        if len(fps) < 2:
            return 0.0

        # 모든 쌍의 평균 비유사성 계산
        dissimilarities = []
        for i in range(len(fps)):
            for j in range(i + 1, len(fps)):
                tanimoto = DataStructs.TanimotoSimilarity(fps[i], fps[j])
                dissimilarities.append(1.0 - tanimoto)

        # 평균 비유사성이 다양성 점수
        diversity_score = np.mean(dissimilarities)

        return round(diversity_score, 4)

    def get_most_similar_patent(self, smiles: str) -> Optional[Dict]:
        """
        가장 유사한 특허 찾기

        Args:
            smiles: 분자 SMILES

        Returns:
            가장 유사한 특허 정보
        """
        result = self.check_similarity(smiles, similarity_threshold=0.0)

        if result.get('similar_patents'):
            return result['similar_patents'][0]
        return None

    def _get_status(self, similarity: float, threshold: float) -> str:
        """유사성 점수에 따른 상태 반환"""
        if similarity >= threshold:
            return "Too Similar - High Patent Risk"
        elif similarity >= threshold - 0.1:
            return "Moderately Similar - Medium Patent Risk"
        elif similarity >= 0.5:
            return "Somewhat Similar - Low Patent Risk"
        else:
            return "Novel - Safe from Patent Issues"

    def get_statistics(self) -> Dict:
        """특허 데이터베이스 통계"""
        if not self.patents:
            return {
                'total_patents': 0,
                'message': 'No patents in database'
            }

        # 특허 날짜별 분포 등 통계 계산 가능
        return {
            'total_patents': len(self.patents),
            'valid_patents': sum(1 for fp in self.patent_fps if fp is not None)
        }


def check_patent_similarity(smiles: str, patent_db_path: str = "patent_database.json",
                           similarity_threshold: float = 0.85) -> Dict:
    """
    특허 유사성 검사 편의 함수

    Args:
        smiles: 분자 SMILES
        patent_db_path: 특허 DB 경로
        similarity_threshold: 유사성 임계값

    Returns:
        유사성 검사 결과
    """
    checker = PatentChecker(patent_db_path)
    return checker.check_similarity(smiles, similarity_threshold)


def create_sample_patent_database(output_path: str = "patent_database.json"):
    """
    샘플 특허 데이터베이스 생성

    Args:
        output_path: 출력 파일 경로
    """
    # 실제 약물 분자들을 샘플 특허로 사용
    sample_patents = [
        {
            'smiles': 'CC(=O)Oc1ccccc1C(=O)O',
            'patent_id': 'US-001',
            'title': 'Aspirin - Analgesic compound',
            'date': '1899-01-01'
        },
        {
            'smiles': 'CN1C=NC2=C1C(=O)N(C(=O)N2C)C',
            'patent_id': 'US-002',
            'title': 'Caffeine - Stimulant compound',
            'date': '1819-01-01'
        },
        {
            'smiles': 'CC(C)Cc1ccc(cc1)C(C)C(=O)O',
            'patent_id': 'US-003',
            'title': 'Ibuprofen - Anti-inflammatory drug',
            'date': '1961-01-01'
        },
        {
            'smiles': 'CC(C)(C)NCC(c1ccc(c(c1)CO)O)O',
            'patent_id': 'US-004',
            'title': 'Salbutamol - Bronchodilator',
            'date': '1966-01-01'
        },
        {
            'smiles': 'CN(C)CCC=C1c2ccccc2CCc3ccccc13',
            'patent_id': 'US-005',
            'title': 'Amitriptyline - Antidepressant',
            'date': '1960-01-01'
        },
        {
            'smiles': 'Cc1c(c2ccccc2n1CC(=O)O)CCN3CCC(CC3)c4noc5ccccc45',
            'patent_id': 'US-006',
            'title': 'Ketorolac - Pain relief medication',
            'date': '1989-01-01'
        },
        {
            'smiles': 'COc1ccc2c(c1)c(c[nH]2)CCN',
            'patent_id': 'US-007',
            'title': 'Melatonin - Sleep hormone',
            'date': '1958-01-01'
        },
        {
            'smiles': 'CC(=O)Nc1ccc(O)cc1',
            'patent_id': 'US-008',
            'title': 'Paracetamol - Fever reducer',
            'date': '1877-01-01'
        },
        {
            'smiles': 'CN1CCC(CC1)OC(=O)C(CO)c2ccccc2',
            'patent_id': 'US-009',
            'title': 'Atropine - Anticholinergic drug',
            'date': '1831-01-01'
        },
        {
            'smiles': 'C[C@H]1CC[C@H]2[C@@H]([C@@H]3[C@H](O3)[C@@H]4[C@@H]([C@H]([C@H]([C@@H](O4)O[C@@H]5[C@H](C[C@@H]([C@@H](O5)O[C@@H]6CC[C@]7([C@H]8CC[C@]9([C@H]([C@@H]8CC=C7C6)CC[C@@H]9[C@H](C)CCCC(C)C)C)C)C)O)C)O)O)C[C@@]12C',
            'patent_id': 'US-010',
            'title': 'Ivermectin - Antiparasitic drug',
            'date': '1975-01-01'
        }
    ]

    try:
        with open(output_path, 'w', encoding='utf-8') as f:
            json.dump(sample_patents, f, indent=2, ensure_ascii=False)
        print(f"Created sample patent database with {len(sample_patents)} patents")
        return True
    except Exception as e:
        print(f"Error creating sample database: {e}")
        return False


if __name__ == "__main__":
    # 샘플 데이터베이스 생성
    print("Creating sample patent database...")
    create_sample_patent_database()

    # 특허 검사 테스트
    print("\n" + "=" * 60)
    print("Testing Patent Checker")
    print("=" * 60)

    checker = PatentChecker("patent_database.json")

    # 테스트 분자들
    test_molecules = [
        ("CC(=O)Oc1ccccc1C(=O)O", "Aspirin (같은 구조)"),
        ("CC(=O)Oc1ccccc1C(=O)N", "Aspirin 유사체 (O->N)"),
        ("c1ccc2ccccc2c1", "Naphthalene (다른 구조)")
    ]

    for smiles, name in test_molecules:
        print(f"\nTesting: {name}")
        print(f"SMILES: {smiles}")
        result = checker.check_similarity(smiles, similarity_threshold=0.85)

        print(f"Status: {result['status']}")
        print(f"Max Similarity: {result['max_similarity']}")
        print(f"Avoidance Score: {result['avoidance_score']}")

        if result['is_similar']:
            print(f"Similar Patents Found: {len(result['similar_patents'])}")
            for patent in result['similar_patents'][:3]:
                print(f"  - {patent['patent_id']}: {patent['title']} "
                      f"(similarity: {patent['similarity']})")

    # 다양성 점수 테스트
    print("\n" + "=" * 60)
    print("Testing Diversity Score")
    print("=" * 60)

    diverse_set = [
        "CC(=O)Oc1ccccc1C(=O)O",  # Aspirin
        "c1ccccc1",  # Benzene
        "C1CCCCC1",  # Cyclohexane
    ]

    diversity = checker.calculate_diversity_score(diverse_set)
    print(f"Diversity Score: {diversity}")
