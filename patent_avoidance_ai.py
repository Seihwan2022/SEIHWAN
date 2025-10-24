"""
Patent-Avoidance Molecular Generative AI
특허 회피 분자 생성형 AI

ADMET 특성을 고려하면서 특허를 회피하는 신규 분자를 생성하는 통합 시스템
"""

import numpy as np
from typing import List, Dict, Tuple, Optional
from rdkit import Chem
import time

from molecular_generator import MolecularGenerator
from admet_predictor import ADMETPredictor
from patent_checker import PatentChecker


class PatentAvoidanceAI:
    """특허 회피 분자 생성 AI 클래스"""

    def __init__(self,
                 patent_db_path: str = "patent_database.json",
                 similarity_threshold: float = 0.85,
                 min_admet_score: float = 0.6,
                 seed: Optional[int] = None):
        """
        Args:
            patent_db_path: 특허 데이터베이스 경로
            similarity_threshold: 특허 유사성 임계값
            min_admet_score: 최소 ADMET 점수
            seed: 난수 생성 시드
        """
        self.generator = MolecularGenerator(seed=seed)
        self.admet_predictor = ADMETPredictor()
        self.patent_checker = PatentChecker(patent_db_path)

        self.similarity_threshold = similarity_threshold
        self.min_admet_score = min_admet_score

        print("Patent-Avoidance AI Initialized")
        print(f"  - Patent Database: {len(self.patent_checker.patents)} patents")
        print(f"  - Similarity Threshold: {similarity_threshold}")
        print(f"  - Min ADMET Score: {min_admet_score}")

    def generate_novel_molecules(self,
                                template_smiles: Optional[str] = None,
                                num_candidates: int = 100,
                                num_final: int = 10,
                                optimize_for: str = "both") -> List[Dict]:
        """
        특허를 회피하는 신규 분자 생성

        Args:
            template_smiles: 템플릿 분자 SMILES (선택적)
            num_candidates: 생성할 후보 분자 수
            num_final: 최종 선택할 분자 수
            optimize_for: 최적화 목표 ("admet", "patent", "both")

        Returns:
            최종 선택된 분자 정보 리스트
        """
        print(f"\n{'='*60}")
        print("Generating Novel Patent-Avoiding Molecules")
        print(f"{'='*60}")

        start_time = time.time()

        # 1단계: 분자 생성
        print(f"\nStep 1: Generating {num_candidates} candidate molecules...")
        candidates = self.generator.generate_diverse_library(
            template_smiles=template_smiles,
            library_size=num_candidates
        )
        print(f"  Generated {len(candidates)} valid molecules")

        if not candidates:
            print("Error: No valid molecules generated")
            return []

        # 2단계: ADMET 예측
        print("\nStep 2: Predicting ADMET properties...")
        molecules_with_admet = []

        for i, smiles in enumerate(candidates):
            if (i + 1) % 20 == 0:
                print(f"  Progress: {i+1}/{len(candidates)}")

            admet_result = self.admet_predictor.predict_all(smiles)

            if 'error' not in admet_result:
                molecules_with_admet.append({
                    'smiles': smiles,
                    'admet': admet_result,
                    'admet_score': admet_result['overall_score']
                })

        print(f"  ADMET prediction completed: {len(molecules_with_admet)} molecules")

        # 3단계: ADMET 필터링
        print(f"\nStep 3: Filtering by ADMET score (>= {self.min_admet_score})...")
        filtered_molecules = [
            mol for mol in molecules_with_admet
            if mol['admet_score'] >= self.min_admet_score
        ]
        print(f"  {len(filtered_molecules)} molecules passed ADMET filter")

        if not filtered_molecules:
            print("Warning: No molecules passed ADMET filter, using all candidates")
            filtered_molecules = molecules_with_admet

        # 4단계: 특허 유사성 검사
        print("\nStep 4: Checking patent similarity...")
        molecules_with_patent = []

        for i, mol in enumerate(filtered_molecules):
            if (i + 1) % 20 == 0:
                print(f"  Progress: {i+1}/{len(filtered_molecules)}")

            patent_result = self.patent_checker.check_similarity(
                mol['smiles'],
                similarity_threshold=self.similarity_threshold
            )

            mol['patent'] = patent_result
            mol['patent_avoidance_score'] = patent_result['avoidance_score']
            mol['is_patent_safe'] = not patent_result['is_similar']

            molecules_with_patent.append(mol)

        print(f"  Patent checking completed")

        # 5단계: 특허 회피 필터링
        patent_safe = [mol for mol in molecules_with_patent if mol['is_patent_safe']]
        print(f"  {len(patent_safe)} molecules are patent-safe")

        # 6단계: 다목적 최적화 점수 계산
        print("\nStep 5: Calculating multi-objective optimization scores...")
        final_candidates = patent_safe if patent_safe else molecules_with_patent

        for mol in final_candidates:
            mol['combined_score'] = self._calculate_combined_score(
                mol,
                optimize_for=optimize_for
            )

        # 7단계: 최종 선택
        print(f"\nStep 6: Selecting top {num_final} molecules...")
        final_candidates.sort(key=lambda x: x['combined_score'], reverse=True)
        final_molecules = final_candidates[:num_final]

        # 8단계: 다양성 확인
        diversity_score = self.patent_checker.calculate_diversity_score(
            [mol['smiles'] for mol in final_molecules]
        )

        elapsed_time = time.time() - start_time

        print(f"\n{'='*60}")
        print("Generation Complete!")
        print(f"{'='*60}")
        print(f"Total time: {elapsed_time:.2f} seconds")
        print(f"Diversity score: {diversity_score:.4f}")
        print(f"\nTop {len(final_molecules)} molecules:")

        for i, mol in enumerate(final_molecules, 1):
            print(f"\n{i}. SMILES: {mol['smiles']}")
            print(f"   Combined Score: {mol['combined_score']:.4f}")
            print(f"   ADMET Score: {mol['admet_score']:.4f}")
            print(f"   Patent Avoidance: {mol['patent_avoidance_score']:.4f}")
            print(f"   Patent Safe: {mol['is_patent_safe']}")

        return final_molecules

    def optimize_molecule(self,
                         smiles: str,
                         num_variants: int = 50,
                         num_final: int = 5) -> List[Dict]:
        """
        기존 분자를 최적화하여 특허를 회피하면서 ADMET 개선

        Args:
            smiles: 원본 분자 SMILES
            num_variants: 생성할 변이체 수
            num_final: 최종 선택 수

        Returns:
            최적화된 분자 리스트
        """
        print(f"\n{'='*60}")
        print("Optimizing Molecule")
        print(f"{'='*60}")
        print(f"Original SMILES: {smiles}")

        # 원본 분자 평가
        print("\nEvaluating original molecule...")
        original_admet = self.admet_predictor.predict_all(smiles)
        original_patent = self.patent_checker.check_similarity(
            smiles,
            similarity_threshold=self.similarity_threshold
        )

        print(f"  Original ADMET: {original_admet['overall_score']:.4f}")
        print(f"  Original Patent Avoidance: {original_patent['avoidance_score']:.4f}")

        # 변이체 생성
        print(f"\nGenerating {num_variants} variants...")
        variants = []

        # 다양한 전략으로 변이체 생성
        bio_variants = self.generator.bioisosteric_replacement(
            smiles,
            num_variants=num_variants // 3
        )
        struct_variants = self.generator.modify_structure(
            smiles,
            num_variants=num_variants // 3
        )
        scaffold_variants = self.generator.scaffold_hop(
            smiles,
            num_variants=num_variants // 3
        )

        all_variants = list(set(bio_variants + struct_variants + scaffold_variants))
        print(f"  Generated {len(all_variants)} unique variants")

        # 변이체 평가
        print("\nEvaluating variants...")
        evaluated_variants = []

        for variant_smiles in all_variants:
            admet = self.admet_predictor.predict_all(variant_smiles)
            patent = self.patent_checker.check_similarity(
                variant_smiles,
                similarity_threshold=self.similarity_threshold
            )

            if 'error' not in admet:
                evaluated_variants.append({
                    'smiles': variant_smiles,
                    'admet': admet,
                    'admet_score': admet['overall_score'],
                    'patent': patent,
                    'patent_avoidance_score': patent['avoidance_score'],
                    'is_patent_safe': not patent['is_similar'],
                    'combined_score': self._calculate_combined_score({
                        'admet_score': admet['overall_score'],
                        'patent_avoidance_score': patent['avoidance_score'],
                        'is_patent_safe': not patent['is_similar']
                    })
                })

        # 원본보다 개선된 것만 선택
        improved_variants = [
            v for v in evaluated_variants
            if (v['admet_score'] >= original_admet['overall_score'] or
                v['patent_avoidance_score'] > original_patent['avoidance_score'])
        ]

        print(f"  {len(improved_variants)} variants showed improvement")

        # 최종 선택
        improved_variants.sort(key=lambda x: x['combined_score'], reverse=True)
        final_variants = improved_variants[:num_final]

        print(f"\n{'='*60}")
        print(f"Top {len(final_variants)} optimized molecules:")
        print(f"{'='*60}")

        for i, mol in enumerate(final_variants, 1):
            print(f"\n{i}. SMILES: {mol['smiles']}")
            print(f"   Combined Score: {mol['combined_score']:.4f}")
            print(f"   ADMET: {mol['admet_score']:.4f} "
                  f"(Δ{mol['admet_score'] - original_admet['overall_score']:+.4f})")
            print(f"   Patent Avoidance: {mol['patent_avoidance_score']:.4f} "
                  f"(Δ{mol['patent_avoidance_score'] - original_patent['avoidance_score']:+.4f})")
            print(f"   Patent Safe: {mol['is_patent_safe']}")

        return final_variants

    def evaluate_molecule(self, smiles: str) -> Dict:
        """
        단일 분자 종합 평가

        Args:
            smiles: 분자 SMILES

        Returns:
            평가 결과
        """
        print(f"\nEvaluating: {smiles}")

        # ADMET 예측
        admet_result = self.admet_predictor.predict_all(smiles)

        # 특허 검사
        patent_result = self.patent_checker.check_similarity(
            smiles,
            similarity_threshold=self.similarity_threshold
        )

        # 종합 점수
        combined_score = self._calculate_combined_score({
            'admet_score': admet_result.get('overall_score', 0.0),
            'patent_avoidance_score': patent_result.get('avoidance_score', 0.0),
            'is_patent_safe': not patent_result.get('is_similar', True)
        })

        result = {
            'smiles': smiles,
            'admet': admet_result,
            'patent': patent_result,
            'combined_score': combined_score,
            'recommendation': self._get_recommendation(admet_result, patent_result)
        }

        return result

    def _calculate_combined_score(self, molecule: Dict, optimize_for: str = "both") -> float:
        """
        다목적 최적화 점수 계산

        Args:
            molecule: 분자 정보
            optimize_for: 최적화 목표

        Returns:
            종합 점수
        """
        admet_score = molecule.get('admet_score', 0.0)
        patent_score = molecule.get('patent_avoidance_score', 0.0)
        is_safe = molecule.get('is_patent_safe', False)

        if optimize_for == "admet":
            # ADMET만 최적화
            combined = admet_score * 0.8 + patent_score * 0.2
        elif optimize_for == "patent":
            # 특허 회피만 최적화
            combined = admet_score * 0.3 + patent_score * 0.7
        else:  # "both"
            # 균형잡힌 최적화
            combined = admet_score * 0.5 + patent_score * 0.5

        # 특허 안전하면 보너스
        if is_safe:
            combined += 0.1

        return round(min(1.0, combined), 4)

    def _get_recommendation(self, admet_result: Dict, patent_result: Dict) -> str:
        """분자에 대한 추천 메시지"""
        admet_score = admet_result.get('overall_score', 0.0)
        patent_safe = not patent_result.get('is_similar', True)
        patent_score = patent_result.get('avoidance_score', 0.0)

        if admet_score >= 0.7 and patent_safe:
            return "Excellent candidate - Good ADMET and patent-safe"
        elif admet_score >= 0.7 and patent_score >= 0.7:
            return "Good candidate - Strong ADMET and low patent risk"
        elif admet_score >= 0.6 and patent_safe:
            return "Acceptable candidate - Decent ADMET and patent-safe"
        elif patent_safe and admet_score >= 0.5:
            return "Consider for optimization - Patent-safe but ADMET needs improvement"
        elif admet_score >= 0.7:
            return "Patent risk - Good ADMET but may infringe patents"
        else:
            return "Not recommended - Both ADMET and patent issues"


def generate_patent_avoiding_molecules(
    template_smiles: Optional[str] = None,
    num_molecules: int = 10,
    patent_db_path: str = "patent_database.json",
    similarity_threshold: float = 0.85,
    min_admet_score: float = 0.6
) -> List[Dict]:
    """
    특허 회피 분자 생성 편의 함수

    Args:
        template_smiles: 템플릿 분자 SMILES
        num_molecules: 생성할 분자 수
        patent_db_path: 특허 DB 경로
        similarity_threshold: 유사성 임계값
        min_admet_score: 최소 ADMET 점수

    Returns:
        생성된 분자 리스트
    """
    ai = PatentAvoidanceAI(
        patent_db_path=patent_db_path,
        similarity_threshold=similarity_threshold,
        min_admet_score=min_admet_score
    )

    return ai.generate_novel_molecules(
        template_smiles=template_smiles,
        num_candidates=num_molecules * 10,
        num_final=num_molecules
    )


if __name__ == "__main__":
    # 샘플 특허 데이터베이스 생성 (없을 경우)
    import os
    if not os.path.exists("patent_database.json"):
        from patent_checker import create_sample_patent_database
        create_sample_patent_database()

    # AI 초기화
    ai = PatentAvoidanceAI(
        patent_db_path="patent_database.json",
        similarity_threshold=0.85,
        min_admet_score=0.6,
        seed=42
    )

    # 테스트 1: 템플릿 없이 신규 분자 생성
    print("\n" + "="*60)
    print("TEST 1: Generate Novel Molecules (No Template)")
    print("="*60)

    novel_molecules = ai.generate_novel_molecules(
        template_smiles=None,
        num_candidates=50,
        num_final=5
    )

    # 테스트 2: 템플릿 기반 생성
    print("\n\n" + "="*60)
    print("TEST 2: Generate Molecules from Template")
    print("="*60)

    # 아스피린 유사체 생성
    aspirin_template = "CC(=O)Oc1ccccc1C(=O)O"
    template_based = ai.generate_novel_molecules(
        template_smiles=aspirin_template,
        num_candidates=50,
        num_final=5
    )

    # 테스트 3: 분자 최적화
    print("\n\n" + "="*60)
    print("TEST 3: Optimize Existing Molecule")
    print("="*60)

    # 이부프로펜 최적화
    ibuprofen = "CC(C)Cc1ccc(cc1)C(C)C(=O)O"
    optimized = ai.optimize_molecule(
        smiles=ibuprofen,
        num_variants=30,
        num_final=3
    )
