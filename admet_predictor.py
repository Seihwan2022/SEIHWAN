"""
ADMET Property Predictor
ADMET (Absorption, Distribution, Metabolism, Excretion, Toxicity) 예측 모듈

분자의 약물학적 특성을 예측하여 약물 개발 가능성을 평가합니다.
"""

import numpy as np
from rdkit import Chem
from rdkit.Chem import Descriptors, Lipinski, Crippen, rdMolDescriptors
from rdkit.Chem import AllChem
from typing import Dict, List, Tuple, Optional
import warnings

warnings.filterwarnings('ignore')


class ADMETPredictor:
    """ADMET 특성 예측 클래스"""

    def __init__(self):
        """ADMET 예측기 초기화"""
        # PAINS (Pan-Assay Interference Compounds) 패턴
        # 거짓 양성을 유발하는 문제가 있는 화학 구조
        self.pains_patterns = [
            'C1=CC=CC=C1N=NC1=CC=CC=C1',  # 아조 화합물
            'C=CC=O',  # 알파,베타-불포화 카보닐
            'C1=CC=CC=C1[N+](=O)[O-]',  # 니트로 방향족
            '[C;R]~[N;R]~[N;R]',  # 하이드라존
        ]

        # CYP 저해 패턴 (간소화)
        self.cyp_inhibitor_patterns = [
            'c1ccccc1N',  # 아닐린
            'c1cc2ccccc2cc1',  # 나프탈렌
            'c1ccc2[nH]ccc2c1',  # 인돌
        ]

    def predict_all(self, smiles: str) -> Dict:
        """
        모든 ADMET 특성 예측

        Args:
            smiles: 분자 SMILES

        Returns:
            ADMET 예측 결과 딕셔너리
        """
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return self._get_empty_result()

        result = {
            'smiles': smiles,
            'absorption': self.predict_absorption(mol),
            'distribution': self.predict_distribution(mol),
            'metabolism': self.predict_metabolism(mol),
            'excretion': self.predict_excretion(mol),
            'toxicity': self.predict_toxicity(mol),
            'druglikeness': self.predict_druglikeness(mol),
            'overall_score': 0.0
        }

        # 전체 점수 계산 (가중 평균)
        weights = {
            'absorption': 0.20,
            'distribution': 0.15,
            'metabolism': 0.15,
            'excretion': 0.10,
            'toxicity': 0.25,
            'druglikeness': 0.15
        }

        overall_score = 0.0
        for key, weight in weights.items():
            if 'score' in result[key]:
                overall_score += result[key]['score'] * weight

        result['overall_score'] = round(overall_score, 2)

        return result

    def predict_absorption(self, mol) -> Dict:
        """
        흡수 (Absorption) 특성 예측
        - Caco-2 투과성
        - 경구 생체이용률
        - 용해도

        Args:
            mol: RDKit 분자 객체

        Returns:
            흡수 예측 결과
        """
        try:
            # 분자 특성 계산
            mw = Descriptors.MolWt(mol)
            logp = Crippen.MolLogP(mol)
            tpsa = rdMolDescriptors.CalcTPSA(mol)
            hbd = Descriptors.NumHDonors(mol)
            hba = Descriptors.NumHAcceptors(mol)
            rotatable = Descriptors.NumRotatableBonds(mol)

            # Caco-2 투과성 예측 (간소화된 모델)
            # 높은 TPSA와 HBD는 낮은 투과성과 연관
            if tpsa < 60 and hbd < 3:
                caco2_class = "High"
                caco2_score = 1.0
            elif tpsa < 90 and hbd < 5:
                caco2_class = "Medium"
                caco2_score = 0.6
            else:
                caco2_class = "Low"
                caco2_score = 0.3

            # 경구 생체이용률 예측
            # Lipinski's Rule of Five와 Veber's rule 기반
            bioavailability_score = 1.0

            if mw > 500:
                bioavailability_score -= 0.2
            if logp > 5 or logp < -0.5:
                bioavailability_score -= 0.2
            if hbd > 5:
                bioavailability_score -= 0.15
            if hba > 10:
                bioavailability_score -= 0.15
            if tpsa > 140:
                bioavailability_score -= 0.15
            if rotatable > 10:
                bioavailability_score -= 0.15

            bioavailability_score = max(0.0, bioavailability_score)

            # 수용해도 예측 (ESOL 모델 간소화)
            # LogS = 0.16 - 0.63*cLogP - 0.0062*MW + 0.066*RB - 0.74*AP
            ap = rdMolDescriptors.CalcNumAromaticRings(mol)
            logs = 0.16 - 0.63 * logp - 0.0062 * mw + 0.066 * rotatable - 0.74 * ap

            if logs > -4:
                solubility_class = "Soluble"
                solubility_score = 1.0
            elif logs > -6:
                solubility_class = "Moderately Soluble"
                solubility_score = 0.7
            else:
                solubility_class = "Poorly Soluble"
                solubility_score = 0.4

            # 전체 흡수 점수
            absorption_score = (caco2_score * 0.4 +
                              bioavailability_score * 0.4 +
                              solubility_score * 0.2)

            return {
                'score': round(absorption_score, 2),
                'caco2_permeability': {
                    'class': caco2_class,
                    'score': caco2_score
                },
                'bioavailability': {
                    'score': round(bioavailability_score, 2),
                    'lipinski_pass': (mw <= 500 and logp <= 5 and hbd <= 5 and hba <= 10)
                },
                'solubility': {
                    'class': solubility_class,
                    'logS': round(logs, 2),
                    'score': solubility_score
                },
                'properties': {
                    'tpsa': round(tpsa, 2),
                    'rotatable_bonds': rotatable
                }
            }

        except Exception as e:
            return {'score': 0.0, 'error': str(e)}

    def predict_distribution(self, mol) -> Dict:
        """
        분포 (Distribution) 특성 예측
        - 혈장 단백질 결합
        - 혈액뇌장벽 (BBB) 투과성
        - 조직 분포

        Args:
            mol: RDKit 분자 객체

        Returns:
            분포 예측 결과
        """
        try:
            logp = Crippen.MolLogP(mol)
            mw = Descriptors.MolWt(mol)
            tpsa = rdMolDescriptors.CalcTPSA(mol)

            # 혈장 단백질 결합 예측
            # 높은 LogP와 MW는 높은 결합과 연관
            ppb_percentage = min(99, max(0, 70 + 5 * logp + 0.01 * mw))

            if ppb_percentage < 90:
                ppb_class = "Low"
                ppb_score = 1.0
            elif ppb_percentage < 95:
                ppb_class = "Medium"
                ppb_score = 0.7
            else:
                ppb_class = "High"
                ppb_score = 0.4

            # 혈액뇌장벽 투과성 예측
            # BBB = exp((0.152 * LogP) - (0.0148 * TPSA) + 0.139)
            bbb_score_raw = np.exp((0.152 * logp) - (0.0148 * tpsa) + 0.139)

            if bbb_score_raw > 2.0:
                bbb_class = "High"
                bbb_score = 0.8  # 중추신경계 약물이 아니면 낮은 점수
            elif bbb_score_raw > 0.1:
                bbb_class = "Medium"
                bbb_score = 0.6
            else:
                bbb_class = "Low"
                bbb_score = 1.0  # 말초 약물에는 좋음

            # 분포 부피 예측 (간소화)
            if logp < 1:
                vd_class = "Small"
                vd_score = 0.7
            elif logp < 3:
                vd_class = "Medium"
                vd_score = 1.0
            else:
                vd_class = "Large"
                vd_score = 0.6

            distribution_score = (ppb_score * 0.4 + bbb_score * 0.3 + vd_score * 0.3)

            return {
                'score': round(distribution_score, 2),
                'plasma_protein_binding': {
                    'class': ppb_class,
                    'percentage': round(ppb_percentage, 1),
                    'score': ppb_score
                },
                'bbb_permeability': {
                    'class': bbb_class,
                    'score': bbb_score
                },
                'volume_distribution': {
                    'class': vd_class,
                    'score': vd_score
                }
            }

        except Exception as e:
            return {'score': 0.0, 'error': str(e)}

    def predict_metabolism(self, mol) -> Dict:
        """
        대사 (Metabolism) 특성 예측
        - CYP450 저해/기질
        - 대사 안정성

        Args:
            mol: RDKit 분자 객체

        Returns:
            대사 예측 결과
        """
        try:
            # CYP 저해 가능성 확인
            cyp_inhibition = self._check_cyp_inhibition(mol)

            # 대사 안정성 예측
            # 방향족 고리와 불포화 결합이 많으면 안정
            aromatic_rings = rdMolDescriptors.CalcNumAromaticRings(mol)
            rotatable = Descriptors.NumRotatableBonds(mol)

            if aromatic_rings > 2 or rotatable < 3:
                stability_class = "High"
                stability_score = 1.0
            elif aromatic_rings > 0 or rotatable < 7:
                stability_class = "Medium"
                stability_score = 0.7
            else:
                stability_class = "Low"
                stability_score = 0.4

            # CYP 저해가 없으면 좋음
            cyp_score = 0.3 if cyp_inhibition else 1.0

            metabolism_score = (cyp_score * 0.6 + stability_score * 0.4)

            return {
                'score': round(metabolism_score, 2),
                'cyp_inhibition': {
                    'inhibits': cyp_inhibition,
                    'score': cyp_score
                },
                'metabolic_stability': {
                    'class': stability_class,
                    'score': stability_score
                }
            }

        except Exception as e:
            return {'score': 0.0, 'error': str(e)}

    def predict_excretion(self, mol) -> Dict:
        """
        배설 (Excretion) 특성 예측
        - 신장 제거
        - 반감기

        Args:
            mol: RDKit 분자 객체

        Returns:
            배설 예측 결과
        """
        try:
            mw = Descriptors.MolWt(mol)
            logp = Crippen.MolLogP(mol)

            # 신장 제거 예측
            # 작고 친수성이면 신장 제거 높음
            if mw < 300 and logp < 2:
                renal_class = "High"
                renal_score = 1.0
            elif mw < 500 and logp < 3:
                renal_class = "Medium"
                renal_score = 0.8
            else:
                renal_class = "Low"
                renal_score = 0.6

            # 반감기 예측 (간소화)
            # 큰 분자, 높은 LogP는 긴 반감기
            if mw > 400 and logp > 3:
                halflife_class = "Long"
                halflife_score = 0.7
            elif mw > 250 or logp > 1:
                halflife_class = "Medium"
                halflife_score = 1.0
            else:
                halflife_class = "Short"
                halflife_score = 0.8

            excretion_score = (renal_score * 0.5 + halflife_score * 0.5)

            return {
                'score': round(excretion_score, 2),
                'renal_clearance': {
                    'class': renal_class,
                    'score': renal_score
                },
                'half_life': {
                    'class': halflife_class,
                    'score': halflife_score
                }
            }

        except Exception as e:
            return {'score': 0.0, 'error': str(e)}

    def predict_toxicity(self, mol) -> Dict:
        """
        독성 (Toxicity) 예측
        - PAINS 필터
        - 급성 독성
        - 돌연변이 유발성

        Args:
            mol: RDKit 분자 객체

        Returns:
            독성 예측 결과
        """
        try:
            smiles = Chem.MolToSmiles(mol)

            # PAINS 패턴 확인
            is_pains = self._check_pains(mol)

            # 반응성 관능기 확인
            reactive_groups = self._check_reactive_groups(mol)

            # 독성 구조 경고
            toxicophores = len(reactive_groups) + (1 if is_pains else 0)

            if toxicophores == 0:
                toxicity_class = "Low"
                toxicity_score = 1.0
            elif toxicophores == 1:
                toxicity_class = "Medium"
                toxicity_score = 0.6
            else:
                toxicity_class = "High"
                toxicity_score = 0.2

            # 돌연변이 유발성 (간소화)
            mutagenic = is_pains or len(reactive_groups) > 1
            mutagenic_score = 0.3 if mutagenic else 1.0

            overall_toxicity_score = (toxicity_score * 0.6 + mutagenic_score * 0.4)

            return {
                'score': round(overall_toxicity_score, 2),
                'toxicity_class': toxicity_class,
                'pains': {
                    'is_pains': is_pains,
                    'score': 0.0 if is_pains else 1.0
                },
                'reactive_groups': {
                    'found': reactive_groups,
                    'count': len(reactive_groups)
                },
                'mutagenicity': {
                    'predicted': mutagenic,
                    'score': mutagenic_score
                }
            }

        except Exception as e:
            return {'score': 0.0, 'error': str(e)}

    def predict_druglikeness(self, mol) -> Dict:
        """
        약물 유사성 예측
        - Lipinski's Rule of Five
        - Veber's rules
        - QED (Quantitative Estimate of Druglikeness)

        Args:
            mol: RDKit 분자 객체

        Returns:
            약물 유사성 결과
        """
        try:
            mw = Descriptors.MolWt(mol)
            logp = Crippen.MolLogP(mol)
            hbd = Descriptors.NumHDonors(mol)
            hba = Descriptors.NumHAcceptors(mol)
            rotatable = Descriptors.NumRotatableBonds(mol)
            tpsa = rdMolDescriptors.CalcTPSA(mol)

            # Lipinski's Rule of Five
            lipinski_violations = 0
            if mw > 500:
                lipinski_violations += 1
            if logp > 5:
                lipinski_violations += 1
            if hbd > 5:
                lipinski_violations += 1
            if hba > 10:
                lipinski_violations += 1

            lipinski_pass = lipinski_violations <= 1
            lipinski_score = 1.0 if lipinski_pass else max(0.0, 1.0 - 0.25 * lipinski_violations)

            # Veber's rules
            veber_pass = (rotatable <= 10 and tpsa <= 140)
            veber_score = 1.0 if veber_pass else 0.6

            # 간단한 QED 근사
            qed_score = (lipinski_score * 0.6 + veber_score * 0.4)

            druglikeness_score = qed_score

            return {
                'score': round(druglikeness_score, 2),
                'lipinski': {
                    'pass': lipinski_pass,
                    'violations': lipinski_violations,
                    'score': lipinski_score,
                    'rules': {
                        'mw': mw <= 500,
                        'logp': logp <= 5,
                        'hbd': hbd <= 5,
                        'hba': hba <= 10
                    }
                },
                'veber': {
                    'pass': veber_pass,
                    'score': veber_score,
                    'rules': {
                        'rotatable_bonds': rotatable <= 10,
                        'tpsa': tpsa <= 140
                    }
                },
                'qed': round(qed_score, 2)
            }

        except Exception as e:
            return {'score': 0.0, 'error': str(e)}

    def _check_pains(self, mol) -> bool:
        """PAINS 패턴 확인"""
        smiles = Chem.MolToSmiles(mol)
        for pattern in self.pains_patterns:
            if pattern in smiles:
                return True
        return False

    def _check_cyp_inhibition(self, mol) -> bool:
        """CYP450 저해 가능성 확인"""
        smiles = Chem.MolToSmiles(mol)
        for pattern in self.cyp_inhibitor_patterns:
            if pattern in smiles:
                return True
        return False

    def _check_reactive_groups(self, mol) -> List[str]:
        """반응성 관능기 확인"""
        reactive = []
        smiles = Chem.MolToSmiles(mol)

        reactive_patterns = {
            'aldehyde': 'C=O',
            'epoxide': 'C1OC1',
            'michael_acceptor': 'C=CC=O',
            'nitro': '[N+](=O)[O-]',
            'azide': 'N=[N+]=[N-]'
        }

        for name, pattern in reactive_patterns.items():
            if pattern in smiles:
                reactive.append(name)

        return reactive

    def _get_empty_result(self) -> Dict:
        """빈 결과 반환"""
        return {
            'error': 'Invalid SMILES',
            'overall_score': 0.0
        }


def predict_admet(smiles: str) -> Dict:
    """
    ADMET 예측 편의 함수

    Args:
        smiles: 분자 SMILES

    Returns:
        ADMET 예측 결과
    """
    predictor = ADMETPredictor()
    return predictor.predict_all(smiles)


if __name__ == "__main__":
    # 테스트
    predictor = ADMETPredictor()

    # 아스피린
    test_smiles = "CC(=O)Oc1ccccc1C(=O)O"
    print(f"Testing: {test_smiles}")
    print("=" * 50)

    result = predictor.predict_all(test_smiles)

    print(f"\n전체 점수: {result['overall_score']}")
    print(f"\n흡수: {result['absorption']['score']}")
    print(f"  - Caco-2: {result['absorption']['caco2_permeability']['class']}")
    print(f"  - 생체이용률: {result['absorption']['bioavailability']['score']}")
    print(f"  - 용해도: {result['absorption']['solubility']['class']}")

    print(f"\n분포: {result['distribution']['score']}")
    print(f"\n대사: {result['metabolism']['score']}")
    print(f"\n배설: {result['excretion']['score']}")

    print(f"\n독성: {result['toxicity']['score']}")
    print(f"  - 독성 등급: {result['toxicity']['toxicity_class']}")
    print(f"  - PAINS: {result['toxicity']['pains']['is_pains']}")

    print(f"\n약물 유사성: {result['druglikeness']['score']}")
    print(f"  - Lipinski 통과: {result['druglikeness']['lipinski']['pass']}")
    print(f"  - Veber 통과: {result['druglikeness']['veber']['pass']}")
