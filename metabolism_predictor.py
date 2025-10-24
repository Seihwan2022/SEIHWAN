"""
약물 대사 경로 및 대사체 예측 모듈
사이토크롬 P450 효소 매개 대사를 예측하고 주요 대사체 구조를 생성
"""

from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, Draw
from rdkit.Chem import rdMolDescriptors
import numpy as np
from typing import List, Dict, Tuple
import base64
from io import BytesIO


class MetabolismPredictor:
    """약물 대사 예측 클래스"""

    def __init__(self):
        """대사 반응 규칙 초기화"""
        self.cyp450_reactions = self._initialize_cyp450_reactions()
        self.phase_ii_reactions = self._initialize_phase_ii_reactions()

    def _initialize_cyp450_reactions(self) -> Dict:
        """
        CYP450 효소 매개 Phase I 대사 반응 규칙 정의 (SMARTS 패턴)
        """
        return {
            'aromatic_hydroxylation': {
                'name': '방향족 수산화',
                'enzyme': 'CYP1A2, CYP2D6, CYP3A4',
                'smarts': '[c:1][H:2]',  # 방향족 C-H
                'product': '[c:1][OH]',
                'description': '방향족 고리에 히드록실기 추가'
            },
            'aliphatic_hydroxylation': {
                'name': '지방족 수산화',
                'enzyme': 'CYP2C9, CYP3A4',
                'smarts': '[CH2:1]',  # 지방족 CH2
                'product': '[CH:1][OH]',
                'description': '지방족 탄소에 히드록실기 추가'
            },
            'n_dealkylation': {
                'name': 'N-탈알킬화',
                'enzyme': 'CYP2D6, CYP3A4',
                'smarts': '[N:1][CH2:2][C:3]',
                'product': '[N:1][H].[CH1:2]=[O].[C:3]',
                'description': '질소에서 알킬기 제거'
            },
            'o_dealkylation': {
                'name': 'O-탈알킬화',
                'enzyme': 'CYP2D6, CYP3A4',
                'smarts': '[O:1][CH2:2][C:3]',
                'product': '[O:1][H].[CH1:2]=[O].[C:3]',
                'description': '산소에서 알킬기 제거'
            },
            'n_oxidation': {
                'name': 'N-산화',
                'enzyme': 'CYP3A4',
                'smarts': '[N:1]([C:2])[C:3]',
                'product': '[N+:1]([C:2])([C:3])[O-]',
                'description': '삼차 아민의 N-산화물 생성'
            },
            's_oxidation': {
                'name': 'S-산화',
                'enzyme': 'CYP3A4',
                'smarts': '[S:1]([C:2])[C:3]',
                'product': '[S:1](=[O])([C:2])[C:3]',
                'description': '황 원자 산화 (술폭사이드 생성)'
            },
            'epoxidation': {
                'name': '에폭시화',
                'enzyme': 'CYP1A2, CYP3A4',
                'smarts': '[C:1]=[C:2]',
                'product': '[C:1]1[O][C:2]1',
                'description': '이중결합을 에폭사이드로 전환'
            },
            'benzylic_hydroxylation': {
                'name': '벤질 수산화',
                'enzyme': 'CYP2C9, CYP3A4',
                'smarts': '[c:1][CH2:2]',
                'product': '[c:1][CH:2][OH]',
                'description': '방향족 고리 옆 메틸렌기 수산화'
            },
            'dehydrogenation': {
                'name': '탈수소화',
                'enzyme': 'CYP2E1',
                'smarts': '[CH2:1][CH2:2]',
                'product': '[CH:1]=[CH:2]',
                'description': '인접한 탄소에서 수소 제거'
            }
        }

    def _initialize_phase_ii_reactions(self) -> Dict:
        """
        Phase II 대사 반응 규칙 (접합 반응)
        """
        return {
            'glucuronidation': {
                'name': '글루쿠론산 포합',
                'enzyme': 'UGT',
                'smarts': '[OH:1]',
                'product': '[O:1]C1OC(C(O)C(O)C1O)C(=O)O',
                'description': '히드록실기에 글루쿠론산 접합'
            },
            'sulfation': {
                'name': '황산화',
                'enzyme': 'SULT',
                'smarts': '[OH:1]',
                'product': '[O:1]S(=O)(=O)O',
                'description': '히드록실기에 황산기 접합'
            },
            'acetylation': {
                'name': '아세틸화',
                'enzyme': 'NAT',
                'smarts': '[NH2:1]',
                'product': '[NH:1]C(=O)C',
                'description': '아민기에 아세틸기 접합'
            },
            'methylation': {
                'name': '메틸화',
                'enzyme': 'COMT',
                'smarts': '[OH:1]',
                'product': '[O:1]C',
                'description': '히드록실기 메틸화'
            }
        }

    def predict_metabolism(self, smiles: str, include_phase_ii: bool = False) -> Dict:
        """
        약물의 대사 경로 예측

        Args:
            smiles: 약물의 SMILES 문자열
            include_phase_ii: Phase II 대사 반응 포함 여부

        Returns:
            대사 예측 결과 딕셔너리
        """
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return {'error': 'Invalid SMILES string'}

        # 분자 특성 계산
        properties = self._calculate_molecular_properties(mol)

        # Phase I 대사 예측
        phase_i_metabolites = self._predict_phase_i_metabolism(mol)

        # Phase II 대사 예측 (옵션)
        phase_ii_metabolites = []
        if include_phase_ii:
            phase_ii_metabolites = self._predict_phase_ii_metabolism(mol)
            # Phase I 대사체에 대한 Phase II 대사도 예측
            for metabolite in phase_i_metabolites:
                if 'mol' in metabolite:
                    phase_ii_from_phase_i = self._predict_phase_ii_metabolism(metabolite['mol'])
                    phase_ii_metabolites.extend(phase_ii_from_phase_i)

        # CYP450 기질 예측
        cyp450_substrate = self._predict_cyp450_substrate(mol)

        # 대사 안정성 예측
        stability = self._predict_metabolic_stability(mol, len(phase_i_metabolites))

        return {
            'parent_smiles': smiles,
            'parent_image': self._mol_to_image(mol),
            'molecular_properties': properties,
            'cyp450_substrate': cyp450_substrate,
            'metabolic_stability': stability,
            'phase_i_metabolites': phase_i_metabolites,
            'phase_ii_metabolites': phase_ii_metabolites if include_phase_ii else [],
            'total_metabolites': len(phase_i_metabolites) + len(phase_ii_metabolites)
        }

    def _predict_phase_i_metabolism(self, mol: Chem.Mol) -> List[Dict]:
        """Phase I 대사 반응 예측"""
        metabolites = []

        for reaction_id, reaction in self.cyp450_reactions.items():
            smarts_pattern = Chem.MolFromSmarts(reaction['smarts'])
            if smarts_pattern is None:
                continue

            matches = mol.GetSubstructMatches(smarts_pattern)

            if matches:
                # 각 매칭 사이트에 대해 대사체 생성 시도
                for match_idx, match in enumerate(matches[:3]):  # 최대 3개까지만
                    metabolite_mol = self._apply_reaction(mol, reaction, match)

                    if metabolite_mol:
                        metabolite_smiles = Chem.MolToSmiles(metabolite_mol)

                        # 중복 제거
                        if not any(m['smiles'] == metabolite_smiles for m in metabolites):
                            metabolites.append({
                                'reaction_type': reaction_id,
                                'reaction_name': reaction['name'],
                                'enzyme': reaction['enzyme'],
                                'description': reaction['description'],
                                'smiles': metabolite_smiles,
                                'image': self._mol_to_image(metabolite_mol),
                                'mol': metabolite_mol,
                                'site_of_metabolism': list(match),
                                'phase': 'Phase I'
                            })

        return metabolites

    def _predict_phase_ii_metabolism(self, mol: Chem.Mol) -> List[Dict]:
        """Phase II 대사 반응 예측 (접합 반응)"""
        metabolites = []

        for reaction_id, reaction in self.phase_ii_reactions.items():
            smarts_pattern = Chem.MolFromSmarts(reaction['smarts'])
            if smarts_pattern is None:
                continue

            matches = mol.GetSubstructMatches(smarts_pattern)

            if matches:
                for match_idx, match in enumerate(matches[:2]):  # 최대 2개까지만
                    metabolite_mol = self._apply_phase_ii_reaction(mol, reaction, match)

                    if metabolite_mol:
                        metabolite_smiles = Chem.MolToSmiles(metabolite_mol)

                        if not any(m['smiles'] == metabolite_smiles for m in metabolites):
                            metabolites.append({
                                'reaction_type': reaction_id,
                                'reaction_name': reaction['name'],
                                'enzyme': reaction['enzyme'],
                                'description': reaction['description'],
                                'smiles': metabolite_smiles,
                                'image': self._mol_to_image(metabolite_mol),
                                'mol': metabolite_mol,
                                'site_of_metabolism': list(match),
                                'phase': 'Phase II'
                            })

        return metabolites

    def _apply_reaction(self, mol: Chem.Mol, reaction: Dict, match: Tuple) -> Chem.Mol:
        """대사 반응을 분자에 적용"""
        try:
            # RDKit의 ReactionFromSmarts를 사용한 반응 적용
            rxn_smarts = f"{reaction['smarts']}>>{reaction['product']}"
            rxn = AllChem.ReactionFromSmarts(rxn_smarts)

            if rxn:
                products = rxn.RunReactants((mol,))
                if products:
                    product_mol = products[0][0]
                    Chem.SanitizeMol(product_mol)
                    return product_mol

            # 반응 적용 실패 시 수동 변환 시도
            return self._manual_transformation(mol, reaction, match)

        except Exception as e:
            return None

    def _apply_phase_ii_reaction(self, mol: Chem.Mol, reaction: Dict, match: Tuple) -> Chem.Mol:
        """Phase II 접합 반응 적용"""
        try:
            rxn_smarts = f"{reaction['smarts']}>>{reaction['product']}"
            rxn = AllChem.ReactionFromSmarts(rxn_smarts)

            if rxn:
                products = rxn.RunReactants((mol,))
                if products:
                    product_mol = products[0][0]
                    Chem.SanitizeMol(product_mol)
                    return product_mol
        except:
            pass

        return None

    def _manual_transformation(self, mol: Chem.Mol, reaction: Dict, match: Tuple) -> Chem.Mol:
        """수동 분자 변환 (반응 실패 시 대체)"""
        try:
            # 분자 복사
            new_mol = Chem.RWMol(mol)

            # 방향족 수산화 예제
            if reaction['name'] == '방향족 수산화':
                # OH 그룹 추가 시뮬레이션
                # 실제로는 더 복잡한 로직 필요
                pass

            return new_mol.GetMol()
        except:
            return None

    def _calculate_molecular_properties(self, mol: Chem.Mol) -> Dict:
        """분자의 물리화학적 특성 계산"""
        return {
            'molecular_weight': round(Descriptors.MolWt(mol), 2),
            'logp': round(Descriptors.MolLogP(mol), 2),
            'h_bond_donors': Descriptors.NumHDonors(mol),
            'h_bond_acceptors': Descriptors.NumHAcceptors(mol),
            'rotatable_bonds': Descriptors.NumRotatableBonds(mol),
            'aromatic_rings': Descriptors.NumAromaticRings(mol),
            'tpsa': round(Descriptors.TPSA(mol), 2),
            'fraction_csp3': round(Descriptors.FractionCSP3(mol), 2)
        }

    def _predict_cyp450_substrate(self, mol: Chem.Mol) -> Dict:
        """CYP450 효소별 기질 가능성 예측"""
        # 간단한 규칙 기반 예측 (실제로는 머신러닝 모델 사용)
        properties = self._calculate_molecular_properties(mol)

        # 구조적 특징 분석
        has_aromatic = properties['aromatic_rings'] > 0
        has_nitrogen = 'N' in Chem.MolToSmiles(mol)
        has_sulfur = 'S' in Chem.MolToSmiles(mol)
        lipophilic = properties['logp'] > 2

        substrates = {}

        # CYP1A2: 방향족, 평면 구조
        substrates['CYP1A2'] = {
            'probability': 0.7 if has_aromatic and lipophilic else 0.3,
            'preference': 'high' if has_aromatic and lipophilic else 'low'
        }

        # CYP2C9: 산성 약물
        substrates['CYP2C9'] = {
            'probability': 0.6 if lipophilic else 0.4,
            'preference': 'medium'
        }

        # CYP2C19: 염기성 약물
        substrates['CYP2C19'] = {
            'probability': 0.6 if has_nitrogen else 0.3,
            'preference': 'medium' if has_nitrogen else 'low'
        }

        # CYP2D6: 염기성 질소 함유
        substrates['CYP2D6'] = {
            'probability': 0.8 if has_nitrogen and lipophilic else 0.4,
            'preference': 'high' if has_nitrogen and lipophilic else 'low'
        }

        # CYP3A4: 가장 광범위한 기질 특이성
        substrates['CYP3A4'] = {
            'probability': 0.8 if lipophilic else 0.6,
            'preference': 'high' if lipophilic else 'medium'
        }

        return substrates

    def _predict_metabolic_stability(self, mol: Chem.Mol, num_metabolites: int) -> Dict:
        """대사 안정성 예측"""
        properties = self._calculate_molecular_properties(mol)

        # 간단한 규칙 기반 안정성 예측
        stability_score = 100

        # 대사 사이트가 많을수록 불안정
        stability_score -= num_metabolites * 10

        # 지질 친화성이 높으면 대사가 빠름
        if properties['logp'] > 5:
            stability_score -= 20
        elif properties['logp'] < 0:
            stability_score += 10

        # 방향족 고리가 많으면 안정
        stability_score += properties['aromatic_rings'] * 5

        # 회전 가능한 결합이 많으면 불안정
        stability_score -= properties['rotatable_bonds'] * 2

        stability_score = max(0, min(100, stability_score))

        if stability_score >= 70:
            category = 'high'
            description = '대사 안정성이 높음 (느린 대사)'
        elif stability_score >= 40:
            category = 'medium'
            description = '중간 정도의 대사 안정성'
        else:
            category = 'low'
            description = '대사 안정성이 낮음 (빠른 대사)'

        return {
            'score': round(stability_score, 1),
            'category': category,
            'description': description,
            'predicted_half_life': self._estimate_half_life(stability_score)
        }

    def _estimate_half_life(self, stability_score: float) -> str:
        """반감기 추정"""
        if stability_score >= 70:
            return '> 6 hours'
        elif stability_score >= 40:
            return '2-6 hours'
        else:
            return '< 2 hours'

    def _mol_to_image(self, mol: Chem.Mol, size=(300, 300)) -> str:
        """분자를 Base64 인코딩된 PNG 이미지로 변환"""
        try:
            # 2D 좌표 생성
            AllChem.Compute2DCoords(mol)

            # 이미지 생성
            img = Draw.MolToImage(mol, size=size)

            # Base64 인코딩
            buffered = BytesIO()
            img.save(buffered, format="PNG")
            img_str = base64.b64encode(buffered.getvalue()).decode()

            return f"data:image/png;base64,{img_str}"
        except Exception as e:
            return ""

    def predict_som(self, smiles: str) -> Dict:
        """
        Sites of Metabolism (SOM) 예측
        대사가 일어날 가능성이 높은 원자 위치를 예측
        """
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return {'error': 'Invalid SMILES string'}

        som_sites = []

        # 각 대사 반응 패턴에 대해 매칭 사이트 찾기
        for reaction_id, reaction in self.cyp450_reactions.items():
            smarts_pattern = Chem.MolFromSmarts(reaction['smarts'])
            if smarts_pattern is None:
                continue

            matches = mol.GetSubstructMatches(smarts_pattern)

            for match in matches:
                # 접근성 및 전자적 특성 기반 스코어 계산
                score = self._calculate_som_score(mol, match, reaction_id)

                som_sites.append({
                    'atom_indices': list(match),
                    'reaction_type': reaction['name'],
                    'enzyme': reaction['enzyme'],
                    'score': score,
                    'description': reaction['description']
                })

        # 스코어로 정렬
        som_sites.sort(key=lambda x: x['score'], reverse=True)

        # 하이라이트된 이미지 생성
        highlighted_image = self._create_highlighted_image(mol, som_sites[:5])

        return {
            'smiles': smiles,
            'som_sites': som_sites,
            'highlighted_image': highlighted_image,
            'total_sites': len(som_sites)
        }

    def _calculate_som_score(self, mol: Chem.Mol, match: Tuple, reaction_type: str) -> float:
        """대사 사이트 스코어 계산"""
        score = 50.0

        # 원자 접근성 (분자 표면 근처)
        # 간단한 계산: 연결된 원자 수가 적을수록 접근 용이
        for atom_idx in match:
            atom = mol.GetAtomWithIdx(atom_idx)
            degree = atom.GetDegree()
            score += (4 - degree) * 5

        # 반응 유형별 가중치
        reaction_weights = {
            'aromatic_hydroxylation': 1.2,
            'aliphatic_hydroxylation': 1.0,
            'n_dealkylation': 1.1,
            'o_dealkylation': 1.1,
            'benzylic_hydroxylation': 1.3
        }

        score *= reaction_weights.get(reaction_type, 1.0)

        return round(min(100, max(0, score)), 2)

    def _create_highlighted_image(self, mol: Chem.Mol, som_sites: List[Dict], size=(400, 400)) -> str:
        """대사 사이트가 하이라이트된 분자 이미지 생성"""
        try:
            AllChem.Compute2DCoords(mol)

            # 상위 사이트의 원자 인덱스 수집
            highlight_atoms = []
            for site in som_sites[:5]:  # 상위 5개
                highlight_atoms.extend(site['atom_indices'])

            # 중복 제거
            highlight_atoms = list(set(highlight_atoms))

            # 하이라이트 색상 지정
            atom_colors = {atom_idx: (1, 0.5, 0) for atom_idx in highlight_atoms}  # 주황색

            img = Draw.MolToImage(mol, size=size, highlightAtoms=highlight_atoms)

            # Base64 인코딩
            buffered = BytesIO()
            img.save(buffered, format="PNG")
            img_str = base64.b64encode(buffered.getvalue()).decode()

            return f"data:image/png;base64,{img_str}"
        except:
            return self._mol_to_image(mol, size)


# 전역 인스턴스
predictor = MetabolismPredictor()


def predict_drug_metabolism(smiles: str, include_phase_ii: bool = False) -> Dict:
    """
    약물 대사 예측 메인 함수

    Args:
        smiles: 약물의 SMILES 문자열
        include_phase_ii: Phase II 대사 포함 여부

    Returns:
        대사 예측 결과
    """
    return predictor.predict_metabolism(smiles, include_phase_ii)


def predict_metabolism_sites(smiles: str) -> Dict:
    """
    대사 사이트 예측 메인 함수

    Args:
        smiles: 약물의 SMILES 문자열

    Returns:
        대사 사이트 예측 결과
    """
    return predictor.predict_som(smiles)
