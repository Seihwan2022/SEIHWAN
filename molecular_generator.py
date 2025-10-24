"""
Molecular Generator Module
특허 회피를 위한 분자 생성 모듈

이 모듈은 다양한 전략을 사용하여 새로운 분자 구조를 생성합니다:
1. Fragment-based generation (단편 기반 생성)
2. Scaffold hopping (골격 변경)
3. Bioisostere replacement (생물학적 동등체 치환)
4. Structure modification (구조 변형)
"""

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, Lipinski
from rdkit.Chem import BRICS
from rdkit.Chem.Scaffolds import MurckoScaffold
import random
from typing import List, Tuple, Optional


class MolecularGenerator:
    """분자 생성 클래스"""

    def __init__(self, seed: Optional[int] = None):
        """
        Args:
            seed: 난수 생성 시드 (재현성을 위해)
        """
        if seed is not None:
            random.seed(seed)
            np.random.seed(seed)

        # 일반적인 생물학적 동등체 (bioisostere) 매핑
        self.bioisosteres = {
            'c1ccccc1': ['c1ccncc1', 'c1cnccc1', 'c1ccsc1', 'c1ccoc1'],  # 벤젠 -> 피리딘, 티오펜, 푸란
            'C(=O)O': ['C(=O)N', 'S(=O)(=O)N', 'P(=O)(O)O'],  # 카복실산 -> 아마이드, 설폰아마이드, 인산
            'C(=O)N': ['C(=O)O', 'S(=O)(=O)N', 'C(=S)N'],  # 아마이드 변형
            'CC': ['COC', 'CSC', 'CNC'],  # 탄소 사슬 -> 에테르, 티오에테르, 아민
            'O': ['S', 'NH'],  # 산소 -> 황, NH
            'c1ccc2ccccc2c1': ['c1ccc2ncccc2c1', 'c1ccc2scccc2c1'],  # 나프탈렌 변형
        }

        # 약물 유사 단편 라이브러리
        self.drug_like_fragments = [
            'c1ccccc1',  # 벤젠
            'c1ccncc1',  # 피리딘
            'c1ccc(O)cc1',  # 페놀
            'c1ccc(N)cc1',  # 아닐린
            'C1CCCCC1',  # 시클로헥산
            'c1ccc2ccccc2c1',  # 나프탈렌
            'c1cnc2ccccc2c1',  # 퀴놀린
            'C1CCNCC1',  # 피페리딘
            'C1COCCN1',  # 모르폴린
            'c1ccsc1',  # 티오펜
        ]

        # 링커 그룹
        self.linkers = [
            'C',  # 메틸렌
            'CC',  # 에틸렌
            'C(=O)',  # 카보닐
            'C(=O)N',  # 아마이드
            'NC(=O)',  # 역 아마이드
            'O',  # 에테르
            'S',  # 티오에테르
            'N',  # 아민
            'C=C',  # 이중결합
        ]

    def generate_from_fragments(self, num_molecules: int = 10,
                                num_fragments: int = 3) -> List[str]:
        """
        단편 조합을 통한 분자 생성

        Args:
            num_molecules: 생성할 분자 수
            num_fragments: 분자당 사용할 단편 수

        Returns:
            생성된 분자의 SMILES 리스트
        """
        generated_smiles = []

        for _ in range(num_molecules):
            try:
                # 무작위로 단편 선택
                fragments = random.choices(self.drug_like_fragments, k=num_fragments)
                linkers = random.choices(self.linkers, k=num_fragments - 1)

                # 단편과 링커를 조합하여 SMILES 생성
                smiles_parts = []
                for i, frag in enumerate(fragments):
                    smiles_parts.append(frag)
                    if i < len(linkers):
                        smiles_parts.append(linkers[i])

                combined_smiles = ''.join(smiles_parts)

                # 분자 검증
                mol = Chem.MolFromSmiles(combined_smiles)
                if mol is not None and self._is_drug_like(mol):
                    canonical_smiles = Chem.MolToSmiles(mol)
                    if canonical_smiles not in generated_smiles:
                        generated_smiles.append(canonical_smiles)
            except:
                continue

        return generated_smiles

    def scaffold_hop(self, smiles: str, num_variants: int = 5) -> List[str]:
        """
        스캐폴드 호핑을 통한 유사 분자 생성

        Args:
            smiles: 원본 분자 SMILES
            num_variants: 생성할 변이체 수

        Returns:
            생성된 분자의 SMILES 리스트
        """
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return []

        variants = []

        try:
            # Murcko 스캐폴드 추출
            scaffold = MurckoScaffold.GetScaffoldForMol(mol)
            scaffold_smiles = Chem.MolToSmiles(scaffold)

            # 스캐폴드를 다른 스캐폴드로 교체
            for _ in range(num_variants):
                new_scaffold_smiles = random.choice(self.drug_like_fragments)

                # 측쇄 추출 및 새 스캐폴드에 부착
                side_chains = self._extract_side_chains(mol, scaffold)

                if side_chains:
                    new_mol = self._attach_side_chains(new_scaffold_smiles, side_chains)
                    if new_mol and self._is_drug_like(new_mol):
                        new_smiles = Chem.MolToSmiles(new_mol)
                        if new_smiles not in variants:
                            variants.append(new_smiles)
        except:
            pass

        return variants

    def bioisosteric_replacement(self, smiles: str, num_variants: int = 10) -> List[str]:
        """
        생물학적 동등체 치환을 통한 분자 변형

        Args:
            smiles: 원본 분자 SMILES
            num_variants: 생성할 변이체 수

        Returns:
            생성된 분자의 SMILES 리스트
        """
        variants = []

        for pattern, replacements in self.bioisosteres.items():
            for replacement in replacements:
                try:
                    # SMILES에서 패턴 치환
                    new_smiles = smiles.replace(pattern, replacement)

                    mol = Chem.MolFromSmiles(new_smiles)
                    if mol is not None and self._is_drug_like(mol):
                        canonical_smiles = Chem.MolToSmiles(mol)
                        if canonical_smiles not in variants and canonical_smiles != smiles:
                            variants.append(canonical_smiles)

                            if len(variants) >= num_variants:
                                return variants
                except:
                    continue

        return variants

    def modify_structure(self, smiles: str, num_variants: int = 10) -> List[str]:
        """
        구조 변형을 통한 새로운 분자 생성
        - 원자 추가/제거
        - 결합 변경
        - 치환기 추가

        Args:
            smiles: 원본 분자 SMILES
            num_variants: 생성할 변이체 수

        Returns:
            생성된 분자의 SMILES 리스트
        """
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return []

        variants = []

        # 치환기 라이브러리
        substituents = ['F', 'Cl', 'Br', 'C', 'CC', 'O', 'N', 'C(F)(F)F', 'OC', 'C#N']

        for _ in range(num_variants * 3):  # 더 많이 시도
            try:
                new_mol = Chem.RWMol(mol)

                # 무작위 변형 선택
                modification = random.choice(['add_substituent', 'remove_atom', 'change_bond'])

                if modification == 'add_substituent':
                    # 무작위 원자에 치환기 추가
                    atom_idx = random.randint(0, new_mol.GetNumAtoms() - 1)
                    substituent = random.choice(substituents)
                    sub_mol = Chem.MolFromSmiles(substituent)

                    if sub_mol:
                        new_mol = Chem.RWMol(Chem.CombineMols(new_mol, sub_mol))
                        new_mol.AddBond(atom_idx, mol.GetNumAtoms(), Chem.BondType.SINGLE)

                elif modification == 'remove_atom' and new_mol.GetNumAtoms() > 5:
                    # 무작위 원자 제거 (최소 5개 원자 유지)
                    atom_idx = random.randint(0, new_mol.GetNumAtoms() - 1)
                    new_mol.RemoveAtom(atom_idx)

                elif modification == 'change_bond':
                    # 무작위 결합 타입 변경
                    if new_mol.GetNumBonds() > 0:
                        bond_idx = random.randint(0, new_mol.GetNumBonds() - 1)
                        bond = new_mol.GetBondWithIdx(bond_idx)
                        new_type = random.choice([Chem.BondType.SINGLE,
                                                 Chem.BondType.DOUBLE])
                        bond.SetBondType(new_type)

                # 분자 정리 및 검증
                new_mol = new_mol.GetMol()
                Chem.SanitizeMol(new_mol)

                if self._is_drug_like(new_mol):
                    new_smiles = Chem.MolToSmiles(new_mol)
                    if new_smiles not in variants and new_smiles != smiles:
                        variants.append(new_smiles)

                        if len(variants) >= num_variants:
                            break
            except:
                continue

        return variants

    def generate_diverse_library(self, template_smiles: Optional[str] = None,
                                 library_size: int = 100) -> List[str]:
        """
        다양한 전략을 조합하여 분자 라이브러리 생성

        Args:
            template_smiles: 템플릿 분자 SMILES (선택적)
            library_size: 생성할 분자 수

        Returns:
            생성된 분자의 SMILES 리스트
        """
        library = set()

        # 1. Fragment-based generation
        fragment_mols = self.generate_from_fragments(num_molecules=library_size // 4)
        library.update(fragment_mols)

        # 2. Template 기반 생성 (템플릿이 제공된 경우)
        if template_smiles:
            mol = Chem.MolFromSmiles(template_smiles)
            if mol:
                # Scaffold hopping
                scaffold_variants = self.scaffold_hop(template_smiles, num_variants=library_size // 4)
                library.update(scaffold_variants)

                # Bioisosteric replacement
                bio_variants = self.bioisosteric_replacement(template_smiles, num_variants=library_size // 4)
                library.update(bio_variants)

                # Structure modification
                struct_variants = self.modify_structure(template_smiles, num_variants=library_size // 4)
                library.update(struct_variants)

        return list(library)

    def _is_drug_like(self, mol) -> bool:
        """
        Lipinski의 Rule of Five를 사용한 약물 유사성 검사

        Args:
            mol: RDKit 분자 객체

        Returns:
            약물 유사성 여부
        """
        try:
            mw = Descriptors.MolWt(mol)
            logp = Descriptors.MolLogP(mol)
            hbd = Descriptors.NumHDonors(mol)
            hba = Descriptors.NumHAcceptors(mol)

            # Lipinski's Rule of Five
            if mw > 500:
                return False
            if logp > 5:
                return False
            if hbd > 5:
                return False
            if hba > 10:
                return False

            # 추가 필터
            num_atoms = mol.GetNumAtoms()
            if num_atoms < 3 or num_atoms > 50:
                return False

            return True
        except:
            return False

    def _extract_side_chains(self, mol, scaffold):
        """스캐폴드에서 측쇄 추출"""
        # 간단한 구현: 전체 분자에서 스캐폴드를 제외한 부분
        # 실제로는 더 복잡한 로직 필요
        return []

    def _attach_side_chains(self, scaffold_smiles: str, side_chains: List):
        """측쇄를 스캐폴드에 부착"""
        try:
            return Chem.MolFromSmiles(scaffold_smiles)
        except:
            return None


def generate_molecules(template_smiles: Optional[str] = None,
                       num_molecules: int = 100,
                       seed: Optional[int] = None) -> List[str]:
    """
    분자 생성 편의 함수

    Args:
        template_smiles: 템플릿 분자 SMILES
        num_molecules: 생성할 분자 수
        seed: 난수 시드

    Returns:
        생성된 분자의 SMILES 리스트
    """
    generator = MolecularGenerator(seed=seed)
    return generator.generate_diverse_library(template_smiles, num_molecules)


if __name__ == "__main__":
    # 테스트
    generator = MolecularGenerator(seed=42)

    # Fragment-based generation
    print("=== Fragment-based Generation ===")
    mols = generator.generate_from_fragments(num_molecules=5)
    for i, smiles in enumerate(mols, 1):
        print(f"{i}. {smiles}")

    # Template-based generation
    template = "c1ccc(CC(=O)O)cc1"  # 페닐아세트산
    print(f"\n=== Template: {template} ===")

    print("\n--- Bioisosteric Replacement ---")
    variants = generator.bioisosteric_replacement(template, num_variants=5)
    for i, smiles in enumerate(variants, 1):
        print(f"{i}. {smiles}")

    print("\n--- Structure Modification ---")
    variants = generator.modify_structure(template, num_variants=5)
    for i, smiles in enumerate(variants, 1):
        print(f"{i}. {smiles}")
