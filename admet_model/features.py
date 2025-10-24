"""
Molecular Feature Extraction Module
분자 특징 추출 모듈

SMILES 문자열로부터 다양한 분자 특징을 추출합니다.
- Morgan Fingerprints (ECFP)
- Molecular Descriptors (물리화학적 특성)
- MACCS Keys
"""

import numpy as np
from typing import List, Dict, Optional, Union
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors
from rdkit.Chem import MACCSkeys


class MolecularFeatureExtractor:
    """분자 특징 추출기"""

    def __init__(
        self,
        use_morgan: bool = True,
        use_descriptors: bool = True,
        use_maccs: bool = False,
        morgan_radius: int = 2,
        morgan_bits: int = 2048
    ):
        """
        Args:
            use_morgan: Morgan fingerprint 사용 여부
            use_descriptors: 분자 descriptor 사용 여부
            use_maccs: MACCS keys 사용 여부
            morgan_radius: Morgan fingerprint 반경
            morgan_bits: Morgan fingerprint 비트 수
        """
        self.use_morgan = use_morgan
        self.use_descriptors = use_descriptors
        self.use_maccs = use_maccs
        self.morgan_radius = morgan_radius
        self.morgan_bits = morgan_bits

        # 계산할 descriptor 목록
        self.descriptor_names = [
            'MolWt', 'LogP', 'NumHDonors', 'NumHAcceptors',
            'TPSA', 'NumRotatableBonds', 'NumAromaticRings',
            'NumAliphaticRings', 'NumSaturatedRings',
            'FractionCSP3', 'MolMR', 'BalabanJ'
        ]

    def get_feature_dim(self) -> int:
        """전체 특징 벡터의 차원 반환"""
        dim = 0
        if self.use_morgan:
            dim += self.morgan_bits
        if self.use_descriptors:
            dim += len(self.descriptor_names)
        if self.use_maccs:
            dim += 167  # MACCS keys는 167비트
        return dim

    def smiles_to_mol(self, smiles: str) -> Optional[Chem.Mol]:
        """SMILES 문자열을 RDKit 분자 객체로 변환"""
        try:
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                return None
            return mol
        except Exception as e:
            print(f"SMILES 변환 실패: {smiles}, 오류: {e}")
            return None

    def compute_morgan_fingerprint(self, mol: Chem.Mol) -> np.ndarray:
        """Morgan fingerprint (ECFP) 계산"""
        fp = AllChem.GetMorganFingerprintAsBitVect(
            mol,
            self.morgan_radius,
            nBits=self.morgan_bits
        )
        return np.array(fp)

    def compute_descriptors(self, mol: Chem.Mol) -> np.ndarray:
        """분자 물리화학적 descriptor 계산"""
        descriptors = []

        # 각 descriptor 계산
        desc_values = {
            'MolWt': Descriptors.MolWt(mol),
            'LogP': Descriptors.MolLogP(mol),
            'NumHDonors': Descriptors.NumHDonors(mol),
            'NumHAcceptors': Descriptors.NumHAcceptors(mol),
            'TPSA': Descriptors.TPSA(mol),
            'NumRotatableBonds': Descriptors.NumRotatableBonds(mol),
            'NumAromaticRings': Descriptors.NumAromaticRings(mol),
            'NumAliphaticRings': Descriptors.NumAliphaticRings(mol),
            'NumSaturatedRings': Descriptors.NumSaturatedRings(mol),
            'FractionCSP3': Descriptors.FractionCSP3(mol),
            'MolMR': Descriptors.MolMR(mol),
            'BalabanJ': Descriptors.BalabanJ(mol)
        }

        for name in self.descriptor_names:
            value = desc_values.get(name, 0.0)
            # NaN이나 Inf 처리
            if np.isnan(value) or np.isinf(value):
                value = 0.0
            descriptors.append(value)

        return np.array(descriptors, dtype=np.float32)

    def compute_maccs_keys(self, mol: Chem.Mol) -> np.ndarray:
        """MACCS keys 계산"""
        fp = MACCSkeys.GenMACCSKeys(mol)
        return np.array(fp)

    def extract_features(self, smiles: str) -> Optional[np.ndarray]:
        """
        SMILES로부터 전체 특징 벡터 추출

        Args:
            smiles: SMILES 문자열

        Returns:
            특징 벡터 (numpy array) 또는 None (변환 실패 시)
        """
        mol = self.smiles_to_mol(smiles)
        if mol is None:
            return None

        features = []

        # Morgan fingerprint
        if self.use_morgan:
            morgan_fp = self.compute_morgan_fingerprint(mol)
            features.append(morgan_fp)

        # Molecular descriptors
        if self.use_descriptors:
            descriptors = self.compute_descriptors(mol)
            features.append(descriptors)

        # MACCS keys
        if self.use_maccs:
            maccs = self.compute_maccs_keys(mol)
            features.append(maccs)

        # 모든 특징 연결
        if features:
            return np.concatenate(features).astype(np.float32)
        else:
            return None

    def extract_batch_features(
        self,
        smiles_list: List[str]
    ) -> tuple[np.ndarray, List[int]]:
        """
        배치 SMILES로부터 특징 추출

        Args:
            smiles_list: SMILES 문자열 리스트

        Returns:
            (특징 행렬, 유효한 인덱스 리스트)
        """
        features_list = []
        valid_indices = []

        for idx, smiles in enumerate(smiles_list):
            features = self.extract_features(smiles)
            if features is not None:
                features_list.append(features)
                valid_indices.append(idx)

        if features_list:
            features_matrix = np.vstack(features_list)
            return features_matrix, valid_indices
        else:
            return np.array([]), []

    def get_lipinski_rule_of_five(self, smiles: str) -> Dict[str, bool]:
        """
        Lipinski's Rule of Five 평가
        약물 유사성(drug-likeness) 기준

        Returns:
            각 규칙 통과 여부와 전체 통과 여부
        """
        mol = self.smiles_to_mol(smiles)
        if mol is None:
            return {"valid": False}

        mw = Descriptors.MolWt(mol)
        logp = Descriptors.MolLogP(mol)
        hbd = Descriptors.NumHDonors(mol)
        hba = Descriptors.NumHAcceptors(mol)

        rules = {
            "molecular_weight": mw <= 500,
            "logP": logp <= 5,
            "h_bond_donors": hbd <= 5,
            "h_bond_acceptors": hba <= 10,
            "passes_all": (mw <= 500 and logp <= 5 and hbd <= 5 and hba <= 10)
        }

        rules["values"] = {
            "molecular_weight": mw,
            "logP": logp,
            "h_bond_donors": hbd,
            "h_bond_acceptors": hba
        }

        return rules
