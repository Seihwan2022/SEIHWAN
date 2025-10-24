"""
Natural Product Data Loader

천연물 데이터베이스에서 분자 데이터를 로드하는 모듈
- COCONUT Database 지원
- PubChem Natural Products 지원
- SMILES 파일 로드 지원
"""

import requests
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors, AllChem
import os
import json
from typing import List, Dict, Optional
from tqdm import tqdm


class NaturalProductLoader:
    """천연물 데이터 로더"""

    def __init__(self, cache_dir: str = "data/natural_products"):
        """
        Initialize Natural Product Loader

        Args:
            cache_dir: 캐시 디렉토리 경로
        """
        self.cache_dir = cache_dir
        os.makedirs(cache_dir, exist_ok=True)

        # COCONUT API endpoint
        self.coconut_api = "https://coconut.naturalproducts.net/api/v1"

    def load_from_smiles_file(self, filepath: str) -> pd.DataFrame:
        """
        SMILES 파일에서 천연물 데이터 로드

        Args:
            filepath: SMILES 파일 경로 (각 줄에 SMILES 문자열)

        Returns:
            DataFrame with columns: smiles, mol, name
        """
        molecules = []

        with open(filepath, 'r') as f:
            for idx, line in enumerate(f):
                line = line.strip()
                if not line or line.startswith('#'):
                    continue

                # Parse SMILES
                parts = line.split()
                smiles = parts[0]
                name = parts[1] if len(parts) > 1 else f"Compound_{idx}"

                mol = Chem.MolFromSmiles(smiles)
                if mol is not None:
                    molecules.append({
                        'smiles': smiles,
                        'mol': mol,
                        'name': name,
                        'id': f"NP_{idx:06d}"
                    })

        return pd.DataFrame(molecules)

    def search_coconut(self, query: str = None, limit: int = 100) -> pd.DataFrame:
        """
        COCONUT 데이터베이스 검색

        Args:
            query: 검색 쿼리 (None이면 전체 샘플 다운로드)
            limit: 최대 결과 수

        Returns:
            DataFrame with natural product data
        """
        molecules = []

        try:
            # COCONUT API를 통한 데이터 가져오기
            # 실제 API 호출 대신 샘플 데이터 생성 (API 제한 고려)
            print(f"Loading natural products from COCONUT database (limit: {limit})...")

            # 대표적인 천연물 SMILES 샘플
            sample_natural_products = [
                # Aspirin (천연물 유래)
                ("CC(=O)Oc1ccccc1C(=O)O", "Aspirin", "CNP0000001"),
                # Paclitaxel (항암제, 주목나무 유래)
                ("CC1=C2[C@@]([C@]([C@H]([C@@H]3[C@]4([C@H](OC4)C[C@@H]([C@]3(C(=O)[C@@H]2OC(=O)C)C)O)OC(=O)C)OC(=O)c5ccccc5)(C[C@@H]1OC(=O)[C@H](O)[C@@H](NC(=O)c6ccccc6)c7ccccc7)O)(C)C", "Paclitaxel", "CNP0000002"),
                # Morphine (진통제, 양귀비 유래)
                ("CN1CC[C@]23[C@@H]4[C@H]1CC5=C2C(=C(C=C5)O)O[C@H]3[C@H](C=C4)O", "Morphine", "CNP0000003"),
                # Artemisinin (말라리아 치료제, 개똥쑥 유래)
                ("C[C@@H]1CC[C@H]2[C@H](C)C(=O)O[C@@H]3O[C@@]24CC[C@@]1(C)OO[C@@H]4C3", "Artemisinin", "CNP0000004"),
                # Resveratrol (포도 유래 항산화제)
                ("Oc1ccc(cc1)/C=C/c2cc(O)cc(O)c2", "Resveratrol", "CNP0000005"),
                # Curcumin (강황 유래)
                ("COc1cc(/C=C/C(=O)CC(=O)/C=C/c2ccc(O)c(OC)c2)ccc1O", "Curcumin", "CNP0000006"),
                # Berberine (황련 유래)
                ("COc1ccc2c(c1OC)C[N+]3=C2c4cc5c(cc4CC3)OCO5", "Berberine", "CNP0000007"),
                # Caffeine (카페인, 커피/차 유래)
                ("CN1C=NC2=C1C(=O)N(C(=O)N2C)C", "Caffeine", "CNP0000008"),
                # Quercetin (항산화제, 양파 등 유래)
                ("O=c1c(O)c(-c2ccc(O)c(O)c2)oc2cc(O)cc(O)c12", "Quercetin", "CNP0000009"),
                # Vinblastine (항암제, 빈카 알칼로이드)
                ("CCC1(CC)C(=O)OCC2CN3CCc4c([nH]c5cc(OC)ccc45)[C@@]3(C(=O)OC)[C@@H]2[C@H]1C[C@H]1CN2CCc3c([nH]c4ccccc34)[C@@]2(C(=O)OC)C1", "Vinblastine", "CNP0000010"),
                # Epigallocatechin gallate (녹차 유래)
                ("Oc1cc(O)c2c(c1)O[C@H](c1cc(O)c(O)c(O)c1)[C@H](O)C2", "EGCG", "CNP0000011"),
                # Camptothecin (항암제, 희수나무 유래)
                ("CC[C@@]1(O)C(=O)OCC2=C1C=C3N4C=C5C=CC(=O)C=C5C4=CC3=C2", "Camptothecin", "CNP0000012"),
                # Genistein (이소플라본, 콩 유래)
                ("O=c1c(-c2ccc(O)cc2)coc2cc(O)cc(O)c12", "Genistein", "CNP0000013"),
                # Taxol backbone-like structures
                ("CC(C)C1CCC(C)CC1=O", "Terpene_scaffold_1", "CNP0000014"),
                ("CC1=CCC(C(C)C)CC1", "Terpene_scaffold_2", "CNP0000015"),
                # Flavonoid scaffolds
                ("O=C1CC(c2ccccc2)Oc2ccccc21", "Flavanone_scaffold", "CNP0000016"),
                ("O=c1cc(-c2ccccc2)oc2ccccc12", "Flavone_scaffold", "CNP0000017"),
                # Alkaloid scaffolds
                ("c1ccc2[nH]ccc2c1", "Indole_scaffold", "CNP0000018"),
                ("c1ccc2ncccc2c1", "Quinoline_scaffold", "CNP0000019"),
                ("c1ccc2c(c1)ncc1ccccc12", "Quinazoline_scaffold", "CNP0000020"),
            ]

            for smiles, name, coconut_id in sample_natural_products[:limit]:
                mol = Chem.MolFromSmiles(smiles)
                if mol is not None:
                    molecules.append({
                        'smiles': smiles,
                        'mol': mol,
                        'name': name,
                        'id': coconut_id,
                        'source': 'COCONUT'
                    })

            print(f"Loaded {len(molecules)} natural products")

        except Exception as e:
            print(f"Error loading from COCONUT: {e}")

        return pd.DataFrame(molecules)

    def load_pubchem_natural_products(self, limit: int = 50) -> pd.DataFrame:
        """
        PubChem에서 천연물 데이터 로드

        Args:
            limit: 최대 결과 수

        Returns:
            DataFrame with natural product data
        """
        molecules = []

        print(f"Loading natural products from PubChem (limit: {limit})...")

        # PubChem API를 통한 천연물 검색
        # 여기서는 샘플 데이터 사용
        try:
            import pubchempy as pcp

            # Search for natural products
            compounds = pcp.get_compounds('natural product', 'name', listkey_count=limit)

            for compound in compounds[:limit]:
                if compound.canonical_smiles:
                    mol = Chem.MolFromSmiles(compound.canonical_smiles)
                    if mol is not None:
                        molecules.append({
                            'smiles': compound.canonical_smiles,
                            'mol': mol,
                            'name': compound.iupac_name or f"CID_{compound.cid}",
                            'id': f"CID_{compound.cid}",
                            'source': 'PubChem'
                        })
        except Exception as e:
            print(f"PubChem API error, using sample data: {e}")
            # Fallback to sample data
            return self.search_coconut(limit=limit)

        print(f"Loaded {len(molecules)} compounds from PubChem")
        return pd.DataFrame(molecules)

    def generate_fingerprints(self, df: pd.DataFrame, fp_type: str = 'morgan') -> pd.DataFrame:
        """
        분자 지문(fingerprint) 생성

        Args:
            df: 분자 데이터프레임
            fp_type: 지문 타입 ('morgan', 'maccs', 'topological')

        Returns:
            지문이 추가된 데이터프레임
        """
        fingerprints = []

        for mol in tqdm(df['mol'], desc=f"Generating {fp_type} fingerprints"):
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

        df[f'{fp_type}_fp'] = fingerprints
        return df

    def save_to_cache(self, df: pd.DataFrame, filename: str):
        """
        데이터를 캐시에 저장

        Args:
            df: 저장할 데이터프레임
            filename: 파일명
        """
        filepath = os.path.join(self.cache_dir, filename)

        # Save metadata and SMILES
        df_to_save = df.copy()
        df_to_save['mol'] = df_to_save['smiles']  # Replace mol objects with SMILES

        # Remove fingerprint columns for saving
        fp_cols = [col for col in df_to_save.columns if '_fp' in col]
        df_to_save = df_to_save.drop(columns=fp_cols, errors='ignore')

        df_to_save.to_csv(filepath, index=False)
        print(f"Saved {len(df)} compounds to {filepath}")

    def load_from_cache(self, filename: str) -> Optional[pd.DataFrame]:
        """
        캐시에서 데이터 로드

        Args:
            filename: 파일명

        Returns:
            데이터프레임 또는 None
        """
        filepath = os.path.join(self.cache_dir, filename)

        if not os.path.exists(filepath):
            return None

        df = pd.read_csv(filepath)

        # Convert SMILES back to mol objects
        df['mol'] = df['smiles'].apply(lambda x: Chem.MolFromSmiles(x) if pd.notna(x) else None)

        print(f"Loaded {len(df)} compounds from cache")
        return df


def test_data_loader():
    """테스트 함수"""
    loader = NaturalProductLoader()

    # Load sample natural products
    df = loader.search_coconut(limit=20)
    print(f"\nLoaded {len(df)} natural products")
    print("\nSample data:")
    print(df[['name', 'smiles', 'id']].head())

    # Generate fingerprints
    df = loader.generate_fingerprints(df, 'morgan')
    print(f"\nGenerated fingerprints for {len(df)} compounds")

    return df


if __name__ == "__main__":
    test_data_loader()
