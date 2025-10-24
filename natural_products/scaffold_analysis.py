"""
Scaffold Analysis Module

분자 스캐폴드 추출 및 분석 모듈
- Bemis-Murcko scaffolds
- Generic scaffolds
- Scaffold tree
- Scaffold 빈도 분석
"""

from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit.Chem import Draw
from collections import Counter, defaultdict
import pandas as pd
from typing import List, Dict, Tuple, Optional
import numpy as np


class ScaffoldAnalyzer:
    """스캐폴드 분석기"""

    def __init__(self):
        """Initialize Scaffold Analyzer"""
        self.scaffold_cache = {}

    def get_bemis_murcko_scaffold(self, mol) -> Optional[Chem.Mol]:
        """
        Bemis-Murcko 스캐폴드 추출

        분자의 핵심 골격 구조를 추출 (측쇄 제거)

        Args:
            mol: RDKit molecule object

        Returns:
            Scaffold molecule object
        """
        if mol is None:
            return None

        try:
            scaffold = MurckoScaffold.GetScaffoldForMol(mol)
            return scaffold
        except:
            return None

    def get_generic_scaffold(self, mol) -> Optional[Chem.Mol]:
        """
        Generic 스캐폴드 추출

        모든 원자를 탄소로 변환하고 모든 결합을 단일 결합으로 변환

        Args:
            mol: RDKit molecule object

        Returns:
            Generic scaffold molecule object
        """
        if mol is None:
            return None

        try:
            scaffold = MurckoScaffold.MakeScaffoldGeneric(
                MurckoScaffold.GetScaffoldForMol(mol)
            )
            return scaffold
        except:
            return None

    def get_scaffold_smiles(self, mol, scaffold_type: str = 'bemis_murcko') -> Optional[str]:
        """
        스캐폴드 SMILES 문자열 반환

        Args:
            mol: RDKit molecule object
            scaffold_type: 'bemis_murcko' or 'generic'

        Returns:
            Scaffold SMILES string
        """
        if scaffold_type == 'bemis_murcko':
            scaffold = self.get_bemis_murcko_scaffold(mol)
        elif scaffold_type == 'generic':
            scaffold = self.get_generic_scaffold(mol)
        else:
            raise ValueError(f"Unknown scaffold type: {scaffold_type}")

        if scaffold is None:
            return None

        return Chem.MolToSmiles(scaffold)

    def analyze_scaffold(self, scaffold_mol) -> Dict:
        """
        스캐폴드 구조 분석

        Args:
            scaffold_mol: Scaffold molecule object

        Returns:
            Dict with scaffold properties
        """
        if scaffold_mol is None:
            return None

        from rdkit.Chem import Descriptors, Lipinski

        return {
            'scaffold_smiles': Chem.MolToSmiles(scaffold_mol),
            'num_atoms': scaffold_mol.GetNumAtoms(),
            'num_rings': Lipinski.RingCount(scaffold_mol),
            'num_aromatic_rings': Lipinski.NumAromaticRings(scaffold_mol),
            'num_heteroatoms': Lipinski.NumHeteroatoms(scaffold_mol),
            'molecular_weight': round(Descriptors.MolWt(scaffold_mol), 2)
        }

    def extract_scaffolds_from_dataframe(self, df: pd.DataFrame,
                                        scaffold_type: str = 'bemis_murcko') -> pd.DataFrame:
        """
        데이터프레임의 모든 분자에서 스캐폴드 추출

        Args:
            df: DataFrame with 'mol' column
            scaffold_type: 'bemis_murcko' or 'generic'

        Returns:
            DataFrame with scaffold information
        """
        scaffolds = []
        scaffold_mols = []
        scaffold_analyses = []

        for mol in df['mol']:
            scaffold_smiles = self.get_scaffold_smiles(mol, scaffold_type)

            if scaffold_smiles:
                scaffolds.append(scaffold_smiles)

                if scaffold_type == 'bemis_murcko':
                    scaffold_mol = self.get_bemis_murcko_scaffold(mol)
                else:
                    scaffold_mol = self.get_generic_scaffold(mol)

                scaffold_mols.append(scaffold_mol)
                scaffold_analyses.append(self.analyze_scaffold(scaffold_mol))
            else:
                scaffolds.append(None)
                scaffold_mols.append(None)
                scaffold_analyses.append(None)

        df[f'{scaffold_type}_scaffold'] = scaffolds
        df[f'{scaffold_type}_scaffold_mol'] = scaffold_mols

        # Add scaffold analysis columns
        if scaffold_analyses and scaffold_analyses[0] is not None:
            for key in scaffold_analyses[0].keys():
                df[f'scaffold_{key}'] = [
                    analysis[key] if analysis else None
                    for analysis in scaffold_analyses
                ]

        return df

    def count_scaffolds(self, df: pd.DataFrame,
                       scaffold_type: str = 'bemis_murcko') -> pd.DataFrame:
        """
        스캐폴드 빈도 계산

        Args:
            df: DataFrame with scaffold column
            scaffold_type: 'bemis_murcko' or 'generic'

        Returns:
            DataFrame with scaffold counts sorted by frequency
        """
        scaffold_col = f'{scaffold_type}_scaffold'

        if scaffold_col not in df.columns:
            raise ValueError(f"Column {scaffold_col} not found. Run extract_scaffolds_from_dataframe first.")

        # Count scaffolds
        scaffold_counts = Counter(df[scaffold_col].dropna())

        # Create result dataframe
        result = pd.DataFrame([
            {
                'scaffold_smiles': scaffold,
                'count': count,
                'frequency': round(count / len(df), 4)
            }
            for scaffold, count in scaffold_counts.most_common()
        ])

        # Add scaffold molecules
        result['scaffold_mol'] = result['scaffold_smiles'].apply(
            lambda x: Chem.MolFromSmiles(x) if x else None
        )

        return result

    def find_novel_scaffolds(self, df: pd.DataFrame,
                            reference_df: pd.DataFrame,
                            scaffold_type: str = 'bemis_murcko',
                            min_frequency: int = 1) -> pd.DataFrame:
        """
        신규 스캐폴드 발굴 (참조 데이터셋에 없는 스캐폴드)

        Args:
            df: Target DataFrame
            reference_df: Reference DataFrame (e.g., known drugs)
            scaffold_type: 'bemis_murcko' or 'generic'
            min_frequency: Minimum frequency in target dataset

        Returns:
            DataFrame with novel scaffolds
        """
        scaffold_col = f'{scaffold_type}_scaffold'

        # Extract scaffolds from both datasets
        if scaffold_col not in df.columns:
            df = self.extract_scaffolds_from_dataframe(df, scaffold_type)

        if scaffold_col not in reference_df.columns:
            reference_df = self.extract_scaffolds_from_dataframe(reference_df, scaffold_type)

        # Get scaffold sets
        target_scaffolds = set(df[scaffold_col].dropna())
        reference_scaffolds = set(reference_df[scaffold_col].dropna())

        # Find novel scaffolds
        novel_scaffolds = target_scaffolds - reference_scaffolds

        # Count frequencies
        scaffold_counts = Counter(df[scaffold_col].dropna())

        # Filter by minimum frequency
        novel_scaffolds_filtered = [
            scaffold for scaffold in novel_scaffolds
            if scaffold_counts[scaffold] >= min_frequency
        ]

        # Create result dataframe
        result = pd.DataFrame([
            {
                'scaffold_smiles': scaffold,
                'count': scaffold_counts[scaffold],
                'frequency': round(scaffold_counts[scaffold] / len(df), 4)
            }
            for scaffold in novel_scaffolds_filtered
        ])

        # Sort by count
        result = result.sort_values('count', ascending=False).reset_index(drop=True)

        # Add scaffold molecules
        result['scaffold_mol'] = result['scaffold_smiles'].apply(
            lambda x: Chem.MolFromSmiles(x) if x else None
        )

        return result

    def cluster_by_scaffold(self, df: pd.DataFrame,
                           scaffold_type: str = 'bemis_murcko') -> Dict[str, pd.DataFrame]:
        """
        스캐폴드별로 분자 그룹화

        Args:
            df: DataFrame with scaffold column
            scaffold_type: 'bemis_murcko' or 'generic'

        Returns:
            Dict mapping scaffold SMILES to DataFrames
        """
        scaffold_col = f'{scaffold_type}_scaffold'

        if scaffold_col not in df.columns:
            raise ValueError(f"Column {scaffold_col} not found.")

        clusters = {}

        for scaffold in df[scaffold_col].dropna().unique():
            clusters[scaffold] = df[df[scaffold_col] == scaffold].copy()

        return clusters

    def get_scaffold_diversity(self, df: pd.DataFrame,
                              scaffold_type: str = 'bemis_murcko') -> Dict:
        """
        스캐폴드 다양성 분석

        Args:
            df: DataFrame with scaffold column
            scaffold_type: 'bemis_murcko' or 'generic'

        Returns:
            Dict with diversity metrics
        """
        scaffold_col = f'{scaffold_type}_scaffold'

        if scaffold_col not in df.columns:
            raise ValueError(f"Column {scaffold_col} not found.")

        total_molecules = len(df)
        unique_scaffolds = df[scaffold_col].nunique()
        scaffold_counts = df[scaffold_col].value_counts()

        # Calculate diversity metrics
        diversity = {
            'total_molecules': total_molecules,
            'unique_scaffolds': unique_scaffolds,
            'diversity_ratio': round(unique_scaffolds / total_molecules, 3),
            'max_cluster_size': scaffold_counts.max(),
            'min_cluster_size': scaffold_counts.min(),
            'mean_cluster_size': round(scaffold_counts.mean(), 2),
            'median_cluster_size': scaffold_counts.median(),
            'singleton_scaffolds': sum(scaffold_counts == 1),
            'singleton_ratio': round(sum(scaffold_counts == 1) / unique_scaffolds, 3)
        }

        return diversity

    def visualize_scaffolds(self, scaffold_df: pd.DataFrame,
                           max_scaffolds: int = 20,
                           mols_per_row: int = 5,
                           img_size: Tuple[int, int] = (300, 300)) -> object:
        """
        스캐폴드 시각화

        Args:
            scaffold_df: DataFrame with 'scaffold_mol' column
            max_scaffolds: Maximum number of scaffolds to display
            mols_per_row: Number of molecules per row
            img_size: Image size for each molecule

        Returns:
            PIL Image object
        """
        if 'scaffold_mol' not in scaffold_df.columns:
            raise ValueError("Column 'scaffold_mol' not found")

        # Get top scaffolds
        top_scaffolds = scaffold_df.head(max_scaffolds)

        # Prepare labels
        legends = []
        for idx, row in top_scaffolds.iterrows():
            if 'count' in row:
                legends.append(f"Count: {row['count']}")
            else:
                legends.append(f"Scaffold {idx}")

        # Draw molecules
        img = Draw.MolsToGridImage(
            list(top_scaffolds['scaffold_mol']),
            molsPerRow=mols_per_row,
            subImgSize=img_size,
            legends=legends
        )

        return img


def test_scaffold_analysis():
    """테스트 함수"""
    analyzer = ScaffoldAnalyzer()

    # Test molecules
    test_molecules = [
        Chem.MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O"),  # Aspirin
        Chem.MolFromSmiles("CN1C=NC2=C1C(=O)N(C(=O)N2C)C"),  # Caffeine
        Chem.MolFromSmiles("Oc1ccc(cc1)/C=C/c2cc(O)cc(O)c2"),  # Resveratrol
        Chem.MolFromSmiles("COc1cc(/C=C/C(=O)CC(=O)/C=C/c2ccc(O)c(OC)c2)ccc1O"),  # Curcumin
    ]

    names = ["Aspirin", "Caffeine", "Resveratrol", "Curcumin"]

    for mol, name in zip(test_molecules, names):
        print(f"\n{name}:")

        # Bemis-Murcko scaffold
        bm_scaffold = analyzer.get_bemis_murcko_scaffold(mol)
        bm_smiles = Chem.MolToSmiles(bm_scaffold) if bm_scaffold else None
        print(f"Bemis-Murcko: {bm_smiles}")

        # Generic scaffold
        gen_scaffold = analyzer.get_generic_scaffold(mol)
        gen_smiles = Chem.MolToSmiles(gen_scaffold) if gen_scaffold else None
        print(f"Generic: {gen_smiles}")

        # Scaffold analysis
        if bm_scaffold:
            analysis = analyzer.analyze_scaffold(bm_scaffold)
            print(f"Scaffold properties: {analysis}")


if __name__ == "__main__":
    test_scaffold_analysis()
