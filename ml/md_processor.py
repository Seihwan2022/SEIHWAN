"""
Molecular Dynamics Trajectory Processor

시분자동역학 시뮬레이션 데이터를 처리하고 시계열 특징을 추출합니다.
"""

import numpy as np
import pandas as pd
from typing import List, Dict, Tuple, Optional
from Bio.PDB import PDBParser, PDBIO
from Bio.PDB.Polypeptide import is_aa
import warnings

warnings.filterwarnings('ignore')


class MDTrajectoryProcessor:
    """
    MD 트라젝토리 데이터 처리 클래스

    분자동역학 시뮬레이션의 스냅샷들을 분석하여
    시간에 따른 결합 양상의 특징을 추출합니다.
    """

    def __init__(self, cutoff_distance: float = 5.0):
        """
        Parameters
        ----------
        cutoff_distance : float
            결합 부위 판단 기준 거리 (Angstrom)
        """
        self.cutoff_distance = cutoff_distance
        self.parser = PDBParser(QUIET=True)

    def calculate_distance(self, coord1: np.ndarray, coord2: np.ndarray) -> float:
        """두 좌표 사이의 유클리드 거리 계산"""
        return np.linalg.norm(coord1 - coord2)

    def extract_ligand_coordinates(self, structure, ligand_resname: str) -> np.ndarray:
        """
        리간드의 좌표 추출

        Parameters
        ----------
        structure : Bio.PDB.Structure
            PDB 구조
        ligand_resname : str
            리간드 이름

        Returns
        -------
        np.ndarray
            리간드 원자들의 좌표 배열 (N_atoms, 3)
        """
        coords = []
        for model in structure:
            for chain in model:
                for residue in chain:
                    if residue.resname == ligand_resname:
                        for atom in residue:
                            coords.append(atom.coord)
        return np.array(coords)

    def extract_protein_coordinates(self, structure) -> Dict[str, np.ndarray]:
        """
        단백질 잔기별 좌표 추출

        Returns
        -------
        Dict[str, np.ndarray]
            잔기 ID를 키로, CA 원자 좌표를 값으로 하는 딕셔너리
        """
        residue_coords = {}
        for model in structure:
            for chain in model:
                for residue in chain:
                    if is_aa(residue, standard=True):
                        if 'CA' in residue:
                            res_id = f"{chain.id}_{residue.resname}_{residue.id[1]}"
                            residue_coords[res_id] = residue['CA'].coord
        return residue_coords

    def compute_distance_matrix(self,
                                ligand_coords: np.ndarray,
                                protein_coords: Dict[str, np.ndarray]) -> Tuple[np.ndarray, List[str]]:
        """
        리간드-단백질 간 거리 행렬 계산

        Returns
        -------
        Tuple[np.ndarray, List[str]]
            (거리 행렬, 잔기 ID 리스트)
        """
        residue_ids = list(protein_coords.keys())
        n_residues = len(residue_ids)
        n_ligand_atoms = len(ligand_coords)

        # 각 잔기에 대한 최소 거리 계산
        min_distances = np.zeros(n_residues)

        for i, res_id in enumerate(residue_ids):
            protein_coord = protein_coords[res_id]
            distances = [self.calculate_distance(ligand_coord, protein_coord)
                        for ligand_coord in ligand_coords]
            min_distances[i] = min(distances)

        return min_distances, residue_ids

    def extract_interaction_features(self, structure, ligand_resname: str) -> Dict[str, float]:
        """
        단일 스냅샷에서 상호작용 특징 추출

        Returns
        -------
        Dict[str, float]
            추출된 특징들
        """
        ligand_coords = self.extract_ligand_coordinates(structure, ligand_resname)
        protein_coords = self.extract_protein_coordinates(structure)

        if len(ligand_coords) == 0 or len(protein_coords) == 0:
            return {}

        min_distances, residue_ids = self.compute_distance_matrix(ligand_coords, protein_coords)

        # 결합 부위 잔기 (cutoff 이내)
        binding_residues = min_distances <= self.cutoff_distance

        features = {
            'num_binding_residues': np.sum(binding_residues),
            'min_distance': np.min(min_distances),
            'mean_distance': np.mean(min_distances[binding_residues]) if np.any(binding_residues) else 0,
            'median_distance': np.median(min_distances[binding_residues]) if np.any(binding_residues) else 0,
            'std_distance': np.std(min_distances[binding_residues]) if np.any(binding_residues) else 0,
            'ligand_center_x': np.mean(ligand_coords[:, 0]),
            'ligand_center_y': np.mean(ligand_coords[:, 1]),
            'ligand_center_z': np.mean(ligand_coords[:, 2]),
            'ligand_radius': np.std(ligand_coords),
        }

        return features

    def process_trajectory(self,
                          pdb_files: List[str],
                          ligand_resname: str) -> pd.DataFrame:
        """
        MD 트라젝토리 (PDB 스냅샷 시리즈) 처리

        Parameters
        ----------
        pdb_files : List[str]
            시간 순서대로 정렬된 PDB 파일 경로 리스트
        ligand_resname : str
            리간드 이름

        Returns
        -------
        pd.DataFrame
            시간에 따른 특징 데이터프레임
        """
        features_list = []

        for i, pdb_file in enumerate(pdb_files):
            try:
                structure = self.parser.get_structure(f'frame_{i}', pdb_file)
                features = self.extract_interaction_features(structure, ligand_resname)

                if features:
                    features['frame'] = i
                    features['time'] = i  # 실제로는 시뮬레이션 시간을 사용
                    features_list.append(features)
            except Exception as e:
                print(f"Warning: Failed to process {pdb_file}: {e}")
                continue

        df = pd.DataFrame(features_list)
        return df

    def compute_temporal_features(self, df: pd.DataFrame, window_size: int = 5) -> pd.DataFrame:
        """
        시계열 특징 계산 (이동 평균, 변화율 등)

        Parameters
        ----------
        df : pd.DataFrame
            특징 데이터프레임
        window_size : int
            이동 평균 윈도우 크기

        Returns
        -------
        pd.DataFrame
            시계열 특징이 추가된 데이터프레임
        """
        # 수치형 컬럼만 선택
        numeric_cols = df.select_dtypes(include=[np.number]).columns.tolist()
        numeric_cols = [col for col in numeric_cols if col not in ['frame', 'time']]

        for col in numeric_cols:
            # 이동 평균
            df[f'{col}_ma'] = df[col].rolling(window=window_size, min_periods=1).mean()

            # 변화율
            df[f'{col}_change'] = df[col].diff()

            # 변동성 (이동 표준편차)
            df[f'{col}_volatility'] = df[col].rolling(window=window_size, min_periods=1).std()

        # NaN 값 처리
        df = df.fillna(0)

        return df

    def prepare_sequences(self,
                         df: pd.DataFrame,
                         sequence_length: int = 10,
                         prediction_horizon: int = 1) -> Tuple[np.ndarray, np.ndarray]:
        """
        시계열 데이터를 모델 학습용 시퀀스로 변환

        Parameters
        ----------
        df : pd.DataFrame
            특징 데이터프레임
        sequence_length : int
            입력 시퀀스 길이
        prediction_horizon : int
            예측 시점 (현재 시점으로부터 몇 프레임 후)

        Returns
        -------
        Tuple[np.ndarray, np.ndarray]
            (입력 시퀀스 배열, 타겟 배열)
            X shape: (N_samples, sequence_length, N_features)
            y shape: (N_samples, N_features)
        """
        # 메타데이터 컬럼 제외
        feature_cols = [col for col in df.columns if col not in ['frame', 'time']]

        data = df[feature_cols].values

        X, y = [], []

        for i in range(len(data) - sequence_length - prediction_horizon + 1):
            X.append(data[i:i+sequence_length])
            y.append(data[i+sequence_length+prediction_horizon-1])

        return np.array(X), np.array(y)

    def simulate_trajectory_from_pdb(self,
                                    pdb_file: str,
                                    ligand_resname: str,
                                    n_frames: int = 100,
                                    noise_level: float = 0.5) -> pd.DataFrame:
        """
        단일 PDB 구조에서 합성 트라젝토리 생성 (테스트용)

        실제 MD 시뮬레이션 데이터가 없을 때 사용

        Parameters
        ----------
        pdb_file : str
            PDB 파일 경로
        ligand_resname : str
            리간드 이름
        n_frames : int
            생성할 프레임 수
        noise_level : float
            좌표에 추가할 노이즈 수준 (Angstrom)

        Returns
        -------
        pd.DataFrame
            합성 트라젝토리 데이터
        """
        structure = self.parser.get_structure('original', pdb_file)
        base_features = self.extract_interaction_features(structure, ligand_resname)

        if not base_features:
            raise ValueError(f"No ligand {ligand_resname} found in {pdb_file}")

        features_list = []

        for frame in range(n_frames):
            # 시간에 따른 변화 시뮬레이션
            features = base_features.copy()

            # 주기적 변동 + 랜덤 노이즈
            time_factor = frame / n_frames
            periodic = np.sin(2 * np.pi * time_factor)

            features['num_binding_residues'] = max(1, int(
                features['num_binding_residues'] +
                2 * periodic +
                np.random.randn() * 0.5
            ))

            features['min_distance'] = max(0.1,
                features['min_distance'] +
                0.3 * periodic +
                np.random.randn() * noise_level
            )

            features['mean_distance'] = max(0.1,
                features['mean_distance'] +
                0.5 * periodic +
                np.random.randn() * noise_level
            )

            # 위치 변화
            for axis in ['x', 'y', 'z']:
                key = f'ligand_center_{axis}'
                features[key] = features[key] + 0.5 * periodic + np.random.randn() * noise_level

            features['frame'] = frame
            features['time'] = frame * 0.1  # 0.1 ns per frame
            features_list.append(features)

        return pd.DataFrame(features_list)
