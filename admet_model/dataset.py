"""
ADMET Dataset and DataLoader
ADMET 데이터셋 및 데이터 로더
"""

import numpy as np
import pandas as pd
import torch
from torch.utils.data import Dataset, DataLoader
from typing import Dict, List, Optional, Tuple
from .features import MolecularFeatureExtractor


class ADMETDataset(Dataset):
    """ADMET 멀티태스크 데이터셋"""

    def __init__(
        self,
        smiles_list: List[str],
        labels: Optional[Dict[str, np.ndarray]] = None,
        feature_extractor: Optional[MolecularFeatureExtractor] = None,
        precomputed_features: Optional[np.ndarray] = None
    ):
        """
        Args:
            smiles_list: SMILES 문자열 리스트
            labels: 태스크별 레이블 딕셔너리
            feature_extractor: 분자 특징 추출기
            precomputed_features: 사전 계산된 특징 (선택)
        """
        self.smiles_list = smiles_list
        self.labels = labels if labels is not None else {}

        if precomputed_features is not None:
            self.features = precomputed_features
        else:
            if feature_extractor is None:
                feature_extractor = MolecularFeatureExtractor()
            self.feature_extractor = feature_extractor
            print("특징 추출 중...")
            self.features, self.valid_indices = self._extract_features()
            print(f"완료: {len(self.valid_indices)}/{len(smiles_list)} 분자 처리됨")

            # 유효한 인덱스만 유지
            self._filter_by_valid_indices()

    def _extract_features(self) -> Tuple[np.ndarray, List[int]]:
        """모든 분자의 특징 추출"""
        return self.feature_extractor.extract_batch_features(self.smiles_list)

    def _filter_by_valid_indices(self):
        """유효한 인덱스만 유지"""
        if hasattr(self, 'valid_indices'):
            self.smiles_list = [self.smiles_list[i] for i in self.valid_indices]

            # 레이블도 필터링
            for task_name, task_labels in self.labels.items():
                if task_labels is not None:
                    self.labels[task_name] = task_labels[self.valid_indices]

    def __len__(self) -> int:
        return len(self.features)

    def __getitem__(self, idx: int) -> Dict:
        """
        Returns:
            딕셔너리: features, smiles, labels (있는 경우)
        """
        item = {
            'features': torch.FloatTensor(self.features[idx]),
            'smiles': self.smiles_list[idx],
            'idx': idx
        }

        # 레이블이 있는 경우 추가
        if self.labels:
            labels = {}
            for task_name, task_labels in self.labels.items():
                if task_labels is not None:
                    labels[task_name] = torch.FloatTensor(task_labels[idx])
            item['labels'] = labels

        return item


def collate_fn(batch: List[Dict]) -> Dict:
    """배치 콜레이트 함수"""
    features = torch.stack([item['features'] for item in batch])
    smiles = [item['smiles'] for item in batch]
    indices = [item['idx'] for item in batch]

    result = {
        'features': features,
        'smiles': smiles,
        'indices': indices
    }

    # 레이블이 있는 경우
    if 'labels' in batch[0]:
        task_names = batch[0]['labels'].keys()
        labels = {}
        for task_name in task_names:
            labels[task_name] = torch.stack([
                item['labels'][task_name] for item in batch
            ])
        result['labels'] = labels

    return result


def create_dataloader(
    smiles_list: List[str],
    labels: Optional[Dict[str, np.ndarray]] = None,
    feature_extractor: Optional[MolecularFeatureExtractor] = None,
    batch_size: int = 32,
    shuffle: bool = True,
    num_workers: int = 0
) -> DataLoader:
    """
    데이터 로더 생성

    Args:
        smiles_list: SMILES 문자열 리스트
        labels: 태스크별 레이블
        feature_extractor: 특징 추출기
        batch_size: 배치 크기
        shuffle: 셔플 여부
        num_workers: 워커 수

    Returns:
        DataLoader 객체
    """
    dataset = ADMETDataset(
        smiles_list=smiles_list,
        labels=labels,
        feature_extractor=feature_extractor
    )

    dataloader = DataLoader(
        dataset,
        batch_size=batch_size,
        shuffle=shuffle,
        num_workers=num_workers,
        collate_fn=collate_fn
    )

    return dataloader


def load_admet_data_from_csv(
    csv_path: str,
    smiles_column: str = 'smiles',
    task_columns: Optional[Dict[str, List[str]]] = None
) -> Tuple[List[str], Dict[str, np.ndarray]]:
    """
    CSV 파일에서 ADMET 데이터 로드

    Args:
        csv_path: CSV 파일 경로
        smiles_column: SMILES 컬럼 이름
        task_columns: 태스크별 컬럼 이름 딕셔너리

    Returns:
        (SMILES 리스트, 레이블 딕셔너리)
    """
    df = pd.read_csv(csv_path)

    # SMILES 추출
    smiles_list = df[smiles_column].tolist()

    # 레이블 추출
    labels = {}
    if task_columns:
        for task_name, columns in task_columns.items():
            task_data = df[columns].values.astype(np.float32)
            labels[task_name] = task_data

    return smiles_list, labels


def split_data(
    smiles_list: List[str],
    labels: Dict[str, np.ndarray],
    train_ratio: float = 0.8,
    val_ratio: float = 0.1,
    random_seed: int = 42
) -> Tuple[Dict, Dict, Dict]:
    """
    데이터를 train/val/test로 분할

    Args:
        smiles_list: SMILES 리스트
        labels: 레이블 딕셔너리
        train_ratio: 훈련 비율
        val_ratio: 검증 비율
        random_seed: 랜덤 시드

    Returns:
        (train_data, val_data, test_data) 딕셔너리
    """
    np.random.seed(random_seed)

    n_samples = len(smiles_list)
    indices = np.random.permutation(n_samples)

    n_train = int(n_samples * train_ratio)
    n_val = int(n_samples * val_ratio)

    train_indices = indices[:n_train]
    val_indices = indices[n_train:n_train + n_val]
    test_indices = indices[n_train + n_val:]

    def create_split(indices):
        split_smiles = [smiles_list[i] for i in indices]
        split_labels = {
            task: labels[task][indices] if labels[task] is not None else None
            for task in labels.keys()
        }
        return {'smiles': split_smiles, 'labels': split_labels}

    train_data = create_split(train_indices)
    val_data = create_split(val_indices)
    test_data = create_split(test_indices)

    return train_data, val_data, test_data
