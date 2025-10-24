"""
ADMET Multitask Neural Network Model
ADMET 멀티태스크 신경망 모델

공유 인코더와 5개의 태스크별 예측 헤드로 구성된
멀티태스크 학습 아키텍처
"""

import torch
import torch.nn as nn
import torch.nn.functional as F
from typing import Dict, List, Optional, Tuple


class SharedEncoder(nn.Module):
    """공유 특징 인코더 네트워크"""

    def __init__(
        self,
        input_dim: int,
        hidden_dims: List[int] = [1024, 512, 256],
        dropout: float = 0.3
    ):
        """
        Args:
            input_dim: 입력 특징 차원
            hidden_dims: 은닉층 차원 리스트
            dropout: 드롭아웃 비율
        """
        super(SharedEncoder, self).__init__()

        layers = []
        prev_dim = input_dim

        for hidden_dim in hidden_dims:
            layers.extend([
                nn.Linear(prev_dim, hidden_dim),
                nn.BatchNorm1d(hidden_dim),
                nn.ReLU(),
                nn.Dropout(dropout)
            ])
            prev_dim = hidden_dim

        self.encoder = nn.Sequential(*layers)
        self.output_dim = prev_dim

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        """
        Args:
            x: 입력 특징 [batch_size, input_dim]

        Returns:
            인코딩된 특징 [batch_size, output_dim]
        """
        return self.encoder(x)


class TaskHead(nn.Module):
    """개별 태스크 예측 헤드"""

    def __init__(
        self,
        input_dim: int,
        hidden_dim: int = 128,
        num_outputs: int = 1,
        dropout: float = 0.2
    ):
        """
        Args:
            input_dim: 입력 차원 (인코더 출력)
            hidden_dim: 태스크 헤드 은닉 차원
            num_outputs: 출력 개수 (예측 대상 수)
            dropout: 드롭아웃 비율
        """
        super(TaskHead, self).__init__()

        self.head = nn.Sequential(
            nn.Linear(input_dim, hidden_dim),
            nn.BatchNorm1d(hidden_dim),
            nn.ReLU(),
            nn.Dropout(dropout),
            nn.Linear(hidden_dim, num_outputs)
        )

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        """
        Args:
            x: 인코더 출력 [batch_size, input_dim]

        Returns:
            태스크 예측 [batch_size, num_outputs]
        """
        return self.head(x)


class ADMETMultitaskModel(nn.Module):
    """
    ADMET 멀티태스크 예측 모델

    5개의 ADMET 특성을 동시에 예측:
    1. Absorption (흡수) - 생체이용률, 장투과성
    2. Distribution (분포) - 혈장단백결합, BBB 투과
    3. Metabolism (대사) - CYP450 상호작용
    4. Excretion (배설) - 반감기, 청소율
    5. Toxicity (독성) - hERG 저해, 간독성
    """

    def __init__(
        self,
        input_dim: int,
        encoder_hidden_dims: List[int] = [1024, 512, 256],
        task_hidden_dim: int = 128,
        encoder_dropout: float = 0.3,
        task_dropout: float = 0.2
    ):
        """
        Args:
            input_dim: 입력 특징 차원
            encoder_hidden_dims: 공유 인코더 은닉층 차원
            task_hidden_dim: 태스크 헤드 은닉 차원
            encoder_dropout: 인코더 드롭아웃
            task_dropout: 태스크 헤드 드롭아웃
        """
        super(ADMETMultitaskModel, self).__init__()

        # 공유 특징 인코더
        self.encoder = SharedEncoder(
            input_dim=input_dim,
            hidden_dims=encoder_hidden_dims,
            dropout=encoder_dropout
        )

        encoder_output_dim = self.encoder.output_dim

        # ADMET 태스크별 예측 헤드
        # 1. Absorption (흡수)
        self.absorption_head = TaskHead(
            input_dim=encoder_output_dim,
            hidden_dim=task_hidden_dim,
            num_outputs=3,  # Caco-2, Bioavailability, Solubility
            dropout=task_dropout
        )

        # 2. Distribution (분포)
        self.distribution_head = TaskHead(
            input_dim=encoder_output_dim,
            hidden_dim=task_hidden_dim,
            num_outputs=3,  # PPB, BBB, VDss
            dropout=task_dropout
        )

        # 3. Metabolism (대사)
        self.metabolism_head = TaskHead(
            input_dim=encoder_output_dim,
            hidden_dim=task_hidden_dim,
            num_outputs=5,  # CYP1A2, CYP2C9, CYP2C19, CYP2D6, CYP3A4
            dropout=task_dropout
        )

        # 4. Excretion (배설)
        self.excretion_head = TaskHead(
            input_dim=encoder_output_dim,
            hidden_dim=task_hidden_dim,
            num_outputs=2,  # Half-life, Clearance
            dropout=task_dropout
        )

        # 5. Toxicity (독성)
        self.toxicity_head = TaskHead(
            input_dim=encoder_output_dim,
            hidden_dim=task_hidden_dim,
            num_outputs=4,  # hERG, Hepatotoxicity, Carcinogenicity, AMES
            dropout=task_dropout
        )

        # 태스크 이름 정의
        self.task_names = [
            'absorption', 'distribution', 'metabolism',
            'excretion', 'toxicity'
        ]

        # 태스크별 출력 이름
        self.output_names = {
            'absorption': ['caco2', 'bioavailability', 'solubility'],
            'distribution': ['ppb', 'bbb', 'vdss'],
            'metabolism': ['cyp1a2', 'cyp2c9', 'cyp2c19', 'cyp2d6', 'cyp3a4'],
            'excretion': ['half_life', 'clearance'],
            'toxicity': ['herg', 'hepatotoxicity', 'carcinogenicity', 'ames']
        }

    def forward(
        self,
        x: torch.Tensor,
        return_encoded: bool = False
    ) -> Dict[str, torch.Tensor]:
        """
        순전파

        Args:
            x: 입력 특징 [batch_size, input_dim]
            return_encoded: 인코딩된 특징도 반환할지 여부

        Returns:
            태스크별 예측 딕셔너리
        """
        # 공유 인코더
        encoded = self.encoder(x)

        # 각 태스크별 예측
        predictions = {
            'absorption': self.absorption_head(encoded),
            'distribution': self.distribution_head(encoded),
            'metabolism': self.metabolism_head(encoded),
            'excretion': self.excretion_head(encoded),
            'toxicity': self.toxicity_head(encoded)
        }

        if return_encoded:
            predictions['encoded'] = encoded

        return predictions

    def predict_proba(
        self,
        x: torch.Tensor
    ) -> Dict[str, torch.Tensor]:
        """
        확률 예측 (분류 태스크에 대해 sigmoid 적용)

        Args:
            x: 입력 특징

        Returns:
            확률 예측 딕셔너리
        """
        self.eval()
        with torch.no_grad():
            predictions = self.forward(x)

            # Metabolism과 Toxicity는 분류 문제 (sigmoid)
            predictions['metabolism'] = torch.sigmoid(predictions['metabolism'])
            predictions['toxicity'] = torch.sigmoid(predictions['toxicity'])

            # 나머지는 회귀 문제 (그대로 유지)

        return predictions

    def get_num_parameters(self) -> int:
        """모델 파라미터 개수 반환"""
        return sum(p.numel() for p in self.parameters())

    def get_trainable_parameters(self) -> int:
        """학습 가능한 파라미터 개수 반환"""
        return sum(p.numel() for p in self.parameters() if p.requires_grad)


class ADMETLoss(nn.Module):
    """
    ADMET 멀티태스크 손실 함수

    회귀와 분류 태스크를 동시에 처리
    """

    def __init__(
        self,
        task_weights: Optional[Dict[str, float]] = None,
        regression_loss: str = 'mse',
        classification_loss: str = 'bce'
    ):
        """
        Args:
            task_weights: 태스크별 가중치
            regression_loss: 회귀 손실 ('mse' 또는 'mae')
            classification_loss: 분류 손실 ('bce')
        """
        super(ADMETLoss, self).__init__()

        # 기본 태스크 가중치
        if task_weights is None:
            task_weights = {
                'absorption': 1.0,
                'distribution': 1.0,
                'metabolism': 1.0,
                'excretion': 1.0,
                'toxicity': 1.5  # 독성이 더 중요
            }
        self.task_weights = task_weights

        # 손실 함수 선택
        if regression_loss == 'mse':
            self.regression_criterion = nn.MSELoss()
        elif regression_loss == 'mae':
            self.regression_criterion = nn.L1Loss()
        else:
            raise ValueError(f"Unknown regression loss: {regression_loss}")

        if classification_loss == 'bce':
            self.classification_criterion = nn.BCEWithLogitsLoss()
        else:
            raise ValueError(f"Unknown classification loss: {classification_loss}")

    def forward(
        self,
        predictions: Dict[str, torch.Tensor],
        targets: Dict[str, torch.Tensor],
        masks: Optional[Dict[str, torch.Tensor]] = None
    ) -> Tuple[torch.Tensor, Dict[str, float]]:
        """
        손실 계산

        Args:
            predictions: 모델 예측
            targets: 실제 값
            masks: 유효한 데이터 마스크 (결측값 처리)

        Returns:
            (전체 손실, 태스크별 손실 딕셔너리)
        """
        total_loss = 0.0
        task_losses = {}

        # Absorption, Distribution, Excretion: 회귀
        for task in ['absorption', 'distribution', 'excretion']:
            if task in predictions and task in targets:
                pred = predictions[task]
                target = targets[task]

                if masks is not None and task in masks:
                    mask = masks[task]
                    pred = pred[mask]
                    target = target[mask]

                if pred.numel() > 0:
                    loss = self.regression_criterion(pred, target)
                    weighted_loss = self.task_weights[task] * loss
                    total_loss += weighted_loss
                    task_losses[task] = loss.item()

        # Metabolism, Toxicity: 분류
        for task in ['metabolism', 'toxicity']:
            if task in predictions and task in targets:
                pred = predictions[task]
                target = targets[task]

                if masks is not None and task in masks:
                    mask = masks[task]
                    pred = pred[mask]
                    target = target[mask]

                if pred.numel() > 0:
                    loss = self.classification_criterion(pred, target)
                    weighted_loss = self.task_weights[task] * loss
                    total_loss += weighted_loss
                    task_losses[task] = loss.item()

        return total_loss, task_losses
