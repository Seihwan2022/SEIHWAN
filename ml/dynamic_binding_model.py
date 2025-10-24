"""
Dynamic Binding Mode Prediction Model

LSTM 기반 시계열 딥러닝 모델로 시간에 따른 결합 양상을 예측합니다.
"""

import torch
import torch.nn as nn
import torch.nn.functional as F
import numpy as np
from typing import Tuple, Optional


class DynamicBindingModel(nn.Module):
    """
    시간 의존적 결합 모드 예측을 위한 LSTM 모델

    특징:
    - 양방향 LSTM으로 시계열 패턴 학습
    - 어텐션 메커니즘으로 중요한 시점 강조
    - 잔차 연결로 깊은 네트워크 학습 안정화
    """

    def __init__(self,
                 input_size: int,
                 hidden_size: int = 128,
                 num_layers: int = 2,
                 dropout: float = 0.2,
                 use_attention: bool = True):
        """
        Parameters
        ----------
        input_size : int
            입력 특징 차원
        hidden_size : int
            LSTM 은닉층 크기
        num_layers : int
            LSTM 레이어 수
        dropout : float
            드롭아웃 비율
        use_attention : bool
            어텐션 메커니즘 사용 여부
        """
        super(DynamicBindingModel, self).__init__()

        self.input_size = input_size
        self.hidden_size = hidden_size
        self.num_layers = num_layers
        self.use_attention = use_attention

        # 입력 정규화
        self.input_norm = nn.BatchNorm1d(input_size)

        # 양방향 LSTM
        self.lstm = nn.LSTM(
            input_size=input_size,
            hidden_size=hidden_size,
            num_layers=num_layers,
            batch_first=True,
            dropout=dropout if num_layers > 1 else 0,
            bidirectional=True
        )

        # 어텐션 메커니즘
        if use_attention:
            self.attention = nn.Sequential(
                nn.Linear(hidden_size * 2, hidden_size),
                nn.Tanh(),
                nn.Linear(hidden_size, 1)
            )

        # 출력 레이어
        lstm_output_size = hidden_size * 2  # bidirectional
        self.fc_layers = nn.Sequential(
            nn.Linear(lstm_output_size, hidden_size),
            nn.ReLU(),
            nn.Dropout(dropout),
            nn.Linear(hidden_size, hidden_size // 2),
            nn.ReLU(),
            nn.Dropout(dropout),
            nn.Linear(hidden_size // 2, input_size)
        )

        # 잔차 연결용 projection
        self.residual_projection = nn.Linear(input_size, input_size)

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        """
        순전파

        Parameters
        ----------
        x : torch.Tensor
            입력 시퀀스 (batch_size, sequence_length, input_size)

        Returns
        -------
        torch.Tensor
            예측 결과 (batch_size, input_size)
        """
        batch_size, seq_len, _ = x.shape

        # 입력 정규화 (각 시점별로)
        x_reshaped = x.reshape(-1, self.input_size)
        x_normalized = self.input_norm(x_reshaped)
        x_normalized = x_normalized.reshape(batch_size, seq_len, self.input_size)

        # LSTM 처리
        lstm_out, (h_n, c_n) = self.lstm(x_normalized)
        # lstm_out: (batch_size, seq_len, hidden_size * 2)

        # 어텐션 적용
        if self.use_attention:
            # 각 시점의 중요도 계산
            attention_scores = self.attention(lstm_out)  # (batch_size, seq_len, 1)
            attention_weights = F.softmax(attention_scores, dim=1)

            # 가중 평균
            context_vector = torch.sum(lstm_out * attention_weights, dim=1)
            # context_vector: (batch_size, hidden_size * 2)
        else:
            # 마지막 시점의 출력 사용
            context_vector = lstm_out[:, -1, :]

        # 출력 레이어
        output = self.fc_layers(context_vector)

        # 잔차 연결 (마지막 입력 시점과 연결)
        residual = self.residual_projection(x[:, -1, :])
        output = output + residual

        return output

    def predict_sequence(self,
                        x: torch.Tensor,
                        n_steps: int = 10) -> torch.Tensor:
        """
        자동회귀 방식으로 미래 시퀀스 예측

        Parameters
        ----------
        x : torch.Tensor
            초기 입력 시퀀스 (batch_size, sequence_length, input_size)
        n_steps : int
            예측할 미래 시점 수

        Returns
        -------
        torch.Tensor
            예측된 시퀀스 (batch_size, n_steps, input_size)
        """
        self.eval()
        predictions = []

        current_sequence = x.clone()

        with torch.no_grad():
            for _ in range(n_steps):
                # 다음 시점 예측
                next_pred = self.forward(current_sequence)
                predictions.append(next_pred.unsqueeze(1))

                # 시퀀스 업데이트 (가장 오래된 시점 제거, 새 예측 추가)
                current_sequence = torch.cat([
                    current_sequence[:, 1:, :],
                    next_pred.unsqueeze(1)
                ], dim=1)

        return torch.cat(predictions, dim=1)


class BindingModeClassifier(nn.Module):
    """
    결합 모드 분류 모델

    시계열 특징을 입력받아 결합 모드 유형을 분류합니다.
    (예: stable, unstable, transient, etc.)
    """

    def __init__(self,
                 input_size: int,
                 num_classes: int = 3,
                 hidden_size: int = 64,
                 num_layers: int = 2):
        """
        Parameters
        ----------
        input_size : int
            입력 특징 차원
        num_classes : int
            결합 모드 클래스 수
        hidden_size : int
            LSTM 은닉층 크기
        num_layers : int
            LSTM 레이어 수
        """
        super(BindingModeClassifier, self).__init__()

        self.lstm = nn.LSTM(
            input_size=input_size,
            hidden_size=hidden_size,
            num_layers=num_layers,
            batch_first=True,
            bidirectional=True
        )

        self.classifier = nn.Sequential(
            nn.Linear(hidden_size * 2, hidden_size),
            nn.ReLU(),
            nn.Dropout(0.3),
            nn.Linear(hidden_size, num_classes)
        )

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        """
        순전파

        Parameters
        ----------
        x : torch.Tensor
            입력 시퀀스 (batch_size, sequence_length, input_size)

        Returns
        -------
        torch.Tensor
            클래스 로짓 (batch_size, num_classes)
        """
        lstm_out, _ = self.lstm(x)
        # 마지막 시점의 출력 사용
        last_output = lstm_out[:, -1, :]
        logits = self.classifier(last_output)
        return logits


class EnsembleBindingModel(nn.Module):
    """
    앙상블 모델: 회귀 + 분류 동시 수행
    """

    def __init__(self,
                 input_size: int,
                 hidden_size: int = 128,
                 num_classes: int = 3):
        """
        Parameters
        ----------
        input_size : int
            입력 특징 차원
        hidden_size : int
            은닉층 크기
        num_classes : int
            결합 모드 클래스 수
        """
        super(EnsembleBindingModel, self).__init__()

        # 회귀 모델 (시계열 예측)
        self.regressor = DynamicBindingModel(
            input_size=input_size,
            hidden_size=hidden_size,
            use_attention=True
        )

        # 분류 모델 (결합 모드 유형)
        self.classifier = BindingModeClassifier(
            input_size=input_size,
            num_classes=num_classes,
            hidden_size=hidden_size // 2
        )

    def forward(self, x: torch.Tensor) -> Tuple[torch.Tensor, torch.Tensor]:
        """
        순전파

        Returns
        -------
        Tuple[torch.Tensor, torch.Tensor]
            (회귀 예측, 분류 로짓)
        """
        regression_output = self.regressor(x)
        classification_output = self.classifier(x)

        return regression_output, classification_output


def create_model(config: dict) -> nn.Module:
    """
    설정에 따라 모델 생성

    Parameters
    ----------
    config : dict
        모델 설정
        - model_type: 'regression', 'classification', 'ensemble'
        - input_size: 입력 특징 차원
        - hidden_size: 은닉층 크기
        - num_layers: LSTM 레이어 수
        - num_classes: 클래스 수 (분류 모델용)

    Returns
    -------
    nn.Module
        생성된 모델
    """
    model_type = config.get('model_type', 'regression')
    input_size = config['input_size']
    hidden_size = config.get('hidden_size', 128)
    num_layers = config.get('num_layers', 2)

    if model_type == 'regression':
        return DynamicBindingModel(
            input_size=input_size,
            hidden_size=hidden_size,
            num_layers=num_layers
        )
    elif model_type == 'classification':
        num_classes = config.get('num_classes', 3)
        return BindingModeClassifier(
            input_size=input_size,
            num_classes=num_classes,
            hidden_size=hidden_size,
            num_layers=num_layers
        )
    elif model_type == 'ensemble':
        num_classes = config.get('num_classes', 3)
        return EnsembleBindingModel(
            input_size=input_size,
            hidden_size=hidden_size,
            num_classes=num_classes
        )
    else:
        raise ValueError(f"Unknown model type: {model_type}")
