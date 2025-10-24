"""
Binding Mode Prediction Interface

학습된 모델을 사용한 동적 결합 모드 예측 인터페이스
"""

import torch
import numpy as np
import pandas as pd
from typing import Dict, List, Tuple, Optional
import json
import os


class BindingPredictor:
    """
    동적 결합 모드 예측기
    """

    def __init__(self,
                 model: torch.nn.Module,
                 device: str = 'cpu',
                 scaler: Optional[object] = None):
        """
        Parameters
        ----------
        model : torch.nn.Module
            학습된 모델
        device : str
            'cpu' 또는 'cuda'
        scaler : object, optional
            데이터 정규화용 스케일러
        """
        self.model = model.to(device)
        self.model.eval()
        self.device = device
        self.scaler = scaler

    def predict_next_frame(self, sequence: np.ndarray) -> np.ndarray:
        """
        다음 프레임 예측

        Parameters
        ----------
        sequence : np.ndarray
            입력 시퀀스 (sequence_length, n_features)

        Returns
        -------
        np.ndarray
            다음 프레임 예측 (n_features,)
        """
        # 차원 추가: (1, sequence_length, n_features)
        if len(sequence.shape) == 2:
            sequence = np.expand_dims(sequence, axis=0)

        # 정규화
        if self.scaler is not None:
            original_shape = sequence.shape
            sequence_2d = sequence.reshape(-1, sequence.shape[-1])
            sequence_2d = self.scaler.transform(sequence_2d)
            sequence = sequence_2d.reshape(original_shape)

        # 텐서 변환
        x = torch.FloatTensor(sequence).to(self.device)

        # 예측
        with torch.no_grad():
            prediction = self.model(x)

        # NumPy 변환
        prediction = prediction.cpu().numpy()[0]

        # 역정규화
        if self.scaler is not None:
            prediction = self.scaler.inverse_transform(prediction.reshape(1, -1))[0]

        return prediction

    def predict_trajectory(self,
                          initial_sequence: np.ndarray,
                          n_steps: int = 50) -> np.ndarray:
        """
        미래 트라젝토리 예측 (자동회귀)

        Parameters
        ----------
        initial_sequence : np.ndarray
            초기 시퀀스 (sequence_length, n_features)
        n_steps : int
            예측할 시점 수

        Returns
        -------
        np.ndarray
            예측된 트라젝토리 (n_steps, n_features)
        """
        predictions = []
        current_sequence = initial_sequence.copy()

        for _ in range(n_steps):
            # 다음 프레임 예측
            next_frame = self.predict_next_frame(current_sequence)
            predictions.append(next_frame)

            # 시퀀스 업데이트
            current_sequence = np.vstack([current_sequence[1:], next_frame])

        return np.array(predictions)

    def analyze_binding_stability(self, trajectory: np.ndarray) -> Dict[str, float]:
        """
        결합 안정성 분석

        Parameters
        ----------
        trajectory : np.ndarray
            트라젝토리 데이터 (n_frames, n_features)

        Returns
        -------
        Dict[str, float]
            안정성 메트릭
        """
        # 거리 특징 추출 (feature name에 'distance'가 포함된 것들)
        # 여기서는 간단히 첫 몇 개 특징을 거리로 가정
        if trajectory.shape[1] > 0:
            distances = trajectory[:, :3]  # 처음 3개 특징
            mean_distance = np.mean(distances)
            std_distance = np.std(distances)
            max_distance = np.max(distances)
            min_distance = np.min(distances)
        else:
            mean_distance = std_distance = max_distance = min_distance = 0

        # 변동성 계산
        if len(trajectory) > 1:
            changes = np.diff(trajectory, axis=0)
            volatility = np.mean(np.std(changes, axis=0))
        else:
            volatility = 0

        # 안정성 점수 (낮은 변동성 = 높은 안정성)
        stability_score = 1.0 / (1.0 + volatility)

        return {
            'mean_distance': float(mean_distance),
            'std_distance': float(std_distance),
            'max_distance': float(max_distance),
            'min_distance': float(min_distance),
            'volatility': float(volatility),
            'stability_score': float(stability_score)
        }

    def classify_binding_mode(self, trajectory: np.ndarray) -> str:
        """
        결합 모드 분류

        Parameters
        ----------
        trajectory : np.ndarray
            트라젝토리 데이터

        Returns
        -------
        str
            결합 모드 유형
        """
        metrics = self.analyze_binding_stability(trajectory)

        # 규칙 기반 분류
        if metrics['stability_score'] > 0.8:
            return 'stable'
        elif metrics['stability_score'] > 0.5:
            return 'moderate'
        else:
            return 'unstable'

    def predict_with_confidence(self,
                               sequence: np.ndarray,
                               n_predictions: int = 10,
                               n_steps: int = 20) -> Dict:
        """
        신뢰구간과 함께 예측

        몬테카를로 드롭아웃을 사용하여 예측 불확실성 추정

        Parameters
        ----------
        sequence : np.ndarray
            입력 시퀀스
        n_predictions : int
            앙상블 예측 횟수
        n_steps : int
            예측 시점 수

        Returns
        -------
        Dict
            예측 결과 및 신뢰구간
        """
        # 드롭아웃 활성화 (학습 모드)
        self.model.train()

        all_predictions = []

        for _ in range(n_predictions):
            trajectory = self.predict_trajectory(sequence, n_steps)
            all_predictions.append(trajectory)

        # 평가 모드로 복원
        self.model.eval()

        # 통계 계산
        all_predictions = np.array(all_predictions)  # (n_predictions, n_steps, n_features)

        mean_prediction = np.mean(all_predictions, axis=0)
        std_prediction = np.std(all_predictions, axis=0)

        # 95% 신뢰구간
        lower_bound = mean_prediction - 1.96 * std_prediction
        upper_bound = mean_prediction + 1.96 * std_prediction

        return {
            'mean': mean_prediction,
            'std': std_prediction,
            'lower_bound': lower_bound,
            'upper_bound': upper_bound,
            'all_predictions': all_predictions
        }


class BatchPredictor:
    """
    배치 예측을 위한 클래스
    """

    def __init__(self, predictor: BindingPredictor):
        """
        Parameters
        ----------
        predictor : BindingPredictor
            예측기 인스턴스
        """
        self.predictor = predictor

    def predict_multiple_trajectories(self,
                                     sequences: List[np.ndarray],
                                     n_steps: int = 50) -> List[np.ndarray]:
        """
        여러 시퀀스에 대한 트라젝토리 예측

        Parameters
        ----------
        sequences : List[np.ndarray]
            입력 시퀀스 리스트
        n_steps : int
            예측 시점 수

        Returns
        -------
        List[np.ndarray]
            예측된 트라젝토리 리스트
        """
        predictions = []
        for seq in sequences:
            pred = self.predictor.predict_trajectory(seq, n_steps)
            predictions.append(pred)
        return predictions

    def analyze_binding_modes(self,
                             trajectories: List[np.ndarray]) -> pd.DataFrame:
        """
        여러 트라젝토리의 결합 모드 분석

        Parameters
        ----------
        trajectories : List[np.ndarray]
            트라젝토리 리스트

        Returns
        -------
        pd.DataFrame
            분석 결과
        """
        results = []

        for i, traj in enumerate(trajectories):
            stability = self.predictor.analyze_binding_stability(traj)
            binding_mode = self.predictor.classify_binding_mode(traj)

            result = {
                'trajectory_id': i,
                'binding_mode': binding_mode,
                **stability
            }
            results.append(result)

        return pd.DataFrame(results)


def load_predictor(model_path: str,
                  model_class: torch.nn.Module,
                  model_config: Dict,
                  device: str = 'cpu') -> BindingPredictor:
    """
    저장된 모델에서 예측기 로드

    Parameters
    ----------
    model_path : str
        모델 체크포인트 경로
    model_class : torch.nn.Module
        모델 클래스
    model_config : Dict
        모델 설정
    device : str
        디바이스

    Returns
    -------
    BindingPredictor
        예측기 인스턴스
    """
    # 모델 생성
    model = model_class(**model_config)

    # 체크포인트 로드
    checkpoint = torch.load(model_path, map_location=device)
    model.load_state_dict(checkpoint['model_state_dict'])

    # 예측기 생성
    predictor = BindingPredictor(model, device=device)

    return predictor


def save_predictions(predictions: Dict,
                    output_path: str,
                    format: str = 'json'):
    """
    예측 결과 저장

    Parameters
    ----------
    predictions : Dict
        예측 결과
    output_path : str
        출력 파일 경로
    format : str
        'json' 또는 'npz'
    """
    os.makedirs(os.path.dirname(output_path), exist_ok=True)

    if format == 'json':
        # NumPy 배열을 리스트로 변환
        json_data = {}
        for key, value in predictions.items():
            if isinstance(value, np.ndarray):
                json_data[key] = value.tolist()
            else:
                json_data[key] = value

        with open(output_path, 'w') as f:
            json.dump(json_data, f, indent=2)

    elif format == 'npz':
        np.savez(output_path, **predictions)

    print(f"Predictions saved to {output_path}")


def visualize_prediction(trajectory: np.ndarray,
                        feature_names: Optional[List[str]] = None,
                        save_path: Optional[str] = None):
    """
    예측 결과 시각화 (matplotlib 필요)

    Parameters
    ----------
    trajectory : np.ndarray
        트라젝토리 데이터
    feature_names : List[str], optional
        특징 이름 리스트
    save_path : str, optional
        저장 경로
    """
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not available for visualization")
        return

    n_features = trajectory.shape[1]
    if feature_names is None:
        feature_names = [f'Feature_{i}' for i in range(n_features)]

    # 주요 특징만 표시 (최대 6개)
    n_plots = min(6, n_features)
    fig, axes = plt.subplots(n_plots, 1, figsize=(12, 2*n_plots))

    if n_plots == 1:
        axes = [axes]

    for i in range(n_plots):
        axes[i].plot(trajectory[:, i], linewidth=2)
        axes[i].set_ylabel(feature_names[i])
        axes[i].grid(True, alpha=0.3)

    axes[-1].set_xlabel('Frame')
    plt.tight_layout()

    if save_path:
        plt.savefig(save_path, dpi=300, bbox_inches='tight')
        print(f"Visualization saved to {save_path}")
    else:
        plt.show()

    plt.close()
