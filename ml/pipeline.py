"""
End-to-End Pipeline for Dynamic Binding Mode Prediction

전체 학습 및 예측 파이프라인
"""

import os
import torch
import numpy as np
import pandas as pd
from typing import Dict, Optional, Tuple
from sklearn.preprocessing import StandardScaler
import json
import pickle

from .md_processor import MDTrajectoryProcessor
from .dynamic_binding_model import DynamicBindingModel, create_model
from .training import ModelTrainer, prepare_data_loaders
from .prediction import BindingPredictor


class DynamicBindingPipeline:
    """
    동적 결합 모드 예측 전체 파이프라인
    """

    def __init__(self,
                 sequence_length: int = 10,
                 prediction_horizon: int = 1,
                 cutoff_distance: float = 5.0,
                 device: str = None):
        """
        Parameters
        ----------
        sequence_length : int
            입력 시퀀스 길이
        prediction_horizon : int
            예측 시점
        cutoff_distance : float
            결합 부위 판단 거리
        device : str, optional
            'cpu' 또는 'cuda'
        """
        self.sequence_length = sequence_length
        self.prediction_horizon = prediction_horizon
        self.cutoff_distance = cutoff_distance

        # 디바이스 설정
        if device is None:
            self.device = 'cuda' if torch.cuda.is_available() else 'cpu'
        else:
            self.device = device

        # 모듈 초기화
        self.processor = MDTrajectoryProcessor(cutoff_distance=cutoff_distance)
        self.scaler = StandardScaler()
        self.model = None
        self.trainer = None
        self.predictor = None

        print(f"Pipeline initialized on device: {self.device}")

    def process_trajectory_data(self,
                               pdb_file: str,
                               ligand_resname: str,
                               n_frames: int = 100) -> pd.DataFrame:
        """
        PDB 파일에서 합성 트라젝토리 생성

        Parameters
        ----------
        pdb_file : str
            PDB 파일 경로
        ligand_resname : str
            리간드 이름
        n_frames : int
            생성할 프레임 수

        Returns
        -------
        pd.DataFrame
            트라젝토리 데이터
        """
        print(f"Processing trajectory from {pdb_file}...")

        # 합성 트라젝토리 생성
        df = self.processor.simulate_trajectory_from_pdb(
            pdb_file,
            ligand_resname,
            n_frames=n_frames
        )

        # 시계열 특징 추가
        df = self.processor.compute_temporal_features(df)

        print(f"Generated {len(df)} frames with {len(df.columns)} features")

        return df

    def prepare_training_data(self, df: pd.DataFrame) -> Tuple[np.ndarray, np.ndarray]:
        """
        학습용 데이터 준비

        Parameters
        ----------
        df : pd.DataFrame
            트라젝토리 데이터

        Returns
        -------
        Tuple[np.ndarray, np.ndarray]
            (입력 시퀀스, 타겟)
        """
        print("Preparing training data...")

        # 시퀀스 생성
        X, y = self.processor.prepare_sequences(
            df,
            sequence_length=self.sequence_length,
            prediction_horizon=self.prediction_horizon
        )

        # 정규화
        original_shape_X = X.shape
        original_shape_y = y.shape

        X_2d = X.reshape(-1, X.shape[-1])
        y_2d = y.reshape(-1, y.shape[-1])

        # 스케일러 학습 (전체 데이터에 대해)
        all_data = np.vstack([X_2d, y_2d])
        self.scaler.fit(all_data)

        # 변환
        X_2d_scaled = self.scaler.transform(X_2d)
        y_2d_scaled = self.scaler.transform(y_2d)

        X = X_2d_scaled.reshape(original_shape_X)
        y = y_2d_scaled.reshape(original_shape_y)

        print(f"Training data shape: X={X.shape}, y={y.shape}")

        return X, y

    def build_model(self, input_size: int, **kwargs) -> DynamicBindingModel:
        """
        모델 생성

        Parameters
        ----------
        input_size : int
            입력 특징 차원
        **kwargs
            모델 하이퍼파라미터

        Returns
        -------
        DynamicBindingModel
            생성된 모델
        """
        config = {
            'model_type': 'regression',
            'input_size': input_size,
            'hidden_size': kwargs.get('hidden_size', 128),
            'num_layers': kwargs.get('num_layers', 2),
            'dropout': kwargs.get('dropout', 0.2),
            'use_attention': kwargs.get('use_attention', True)
        }

        self.model = create_model(config)
        print(f"Model created with {sum(p.numel() for p in self.model.parameters())} parameters")

        return self.model

    def train(self,
             X: np.ndarray,
             y: np.ndarray,
             epochs: int = 100,
             batch_size: int = 32,
             learning_rate: float = 0.001,
             save_dir: str = 'models') -> Dict:
        """
        모델 학습

        Parameters
        ----------
        X : np.ndarray
            입력 시퀀스
        y : np.ndarray
            타겟
        epochs : int
            에포크 수
        batch_size : int
            배치 크기
        learning_rate : float
            학습률
        save_dir : str
            모델 저장 디렉토리

        Returns
        -------
        Dict
            학습 히스토리
        """
        # 데이터 로더 준비
        train_loader, val_loader = prepare_data_loaders(
            X, y,
            batch_size=batch_size,
            val_split=0.2,
            shuffle=True
        )

        # 트레이너 생성
        self.trainer = ModelTrainer(
            model=self.model,
            device=self.device,
            learning_rate=learning_rate
        )

        # 학습
        history = self.trainer.train(
            train_loader=train_loader,
            val_loader=val_loader,
            epochs=epochs,
            model_type='regression',
            save_dir=save_dir,
            early_stopping_patience=20
        )

        return history

    def create_predictor(self, model_path: Optional[str] = None) -> BindingPredictor:
        """
        예측기 생성

        Parameters
        ----------
        model_path : str, optional
            모델 체크포인트 경로

        Returns
        -------
        BindingPredictor
            예측기 인스턴스
        """
        if model_path:
            checkpoint = torch.load(model_path, map_location=self.device)
            self.model.load_state_dict(checkpoint['model_state_dict'])
            print(f"Model loaded from {model_path}")

        self.predictor = BindingPredictor(
            model=self.model,
            device=self.device,
            scaler=self.scaler
        )

        return self.predictor

    def predict_future(self,
                      initial_sequence: np.ndarray,
                      n_steps: int = 50) -> Dict:
        """
        미래 트라젝토리 예측

        Parameters
        ----------
        initial_sequence : np.ndarray
            초기 시퀀스
        n_steps : int
            예측 시점 수

        Returns
        -------
        Dict
            예측 결과
        """
        if self.predictor is None:
            raise ValueError("Predictor not initialized. Call create_predictor() first.")

        # 예측
        trajectory = self.predictor.predict_trajectory(initial_sequence, n_steps)

        # 안정성 분석
        stability = self.predictor.analyze_binding_stability(trajectory)

        # 결합 모드 분류
        binding_mode = self.predictor.classify_binding_mode(trajectory)

        return {
            'trajectory': trajectory,
            'stability': stability,
            'binding_mode': binding_mode
        }

    def save_pipeline(self, save_dir: str):
        """
        파이프라인 전체 저장

        Parameters
        ----------
        save_dir : str
            저장 디렉토리
        """
        os.makedirs(save_dir, exist_ok=True)

        # 모델 저장
        model_path = os.path.join(save_dir, 'model.pth')
        torch.save({
            'model_state_dict': self.model.state_dict(),
            'input_size': self.model.input_size,
            'hidden_size': self.model.hidden_size,
            'num_layers': self.model.num_layers
        }, model_path)

        # 스케일러 저장
        scaler_path = os.path.join(save_dir, 'scaler.pkl')
        with open(scaler_path, 'wb') as f:
            pickle.dump(self.scaler, f)

        # 설정 저장
        config = {
            'sequence_length': self.sequence_length,
            'prediction_horizon': self.prediction_horizon,
            'cutoff_distance': self.cutoff_distance,
            'device': self.device
        }
        config_path = os.path.join(save_dir, 'config.json')
        with open(config_path, 'w') as f:
            json.dump(config, f, indent=2)

        print(f"Pipeline saved to {save_dir}")

    @classmethod
    def load_pipeline(cls, save_dir: str) -> 'DynamicBindingPipeline':
        """
        저장된 파이프라인 로드

        Parameters
        ----------
        save_dir : str
            저장 디렉토리

        Returns
        -------
        DynamicBindingPipeline
            로드된 파이프라인
        """
        # 설정 로드
        config_path = os.path.join(save_dir, 'config.json')
        with open(config_path, 'r') as f:
            config = json.load(f)

        # 파이프라인 생성
        pipeline = cls(
            sequence_length=config['sequence_length'],
            prediction_horizon=config['prediction_horizon'],
            cutoff_distance=config['cutoff_distance'],
            device=config['device']
        )

        # 모델 로드
        model_path = os.path.join(save_dir, 'model.pth')
        checkpoint = torch.load(model_path, map_location=pipeline.device)

        # 모델 생성 및 가중치 로드
        pipeline.build_model(
            input_size=checkpoint['input_size'],
            hidden_size=checkpoint['hidden_size'],
            num_layers=checkpoint['num_layers']
        )
        pipeline.model.load_state_dict(checkpoint['model_state_dict'])

        # 스케일러 로드
        scaler_path = os.path.join(save_dir, 'scaler.pkl')
        with open(scaler_path, 'rb') as f:
            pipeline.scaler = pickle.load(f)

        # 예측기 생성
        pipeline.create_predictor()

        print(f"Pipeline loaded from {save_dir}")

        return pipeline


def run_full_pipeline(pdb_file: str,
                     ligand_resname: str,
                     n_frames: int = 200,
                     epochs: int = 100,
                     save_dir: str = 'models') -> DynamicBindingPipeline:
    """
    전체 파이프라인 실행

    Parameters
    ----------
    pdb_file : str
        PDB 파일 경로
    ligand_resname : str
        리간드 이름
    n_frames : int
        생성할 트라젝토리 프레임 수
    epochs : int
        학습 에포크
    save_dir : str
        모델 저장 디렉토리

    Returns
    -------
    DynamicBindingPipeline
        학습된 파이프라인
    """
    print("=" * 60)
    print("Dynamic Binding Mode Prediction Pipeline")
    print("=" * 60)

    # 파이프라인 생성
    pipeline = DynamicBindingPipeline()

    # 1. 데이터 생성
    df = pipeline.process_trajectory_data(pdb_file, ligand_resname, n_frames)

    # 2. 학습 데이터 준비
    X, y = pipeline.prepare_training_data(df)

    # 3. 모델 생성
    input_size = X.shape[-1]
    pipeline.build_model(input_size)

    # 4. 모델 학습
    history = pipeline.train(X, y, epochs=epochs, save_dir=save_dir)

    # 5. 예측기 생성
    best_model_path = os.path.join(save_dir, 'best_model.pth')
    pipeline.create_predictor(best_model_path)

    # 6. 파이프라인 저장
    pipeline.save_pipeline(save_dir)

    print("\n" + "=" * 60)
    print("Pipeline execution completed!")
    print("=" * 60)

    return pipeline
