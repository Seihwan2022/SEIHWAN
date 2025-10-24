"""
Model Training Pipeline

동적 결합 모드 예측 모델 학습 파이프라인
"""

import torch
import torch.nn as nn
import torch.optim as optim
from torch.utils.data import Dataset, DataLoader, random_split
import numpy as np
import pandas as pd
from typing import Dict, List, Tuple, Optional
import os
import json
from datetime import datetime


class BindingSequenceDataset(Dataset):
    """
    결합 시퀀스 데이터셋 클래스
    """

    def __init__(self, X: np.ndarray, y: np.ndarray, labels: Optional[np.ndarray] = None):
        """
        Parameters
        ----------
        X : np.ndarray
            입력 시퀀스 (N_samples, sequence_length, N_features)
        y : np.ndarray
            타겟 (N_samples, N_features)
        labels : np.ndarray, optional
            분류 레이블 (N_samples,)
        """
        self.X = torch.FloatTensor(X)
        self.y = torch.FloatTensor(y)
        self.labels = torch.LongTensor(labels) if labels is not None else None

    def __len__(self) -> int:
        return len(self.X)

    def __getitem__(self, idx: int) -> Tuple:
        if self.labels is not None:
            return self.X[idx], self.y[idx], self.labels[idx]
        return self.X[idx], self.y[idx]


class ModelTrainer:
    """
    모델 학습 및 평가 클래스
    """

    def __init__(self,
                 model: nn.Module,
                 device: str = 'cpu',
                 learning_rate: float = 0.001,
                 weight_decay: float = 1e-5):
        """
        Parameters
        ----------
        model : nn.Module
            학습할 모델
        device : str
            'cpu' 또는 'cuda'
        learning_rate : float
            학습률
        weight_decay : float
            가중치 감쇠 (L2 정규화)
        """
        self.model = model.to(device)
        self.device = device
        self.optimizer = optim.Adam(
            model.parameters(),
            lr=learning_rate,
            weight_decay=weight_decay
        )
        self.scheduler = optim.lr_scheduler.ReduceLROnPlateau(
            self.optimizer,
            mode='min',
            factor=0.5,
            patience=10,
            verbose=True
        )

        self.train_losses = []
        self.val_losses = []
        self.best_val_loss = float('inf')

    def train_epoch(self, train_loader: DataLoader, model_type: str = 'regression') -> float:
        """
        1 에포크 학습

        Parameters
        ----------
        train_loader : DataLoader
            학습 데이터 로더
        model_type : str
            'regression', 'classification', 'ensemble'

        Returns
        -------
        float
            평균 학습 손실
        """
        self.model.train()
        total_loss = 0.0
        n_batches = 0

        for batch in train_loader:
            if model_type == 'ensemble':
                X, y, labels = batch
                X, y, labels = X.to(self.device), y.to(self.device), labels.to(self.device)

                self.optimizer.zero_grad()

                # 순전파
                reg_output, cls_output = self.model(X)

                # 손실 계산
                reg_loss = nn.MSELoss()(reg_output, y)
                cls_loss = nn.CrossEntropyLoss()(cls_output, labels)
                loss = reg_loss + 0.5 * cls_loss  # 가중 결합
            elif model_type == 'classification':
                X, _, labels = batch
                X, labels = X.to(self.device), labels.to(self.device)

                self.optimizer.zero_grad()
                output = self.model(X)
                loss = nn.CrossEntropyLoss()(output, labels)
            else:  # regression
                X, y = batch
                X, y = X.to(self.device), y.to(self.device)

                self.optimizer.zero_grad()
                output = self.model(X)
                loss = nn.MSELoss()(output, y)

            # 역전파 및 최적화
            loss.backward()
            torch.nn.utils.clip_grad_norm_(self.model.parameters(), max_norm=1.0)
            self.optimizer.step()

            total_loss += loss.item()
            n_batches += 1

        return total_loss / n_batches

    def validate(self, val_loader: DataLoader, model_type: str = 'regression') -> Dict[str, float]:
        """
        검증 수행

        Returns
        -------
        Dict[str, float]
            검증 메트릭
        """
        self.model.eval()
        total_loss = 0.0
        n_batches = 0

        all_predictions = []
        all_targets = []

        with torch.no_grad():
            for batch in val_loader:
                if model_type == 'ensemble':
                    X, y, labels = batch
                    X, y, labels = X.to(self.device), y.to(self.device), labels.to(self.device)

                    reg_output, cls_output = self.model(X)

                    reg_loss = nn.MSELoss()(reg_output, y)
                    cls_loss = nn.CrossEntropyLoss()(cls_output, labels)
                    loss = reg_loss + 0.5 * cls_loss

                    all_predictions.append(reg_output.cpu().numpy())
                    all_targets.append(y.cpu().numpy())

                elif model_type == 'classification':
                    X, _, labels = batch
                    X, labels = X.to(self.device), labels.to(self.device)

                    output = self.model(X)
                    loss = nn.CrossEntropyLoss()(output, labels)

                    predictions = torch.argmax(output, dim=1)
                    all_predictions.append(predictions.cpu().numpy())
                    all_targets.append(labels.cpu().numpy())

                else:  # regression
                    X, y = batch
                    X, y = X.to(self.device), y.to(self.device)

                    output = self.model(X)
                    loss = nn.MSELoss()(output, y)

                    all_predictions.append(output.cpu().numpy())
                    all_targets.append(y.cpu().numpy())

                total_loss += loss.item()
                n_batches += 1

        avg_loss = total_loss / n_batches

        # 메트릭 계산
        metrics = {'loss': avg_loss}

        if model_type == 'regression' or model_type == 'ensemble':
            all_predictions = np.concatenate(all_predictions, axis=0)
            all_targets = np.concatenate(all_targets, axis=0)

            # MAE, RMSE 계산
            mae = np.mean(np.abs(all_predictions - all_targets))
            rmse = np.sqrt(np.mean((all_predictions - all_targets) ** 2))

            metrics['mae'] = mae
            metrics['rmse'] = rmse

        elif model_type == 'classification':
            all_predictions = np.concatenate(all_predictions, axis=0)
            all_targets = np.concatenate(all_targets, axis=0)

            # 정확도 계산
            accuracy = np.mean(all_predictions == all_targets)
            metrics['accuracy'] = accuracy

        return metrics

    def train(self,
              train_loader: DataLoader,
              val_loader: DataLoader,
              epochs: int = 100,
              model_type: str = 'regression',
              save_dir: str = 'models',
              early_stopping_patience: int = 20) -> Dict:
        """
        전체 학습 프로세스

        Parameters
        ----------
        train_loader : DataLoader
            학습 데이터 로더
        val_loader : DataLoader
            검증 데이터 로더
        epochs : int
            학습 에포크 수
        model_type : str
            모델 타입
        save_dir : str
            모델 저장 디렉토리
        early_stopping_patience : int
            조기 종료 인내심

        Returns
        -------
        Dict
            학습 히스토리
        """
        os.makedirs(save_dir, exist_ok=True)

        best_epoch = 0
        patience_counter = 0

        print(f"Starting training for {epochs} epochs...")
        print(f"Device: {self.device}")
        print(f"Model type: {model_type}")
        print("-" * 50)

        for epoch in range(epochs):
            # 학습
            train_loss = self.train_epoch(train_loader, model_type)
            self.train_losses.append(train_loss)

            # 검증
            val_metrics = self.validate(val_loader, model_type)
            val_loss = val_metrics['loss']
            self.val_losses.append(val_loss)

            # 학습률 스케줄러 업데이트
            self.scheduler.step(val_loss)

            # 진행상황 출력
            if (epoch + 1) % 5 == 0:
                print(f"Epoch [{epoch+1}/{epochs}]")
                print(f"  Train Loss: {train_loss:.6f}")
                print(f"  Val Loss: {val_loss:.6f}")
                if 'mae' in val_metrics:
                    print(f"  Val MAE: {val_metrics['mae']:.6f}")
                    print(f"  Val RMSE: {val_metrics['rmse']:.6f}")
                if 'accuracy' in val_metrics:
                    print(f"  Val Accuracy: {val_metrics['accuracy']:.4f}")
                print()

            # 최고 모델 저장
            if val_loss < self.best_val_loss:
                self.best_val_loss = val_loss
                best_epoch = epoch
                patience_counter = 0

                # 모델 저장
                model_path = os.path.join(save_dir, 'best_model.pth')
                torch.save({
                    'epoch': epoch,
                    'model_state_dict': self.model.state_dict(),
                    'optimizer_state_dict': self.optimizer.state_dict(),
                    'train_loss': train_loss,
                    'val_loss': val_loss,
                    'val_metrics': val_metrics
                }, model_path)

                print(f"✓ Best model saved at epoch {epoch+1}")
            else:
                patience_counter += 1

            # 조기 종료
            if patience_counter >= early_stopping_patience:
                print(f"\nEarly stopping triggered at epoch {epoch+1}")
                print(f"Best model was at epoch {best_epoch+1}")
                break

        # 최종 모델 저장
        final_model_path = os.path.join(save_dir, 'final_model.pth')
        torch.save({
            'epoch': epochs,
            'model_state_dict': self.model.state_dict(),
            'optimizer_state_dict': self.optimizer.state_dict(),
            'train_losses': self.train_losses,
            'val_losses': self.val_losses
        }, final_model_path)

        # 학습 히스토리 저장
        history = {
            'train_losses': self.train_losses,
            'val_losses': self.val_losses,
            'best_epoch': best_epoch,
            'best_val_loss': self.best_val_loss
        }

        history_path = os.path.join(save_dir, 'training_history.json')
        with open(history_path, 'w') as f:
            json.dump(history, f, indent=2)

        print("\n" + "=" * 50)
        print("Training completed!")
        print(f"Best validation loss: {self.best_val_loss:.6f} at epoch {best_epoch+1}")
        print("=" * 50)

        return history

    def load_checkpoint(self, checkpoint_path: str):
        """
        체크포인트에서 모델 로드

        Parameters
        ----------
        checkpoint_path : str
            체크포인트 파일 경로
        """
        checkpoint = torch.load(checkpoint_path, map_location=self.device)
        self.model.load_state_dict(checkpoint['model_state_dict'])
        self.optimizer.load_state_dict(checkpoint['optimizer_state_dict'])
        print(f"Model loaded from {checkpoint_path}")


def prepare_data_loaders(X: np.ndarray,
                         y: np.ndarray,
                         labels: Optional[np.ndarray] = None,
                         batch_size: int = 32,
                         val_split: float = 0.2,
                         shuffle: bool = True) -> Tuple[DataLoader, DataLoader]:
    """
    데이터 로더 준비

    Parameters
    ----------
    X : np.ndarray
        입력 시퀀스
    y : np.ndarray
        타겟
    labels : np.ndarray, optional
        분류 레이블
    batch_size : int
        배치 크기
    val_split : float
        검증 데이터 비율
    shuffle : bool
        셔플 여부

    Returns
    -------
    Tuple[DataLoader, DataLoader]
        (학습 로더, 검증 로더)
    """
    dataset = BindingSequenceDataset(X, y, labels)

    # 학습/검증 분할
    val_size = int(len(dataset) * val_split)
    train_size = len(dataset) - val_size
    train_dataset, val_dataset = random_split(dataset, [train_size, val_size])

    # 데이터 로더 생성
    train_loader = DataLoader(
        train_dataset,
        batch_size=batch_size,
        shuffle=shuffle,
        num_workers=0
    )

    val_loader = DataLoader(
        val_dataset,
        batch_size=batch_size,
        shuffle=False,
        num_workers=0
    )

    return train_loader, val_loader
