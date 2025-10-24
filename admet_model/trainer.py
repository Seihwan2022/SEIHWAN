"""
ADMET Model Trainer
ADMET 모델 훈련 모듈
"""

import torch
import torch.optim as optim
from torch.utils.data import DataLoader
from typing import Dict, List, Optional, Tuple
import numpy as np
from pathlib import Path
import json
from tqdm import tqdm

from .model import ADMETMultitaskModel, ADMETLoss
from .dataset import ADMETDataset, collate_fn


class ADMETTrainer:
    """ADMET 모델 훈련기"""

    def __init__(
        self,
        model: ADMETMultitaskModel,
        train_loader: DataLoader,
        val_loader: Optional[DataLoader] = None,
        learning_rate: float = 0.001,
        weight_decay: float = 0.0001,
        device: str = 'cpu',
        task_weights: Optional[Dict[str, float]] = None
    ):
        """
        Args:
            model: ADMET 모델
            train_loader: 훈련 데이터 로더
            val_loader: 검증 데이터 로더
            learning_rate: 학습률
            weight_decay: 가중치 감쇠
            device: 디바이스
            task_weights: 태스크별 손실 가중치
        """
        self.model = model
        self.train_loader = train_loader
        self.val_loader = val_loader

        self.device = torch.device(device)
        self.model = self.model.to(self.device)

        # 옵티마이저
        self.optimizer = optim.Adam(
            self.model.parameters(),
            lr=learning_rate,
            weight_decay=weight_decay
        )

        # 손실 함수
        self.criterion = ADMETLoss(task_weights=task_weights)

        # 학습 기록
        self.history = {
            'train_loss': [],
            'val_loss': [],
            'train_task_losses': {},
            'val_task_losses': {}
        }

        # 최고 성능 기록
        self.best_val_loss = float('inf')
        self.best_epoch = 0

    def train_epoch(self) -> Tuple[float, Dict[str, float]]:
        """한 에폭 훈련"""
        self.model.train()
        total_loss = 0.0
        task_losses = {task: [] for task in self.model.task_names}
        n_batches = 0

        pbar = tqdm(self.train_loader, desc='Training')

        for batch in pbar:
            features = batch['features'].to(self.device)
            labels = {
                task: batch['labels'][task].to(self.device)
                for task in batch['labels'].keys()
            }

            # 순전파
            predictions = self.model(features)

            # 손실 계산
            loss, batch_task_losses = self.criterion(predictions, labels)

            # 역전파
            self.optimizer.zero_grad()
            loss.backward()
            self.optimizer.step()

            # 기록
            total_loss += loss.item()
            for task, task_loss in batch_task_losses.items():
                task_losses[task].append(task_loss)

            n_batches += 1

            # 진행 상황 업데이트
            pbar.set_postfix({'loss': loss.item()})

        # 평균 계산
        avg_loss = total_loss / n_batches
        avg_task_losses = {
            task: np.mean(losses) if losses else 0.0
            for task, losses in task_losses.items()
        }

        return avg_loss, avg_task_losses

    def validate(self) -> Tuple[float, Dict[str, float]]:
        """검증"""
        if self.val_loader is None:
            return 0.0, {}

        self.model.eval()
        total_loss = 0.0
        task_losses = {task: [] for task in self.model.task_names}
        n_batches = 0

        with torch.no_grad():
            for batch in tqdm(self.val_loader, desc='Validation'):
                features = batch['features'].to(self.device)
                labels = {
                    task: batch['labels'][task].to(self.device)
                    for task in batch['labels'].keys()
                }

                # 순전파
                predictions = self.model(features)

                # 손실 계산
                loss, batch_task_losses = self.criterion(predictions, labels)

                # 기록
                total_loss += loss.item()
                for task, task_loss in batch_task_losses.items():
                    task_losses[task].append(task_loss)

                n_batches += 1

        # 평균 계산
        avg_loss = total_loss / n_batches
        avg_task_losses = {
            task: np.mean(losses) if losses else 0.0
            for task, losses in task_losses.items()
        }

        return avg_loss, avg_task_losses

    def train(
        self,
        num_epochs: int,
        save_dir: str = './checkpoints',
        save_best_only: bool = True,
        early_stopping_patience: Optional[int] = None
    ):
        """
        모델 훈련

        Args:
            num_epochs: 에폭 수
            save_dir: 체크포인트 저장 디렉토리
            save_best_only: 최고 성능 모델만 저장
            early_stopping_patience: 조기 종료 인내값
        """
        save_path = Path(save_dir)
        save_path.mkdir(parents=True, exist_ok=True)

        patience_counter = 0

        print(f"\n{'=' * 60}")
        print(f"훈련 시작: {num_epochs} 에폭")
        print(f"모델 파라미터 수: {self.model.get_trainable_parameters():,}")
        print(f"{'=' * 60}\n")

        for epoch in range(1, num_epochs + 1):
            print(f"\nEpoch {epoch}/{num_epochs}")
            print("-" * 40)

            # 훈련
            train_loss, train_task_losses = self.train_epoch()
            print(f"Train Loss: {train_loss:.4f}")

            # 검증
            val_loss, val_task_losses = self.validate()
            if self.val_loader:
                print(f"Val Loss: {val_loss:.4f}")

            # 기록 저장
            self.history['train_loss'].append(train_loss)
            self.history['val_loss'].append(val_loss)

            for task in self.model.task_names:
                if task not in self.history['train_task_losses']:
                    self.history['train_task_losses'][task] = []
                    self.history['val_task_losses'][task] = []

                self.history['train_task_losses'][task].append(
                    train_task_losses.get(task, 0.0)
                )
                self.history['val_task_losses'][task].append(
                    val_task_losses.get(task, 0.0)
                )

            # 태스크별 손실 출력
            print("\nTask Losses:")
            for task in self.model.task_names:
                train_t_loss = train_task_losses.get(task, 0.0)
                val_t_loss = val_task_losses.get(task, 0.0)
                print(f"  {task:12s}: Train={train_t_loss:.4f}, Val={val_t_loss:.4f}")

            # 모델 저장
            is_best = val_loss < self.best_val_loss

            if is_best:
                self.best_val_loss = val_loss
                self.best_epoch = epoch
                patience_counter = 0

                if save_best_only:
                    self.save_checkpoint(
                        save_path / 'best_model.pt',
                        epoch,
                        val_loss
                    )
                    print(f"\n최고 성능 모델 저장 완료 (Val Loss: {val_loss:.4f})")
            else:
                patience_counter += 1

            if not save_best_only:
                self.save_checkpoint(
                    save_path / f'model_epoch_{epoch}.pt',
                    epoch,
                    val_loss
                )

            # 조기 종료
            if early_stopping_patience and patience_counter >= early_stopping_patience:
                print(f"\n조기 종료: {early_stopping_patience} 에폭 동안 개선 없음")
                break

        print(f"\n{'=' * 60}")
        print(f"훈련 완료!")
        print(f"최고 성능: Epoch {self.best_epoch}, Val Loss: {self.best_val_loss:.4f}")
        print(f"{'=' * 60}\n")

        # 학습 이력 저장
        self.save_history(save_path / 'training_history.json')

    def save_checkpoint(
        self,
        path: Path,
        epoch: int,
        val_loss: float
    ):
        """체크포인트 저장"""
        checkpoint = {
            'epoch': epoch,
            'model_state_dict': self.model.state_dict(),
            'optimizer_state_dict': self.optimizer.state_dict(),
            'val_loss': val_loss,
            'input_dim': self.model.encoder.encoder[0].in_features,
            'history': self.history
        }
        torch.save(checkpoint, path)

    def save_history(self, path: Path):
        """학습 이력 저장"""
        with open(path, 'w') as f:
            json.dump(self.history, f, indent=2)

    def load_checkpoint(self, path: str):
        """체크포인트 로드"""
        checkpoint = torch.load(path, map_location=self.device)

        self.model.load_state_dict(checkpoint['model_state_dict'])
        self.optimizer.load_state_dict(checkpoint['optimizer_state_dict'])

        if 'history' in checkpoint:
            self.history = checkpoint['history']

        print(f"체크포인트 로드 완료: {path}")
        print(f"Epoch: {checkpoint['epoch']}, Val Loss: {checkpoint['val_loss']:.4f}")


def evaluate_model(
    model: ADMETMultitaskModel,
    test_loader: DataLoader,
    device: str = 'cpu'
) -> Dict:
    """
    모델 평가

    Args:
        model: 평가할 모델
        test_loader: 테스트 데이터 로더
        device: 디바이스

    Returns:
        평가 메트릭 딕셔너리
    """
    model.eval()
    device = torch.device(device)
    model = model.to(device)

    all_predictions = {task: [] for task in model.task_names}
    all_labels = {task: [] for task in model.task_names}

    with torch.no_grad():
        for batch in tqdm(test_loader, desc='Evaluating'):
            features = batch['features'].to(device)
            labels = {
                task: batch['labels'][task].to(device)
                for task in batch['labels'].keys()
            }

            # 예측
            predictions = model.predict_proba(features)

            # 수집
            for task in model.task_names:
                all_predictions[task].append(predictions[task].cpu().numpy())
                all_labels[task].append(labels[task].cpu().numpy())

    # numpy 배열로 변환
    for task in model.task_names:
        all_predictions[task] = np.vstack(all_predictions[task])
        all_labels[task] = np.vstack(all_labels[task])

    # 메트릭 계산
    metrics = {}

    from sklearn.metrics import (
        mean_squared_error, mean_absolute_error, r2_score,
        roc_auc_score, accuracy_score, precision_score, recall_score
    )

    # 회귀 태스크
    for task in ['absorption', 'distribution', 'excretion']:
        if task in all_predictions:
            y_true = all_labels[task]
            y_pred = all_predictions[task]

            task_metrics = {
                'mse': mean_squared_error(y_true, y_pred),
                'mae': mean_absolute_error(y_true, y_pred),
                'rmse': np.sqrt(mean_squared_error(y_true, y_pred)),
                'r2': r2_score(y_true, y_pred)
            }
            metrics[task] = task_metrics

    # 분류 태스크
    for task in ['metabolism', 'toxicity']:
        if task in all_predictions:
            y_true = all_labels[task]
            y_pred_proba = all_predictions[task]
            y_pred = (y_pred_proba > 0.5).astype(int)

            try:
                auc = roc_auc_score(y_true, y_pred_proba, average='macro')
            except:
                auc = 0.0

            task_metrics = {
                'accuracy': accuracy_score(y_true.flatten(), y_pred.flatten()),
                'auc': auc,
            }
            metrics[task] = task_metrics

    return metrics
