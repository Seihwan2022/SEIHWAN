"""
Training Script for Cross-Attention DTI/DTA Model
"""

import torch
import torch.nn as nn
import torch.optim as optim
from torch.utils.tensorboard import SummaryWriter
import numpy as np
from tqdm import tqdm
import os
import argparse
from typing import Dict, Tuple
from scipy.stats import pearsonr, spearmanr

from config.model_config import ModelConfig, TrainingConfig
from models.dti_model import CrossAttentionDTI, create_model
from data.dataset import create_sample_dataset, prepare_dataloaders


class Trainer:
    """
    Trainer for DTI/DTA prediction model
    """

    def __init__(self, model: nn.Module, config: ModelConfig,
                 train_config: TrainingConfig, device: str = 'cuda'):
        self.model = model.to(device)
        self.config = config
        self.train_config = train_config
        self.device = device

        # Loss function
        if train_config.LOSS_FUNCTION == 'MSE':
            self.criterion = nn.MSELoss()
        elif train_config.LOSS_FUNCTION == 'MAE':
            self.criterion = nn.L1Loss()
        elif train_config.LOSS_FUNCTION == 'Huber':
            self.criterion = nn.SmoothL1Loss()
        else:
            self.criterion = nn.MSELoss()

        # Optimizer
        if train_config.OPTIMIZER == 'Adam':
            self.optimizer = optim.Adam(
                self.model.parameters(),
                lr=config.LEARNING_RATE,
                weight_decay=config.WEIGHT_DECAY
            )
        elif train_config.OPTIMIZER == 'AdamW':
            self.optimizer = optim.AdamW(
                self.model.parameters(),
                lr=config.LEARNING_RATE,
                weight_decay=config.WEIGHT_DECAY
            )
        else:
            self.optimizer = optim.Adam(self.model.parameters(), lr=config.LEARNING_RATE)

        # Learning rate scheduler
        if train_config.SCHEDULER == 'ReduceLROnPlateau':
            self.scheduler = optim.lr_scheduler.ReduceLROnPlateau(
                self.optimizer,
                mode='min',
                factor=train_config.SCHEDULER_FACTOR,
                patience=train_config.SCHEDULER_PATIENCE,
                min_lr=train_config.MIN_LR
            )
        else:
            self.scheduler = None

        # TensorBoard
        if train_config.USE_TENSORBOARD:
            self.writer = SummaryWriter(log_dir='runs/dti_experiment')
        else:
            self.writer = None

        # Tracking
        self.best_val_loss = float('inf')
        self.patience_counter = 0

    def train_epoch(self, dataloader) -> Dict[str, float]:
        """
        Train for one epoch
        """
        self.model.train()
        total_loss = 0.0
        predictions = []
        targets = []

        pbar = tqdm(dataloader, desc='Training')
        for batch_idx, batch in enumerate(pbar):
            # Move batch to device
            batch = {k: v.to(self.device) if isinstance(v, torch.Tensor) else v
                     for k, v in batch.items()}

            # Forward pass
            self.optimizer.zero_grad()
            pred_affinity = self.model(batch).squeeze()
            true_affinity = batch['affinity']

            # Compute loss
            loss = self.criterion(pred_affinity, true_affinity)

            # Backward pass
            loss.backward()

            # Gradient clipping
            if self.train_config.GRAD_CLIP > 0:
                torch.nn.utils.clip_grad_norm_(
                    self.model.parameters(),
                    self.train_config.GRAD_CLIP
                )

            self.optimizer.step()

            # Track metrics
            total_loss += loss.item()
            predictions.extend(pred_affinity.detach().cpu().numpy())
            targets.extend(true_affinity.detach().cpu().numpy())

            # Update progress bar
            pbar.set_postfix({'loss': loss.item()})

        # Calculate metrics
        avg_loss = total_loss / len(dataloader)
        metrics = self._calculate_metrics(predictions, targets)
        metrics['loss'] = avg_loss

        return metrics

    def validate(self, dataloader) -> Dict[str, float]:
        """
        Validate model
        """
        self.model.eval()
        total_loss = 0.0
        predictions = []
        targets = []

        with torch.no_grad():
            for batch in tqdm(dataloader, desc='Validation'):
                # Move batch to device
                batch = {k: v.to(self.device) if isinstance(v, torch.Tensor) else v
                         for k, v in batch.items()}

                # Forward pass
                pred_affinity = self.model(batch).squeeze()
                true_affinity = batch['affinity']

                # Compute loss
                loss = self.criterion(pred_affinity, true_affinity)

                # Track metrics
                total_loss += loss.item()
                predictions.extend(pred_affinity.cpu().numpy())
                targets.extend(true_affinity.cpu().numpy())

        # Calculate metrics
        avg_loss = total_loss / len(dataloader)
        metrics = self._calculate_metrics(predictions, targets)
        metrics['loss'] = avg_loss

        return metrics

    def _calculate_metrics(self, predictions, targets) -> Dict[str, float]:
        """
        Calculate evaluation metrics
        """
        predictions = np.array(predictions)
        targets = np.array(targets)

        mse = np.mean((predictions - targets) ** 2)
        mae = np.mean(np.abs(predictions - targets))
        rmse = np.sqrt(mse)

        # Pearson correlation
        pearson_r, _ = pearsonr(predictions, targets)

        # Spearman correlation
        spearman_r, _ = spearmanr(predictions, targets)

        # Concordance Index (CI)
        ci = self._concordance_index(predictions, targets)

        return {
            'MSE': mse,
            'MAE': mae,
            'RMSE': rmse,
            'PearsonR': pearson_r,
            'SpearmanR': spearman_r,
            'CI': ci
        }

    def _concordance_index(self, predictions, targets) -> float:
        """
        Calculate concordance index (C-index)
        Measures ranking ability
        """
        concordant = 0
        total = 0

        for i in range(len(predictions)):
            for j in range(i + 1, len(predictions)):
                if targets[i] != targets[j]:
                    total += 1
                    if (targets[i] > targets[j] and predictions[i] > predictions[j]) or \
                       (targets[i] < targets[j] and predictions[i] < predictions[j]):
                        concordant += 1

        return concordant / total if total > 0 else 0.5

    def save_checkpoint(self, epoch: int, metrics: Dict, is_best: bool = False):
        """
        Save model checkpoint
        """
        os.makedirs(self.config.CHECKPOINT_DIR, exist_ok=True)

        checkpoint = {
            'epoch': epoch,
            'model_state_dict': self.model.state_dict(),
            'optimizer_state_dict': self.optimizer.state_dict(),
            'metrics': metrics,
            'config': self.config
        }

        # Save regular checkpoint
        checkpoint_path = os.path.join(
            self.config.CHECKPOINT_DIR,
            f'checkpoint_epoch_{epoch}.pt'
        )
        torch.save(checkpoint, checkpoint_path)

        # Save best model
        if is_best:
            best_path = os.path.join(self.config.CHECKPOINT_DIR, 'best_model.pt')
            torch.save(checkpoint, best_path)
            print(f"Saved best model to {best_path}")

    def load_checkpoint(self, checkpoint_path: str):
        """
        Load model checkpoint
        """
        checkpoint = torch.load(checkpoint_path, map_location=self.device)
        self.model.load_state_dict(checkpoint['model_state_dict'])
        self.optimizer.load_state_dict(checkpoint['optimizer_state_dict'])
        return checkpoint['epoch'], checkpoint['metrics']

    def train(self, train_loader, val_loader, num_epochs: int):
        """
        Complete training loop
        """
        print(f"Starting training for {num_epochs} epochs...")
        print(f"Device: {self.device}")
        print(f"Model parameters: {sum(p.numel() for p in self.model.parameters()):,}")

        for epoch in range(1, num_epochs + 1):
            print(f"\nEpoch {epoch}/{num_epochs}")

            # Train
            train_metrics = self.train_epoch(train_loader)
            print(f"Train - Loss: {train_metrics['loss']:.4f}, "
                  f"RMSE: {train_metrics['RMSE']:.4f}, "
                  f"PearsonR: {train_metrics['PearsonR']:.4f}")

            # Validate
            val_metrics = self.validate(val_loader)
            print(f"Val   - Loss: {val_metrics['loss']:.4f}, "
                  f"RMSE: {val_metrics['RMSE']:.4f}, "
                  f"PearsonR: {val_metrics['PearsonR']:.4f}")

            # TensorBoard logging
            if self.writer:
                for metric_name, metric_value in train_metrics.items():
                    self.writer.add_scalar(f'Train/{metric_name}', metric_value, epoch)
                for metric_name, metric_value in val_metrics.items():
                    self.writer.add_scalar(f'Val/{metric_name}', metric_value, epoch)
                self.writer.add_scalar('LearningRate',
                                       self.optimizer.param_groups[0]['lr'], epoch)

            # Learning rate scheduling
            if self.scheduler:
                self.scheduler.step(val_metrics['loss'])

            # Save checkpoint
            is_best = val_metrics['loss'] < self.best_val_loss
            if is_best:
                self.best_val_loss = val_metrics['loss']
                self.patience_counter = 0
            else:
                self.patience_counter += 1

            if epoch % self.train_config.SAVE_FREQUENCY == 0 or is_best:
                self.save_checkpoint(epoch, val_metrics, is_best)

            # Early stopping
            if self.patience_counter >= self.config.EARLY_STOPPING_PATIENCE:
                print(f"\nEarly stopping triggered after {epoch} epochs")
                break

        print("\nTraining completed!")
        if self.writer:
            self.writer.close()


def main():
    parser = argparse.ArgumentParser(description='Train DTI/DTA Model')
    parser.add_argument('--device', type=str, default='cuda', help='Device (cuda/cpu)')
    parser.add_argument('--epochs', type=int, default=100, help='Number of epochs')
    parser.add_argument('--batch_size', type=int, default=32, help='Batch size')
    parser.add_argument('--lr', type=float, default=1e-4, help='Learning rate')
    args = parser.parse_args()

    # Configuration
    config = ModelConfig()
    train_config = TrainingConfig()

    # Override with command line arguments
    config.DEVICE = args.device
    config.BATCH_SIZE = args.batch_size
    config.LEARNING_RATE = args.lr

    # Create sample dataset (replace with real data)
    print("Creating sample dataset...")
    df = create_sample_dataset(num_samples=1000)

    # Split data
    train_size = int(0.8 * len(df))
    val_size = int(0.1 * len(df))

    train_df = df[:train_size]
    val_df = df[train_size:train_size + val_size]
    test_df = df[train_size + val_size:]

    print(f"Train: {len(train_df)}, Val: {len(val_df)}, Test: {len(test_df)}")

    # Create dataloaders
    train_loader, val_loader, test_loader = prepare_dataloaders(
        config, train_df, val_df, test_df
    )

    # Create model
    print("Creating model...")
    model = create_model(config)

    # Create trainer
    trainer = Trainer(model, config, train_config, device=args.device)

    # Train
    trainer.train(train_loader, val_loader, num_epochs=args.epochs)

    # Final evaluation on test set
    print("\nEvaluating on test set...")
    test_metrics = trainer.validate(test_loader)
    print("Test Metrics:")
    for metric_name, metric_value in test_metrics.items():
        print(f"  {metric_name}: {metric_value:.4f}")


if __name__ == '__main__':
    main()
