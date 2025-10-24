"""
Training and Evaluation Script for Multi-Omics Integration Model
"""

import torch
from torch.utils.data import Dataset, DataLoader
import numpy as np
import argparse
import logging
from sklearn.model_selection import train_test_split
import matplotlib.pyplot as plt
import os

from data_preprocessing import MultiOmicsPreprocessor, DataLoader as OmicsDataLoader
from models import MultiOmicsIntegrationModel, MultiOmicsTrainer

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)


class MultiOmicsDataset(Dataset):
    """PyTorch Dataset for multi-omics data"""

    def __init__(self, genomics, transcriptomics, proteomics, targets):
        """
        Args:
            genomics: Genomics data array
            transcriptomics: Transcriptomics data array
            proteomics: Proteomics data array
            targets: Target labels array
        """
        self.genomics = torch.FloatTensor(genomics)
        self.transcriptomics = torch.FloatTensor(transcriptomics)
        self.proteomics = torch.FloatTensor(proteomics)
        self.targets = torch.FloatTensor(targets)

    def __len__(self):
        return len(self.genomics)

    def __getitem__(self, idx):
        return {
            'genomics': self.genomics[idx],
            'transcriptomics': self.transcriptomics[idx],
            'proteomics': self.proteomics[idx],
            'target': self.targets[idx]
        }


def plot_training_history(history, save_path='training_history.png'):
    """
    Plot training history

    Args:
        history: Training history dictionary
        save_path: Path to save the plot
    """
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15, 5))

    # Loss plot
    ax1.plot(history['train_loss'], label='Train Loss')
    ax1.plot(history['val_loss'], label='Val Loss')
    ax1.set_xlabel('Epoch')
    ax1.set_ylabel('Loss')
    ax1.set_title('Training and Validation Loss')
    ax1.legend()
    ax1.grid(True)

    # Accuracy plot
    ax2.plot(history['train_acc'], label='Train Accuracy')
    ax2.plot(history['val_acc'], label='Val Accuracy')
    ax2.set_xlabel('Epoch')
    ax2.set_ylabel('Accuracy')
    ax2.set_title('Training and Validation Accuracy')
    ax2.legend()
    ax2.grid(True)

    plt.tight_layout()
    plt.savefig(save_path)
    logger.info(f"Training history plot saved to {save_path}")


def evaluate_model(model, test_loader, device='cpu'):
    """
    Evaluate model on test set

    Args:
        model: Trained model
        test_loader: Test data loader
        device: Device to run evaluation on

    Returns:
        Dictionary with evaluation metrics
    """
    model.eval()
    all_predictions = []
    all_targets = []

    with torch.no_grad():
        for batch in test_loader:
            genomics = batch['genomics'].to(device)
            transcriptomics = batch['transcriptomics'].to(device)
            proteomics = batch['proteomics'].to(device)
            targets = batch['target'].to(device)

            predictions = model(genomics, transcriptomics, proteomics)

            all_predictions.append(predictions.cpu().numpy())
            all_targets.append(targets.cpu().numpy())

    # Concatenate all batches
    all_predictions = np.vstack(all_predictions)
    all_targets = np.vstack(all_targets)

    # Compute metrics
    binary_predictions = (all_predictions > 0.5).astype(float)

    # Accuracy
    accuracy = (binary_predictions == all_targets).mean()

    # Precision, Recall, F1
    true_positives = ((binary_predictions == 1) & (all_targets == 1)).sum()
    false_positives = ((binary_predictions == 1) & (all_targets == 0)).sum()
    false_negatives = ((binary_predictions == 0) & (all_targets == 1)).sum()

    precision = true_positives / (true_positives + false_positives + 1e-10)
    recall = true_positives / (true_positives + false_negatives + 1e-10)
    f1 = 2 * precision * recall / (precision + recall + 1e-10)

    metrics = {
        'accuracy': accuracy,
        'precision': precision,
        'recall': recall,
        'f1_score': f1
    }

    logger.info("Test Set Evaluation:")
    logger.info(f"  Accuracy: {accuracy:.4f}")
    logger.info(f"  Precision: {precision:.4f}")
    logger.info(f"  Recall: {recall:.4f}")
    logger.info(f"  F1 Score: {f1:.4f}")

    return metrics


def main(args):
    """Main training function"""

    logger.info("=" * 50)
    logger.info("Multi-Omics Integration Model Training")
    logger.info("=" * 50)

    # Set random seed for reproducibility
    torch.manual_seed(args.seed)
    np.random.seed(args.seed)

    # Set device
    device = torch.device('cuda' if torch.cuda.is_available() and args.use_gpu else 'cpu')
    logger.info(f"Using device: {device}")

    # Load or generate data
    if args.use_sample_data:
        logger.info("Generating sample data...")
        data = OmicsDataLoader.generate_sample_data(
            n_samples=args.n_samples,
            n_genomic_features=args.n_genomic_features,
            n_transcriptomic_features=args.n_transcriptomic_features,
            n_proteomic_features=args.n_proteomic_features,
            n_targets=args.n_targets
        )
    else:
        logger.info("Loading data from files...")
        data = OmicsDataLoader.load_from_csv(
            args.genomics_path,
            args.transcriptomics_path,
            args.proteomics_path,
            args.target_path
        )

    # Split data
    indices = np.arange(len(data['genomics']))
    train_idx, temp_idx = train_test_split(indices, test_size=0.3, random_state=args.seed)
    val_idx, test_idx = train_test_split(temp_idx, test_size=0.5, random_state=args.seed)

    # Preprocess data
    logger.info("Preprocessing data...")
    preprocessor = MultiOmicsPreprocessor(
        normalization=args.normalization,
        imputation_strategy=args.imputation_strategy,
        pca_components=args.pca_components
    )

    # Fit on training data
    genomics_train_processed, transcriptomics_train_processed, proteomics_train_processed = \
        preprocessor.fit_transform(
            data['genomics'][train_idx],
            data['transcriptomics'][train_idx],
            data['proteomics'][train_idx]
        )

    # Transform validation and test data
    genomics_val_processed, transcriptomics_val_processed, proteomics_val_processed = \
        preprocessor.transform(
            data['genomics'][val_idx],
            data['transcriptomics'][val_idx],
            data['proteomics'][val_idx]
        )

    genomics_test_processed, transcriptomics_test_processed, proteomics_test_processed = \
        preprocessor.transform(
            data['genomics'][test_idx],
            data['transcriptomics'][test_idx],
            data['proteomics'][test_idx]
        )

    # Create datasets
    train_dataset = MultiOmicsDataset(
        genomics_train_processed,
        transcriptomics_train_processed,
        proteomics_train_processed,
        data['target'][train_idx]
    )

    val_dataset = MultiOmicsDataset(
        genomics_val_processed,
        transcriptomics_val_processed,
        proteomics_val_processed,
        data['target'][val_idx]
    )

    test_dataset = MultiOmicsDataset(
        genomics_test_processed,
        transcriptomics_test_processed,
        proteomics_test_processed,
        data['target'][test_idx]
    )

    # Create data loaders
    train_loader = DataLoader(train_dataset, batch_size=args.batch_size, shuffle=True)
    val_loader = DataLoader(val_dataset, batch_size=args.batch_size, shuffle=False)
    test_loader = DataLoader(test_dataset, batch_size=args.batch_size, shuffle=False)

    logger.info(f"Data split - Train: {len(train_dataset)}, Val: {len(val_dataset)}, Test: {len(test_dataset)}")

    # Initialize model
    model = MultiOmicsIntegrationModel(
        genomics_dim=genomics_train_processed.shape[1],
        transcriptomics_dim=transcriptomics_train_processed.shape[1],
        proteomics_dim=proteomics_train_processed.shape[1],
        n_targets=data['target'].shape[1],
        encoder_hidden_dims=args.encoder_hidden_dims,
        fusion_dim=args.fusion_dim,
        predictor_hidden_dims=args.predictor_hidden_dims,
        dropout=args.dropout
    )

    # Initialize trainer
    trainer = MultiOmicsTrainer(model, device=device)

    # Train model
    logger.info("Starting training...")
    history = trainer.fit(
        train_loader,
        val_loader,
        n_epochs=args.n_epochs,
        lr=args.learning_rate,
        patience=args.patience
    )

    # Plot training history
    plot_training_history(history, os.path.join(args.output_dir, 'training_history.png'))

    # Evaluate on test set
    logger.info("\nEvaluating on test set...")
    test_metrics = evaluate_model(model, test_loader, device)

    # Save final model and preprocessor
    os.makedirs(args.output_dir, exist_ok=True)
    model_path = os.path.join(args.output_dir, 'final_model.pth')
    trainer.save_model(model_path)

    # Save preprocessor
    import pickle
    preprocessor_path = os.path.join(args.output_dir, 'preprocessor.pkl')
    with open(preprocessor_path, 'wb') as f:
        pickle.dump(preprocessor, f)
    logger.info(f"Preprocessor saved to {preprocessor_path}")

    logger.info("\nTraining complete!")


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Train Multi-Omics Integration Model')

    # Data arguments
    parser.add_argument('--use_sample_data', action='store_true', default=True,
                       help='Use generated sample data instead of loading from files')
    parser.add_argument('--genomics_path', type=str, default='data/examples/genomics_sample.csv',
                       help='Path to genomics CSV file')
    parser.add_argument('--transcriptomics_path', type=str, default='data/examples/transcriptomics_sample.csv',
                       help='Path to transcriptomics CSV file')
    parser.add_argument('--proteomics_path', type=str, default='data/examples/proteomics_sample.csv',
                       help='Path to proteomics CSV file')
    parser.add_argument('--target_path', type=str, default='data/examples/targets_sample.csv',
                       help='Path to target labels CSV file')

    # Sample data generation arguments
    parser.add_argument('--n_samples', type=int, default=200, help='Number of samples to generate')
    parser.add_argument('--n_genomic_features', type=int, default=1000, help='Number of genomic features')
    parser.add_argument('--n_transcriptomic_features', type=int, default=500, help='Number of transcriptomic features')
    parser.add_argument('--n_proteomic_features', type=int, default=300, help='Number of proteomic features')
    parser.add_argument('--n_targets', type=int, default=50, help='Number of drug targets')

    # Preprocessing arguments
    parser.add_argument('--normalization', type=str, default='standard', choices=['standard', 'minmax'],
                       help='Normalization method')
    parser.add_argument('--imputation_strategy', type=str, default='mean', choices=['mean', 'median', 'most_frequent'],
                       help='Strategy for imputing missing values')
    parser.add_argument('--pca_components', type=int, default=None,
                       help='Number of PCA components (None for no PCA)')

    # Model arguments
    parser.add_argument('--encoder_hidden_dims', type=int, nargs='+', default=[512, 256, 128],
                       help='Hidden dimensions for omics encoders')
    parser.add_argument('--fusion_dim', type=int, default=128, help='Dimension for attention fusion')
    parser.add_argument('--predictor_hidden_dims', type=int, nargs='+', default=[256, 128],
                       help='Hidden dimensions for target predictor')
    parser.add_argument('--dropout', type=float, default=0.3, help='Dropout rate')

    # Training arguments
    parser.add_argument('--batch_size', type=int, default=32, help='Batch size')
    parser.add_argument('--n_epochs', type=int, default=100, help='Number of training epochs')
    parser.add_argument('--learning_rate', type=float, default=0.001, help='Learning rate')
    parser.add_argument('--patience', type=int, default=15, help='Early stopping patience')
    parser.add_argument('--seed', type=int, default=42, help='Random seed')
    parser.add_argument('--use_gpu', action='store_true', default=True, help='Use GPU if available')

    # Output arguments
    parser.add_argument('--output_dir', type=str, default='data/models', help='Output directory for models')

    args = parser.parse_args()

    main(args)
