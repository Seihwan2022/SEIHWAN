"""
Multi-Omics Integration Deep Learning Models
Implements neural network architectures for integrating genomics, transcriptomics, and proteomics data
"""

import torch
import torch.nn as nn
import torch.nn.functional as F
import numpy as np
import logging

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)


class OmicsEncoder(nn.Module):
    """
    Encoder network for individual omics data type
    Uses residual connections for better gradient flow
    """

    def __init__(self, input_dim, hidden_dims=[512, 256, 128], dropout=0.3):
        """
        Args:
            input_dim: Input feature dimension
            hidden_dims: List of hidden layer dimensions
            dropout: Dropout rate
        """
        super(OmicsEncoder, self).__init__()

        self.layers = nn.ModuleList()
        self.batch_norms = nn.ModuleList()
        self.dropout = nn.Dropout(dropout)

        # Build encoder layers
        dims = [input_dim] + hidden_dims
        for i in range(len(dims) - 1):
            self.layers.append(nn.Linear(dims[i], dims[i + 1]))
            self.batch_norms.append(nn.BatchNorm1d(dims[i + 1]))

        self.output_dim = hidden_dims[-1]

    def forward(self, x):
        """
        Forward pass through encoder

        Args:
            x: Input tensor (batch_size, input_dim)

        Returns:
            Encoded representation (batch_size, output_dim)
        """
        for i, (layer, bn) in enumerate(zip(self.layers, self.batch_norms)):
            identity = x if i > 0 and x.shape[1] == layer.out_features else None

            x = layer(x)
            x = bn(x)
            x = F.relu(x)
            x = self.dropout(x)

            # Residual connection
            if identity is not None and identity.shape == x.shape:
                x = x + identity

        return x


class AttentionFusion(nn.Module):
    """
    Attention-based fusion layer for multi-omics integration
    """

    def __init__(self, input_dim, attention_dim=128):
        """
        Args:
            input_dim: Dimension of each omics encoding
            attention_dim: Dimension of attention mechanism
        """
        super(AttentionFusion, self).__init__()

        self.attention_dim = attention_dim
        self.query = nn.Linear(input_dim, attention_dim)
        self.key = nn.Linear(input_dim, attention_dim)
        self.value = nn.Linear(input_dim, attention_dim)

    def forward(self, genomics, transcriptomics, proteomics):
        """
        Fuse multi-omics data using attention mechanism

        Args:
            genomics: Genomics encoding (batch_size, input_dim)
            transcriptomics: Transcriptomics encoding (batch_size, input_dim)
            proteomics: Proteomics encoding (batch_size, input_dim)

        Returns:
            Fused representation (batch_size, attention_dim)
        """
        # Stack omics data
        omics_stack = torch.stack([genomics, transcriptomics, proteomics], dim=1)  # (batch_size, 3, input_dim)

        # Compute attention
        Q = self.query(omics_stack)  # (batch_size, 3, attention_dim)
        K = self.key(omics_stack)    # (batch_size, 3, attention_dim)
        V = self.value(omics_stack)  # (batch_size, 3, attention_dim)

        # Attention scores
        attention_scores = torch.bmm(Q, K.transpose(1, 2)) / np.sqrt(self.attention_dim)
        attention_weights = F.softmax(attention_scores, dim=-1)

        # Weighted sum
        attended = torch.bmm(attention_weights, V)  # (batch_size, 3, attention_dim)
        fused = torch.mean(attended, dim=1)  # (batch_size, attention_dim)

        return fused, attention_weights


class MultiOmicsIntegrationModel(nn.Module):
    """
    Complete multi-omics integration model for drug target prediction
    """

    def __init__(self,
                 genomics_dim,
                 transcriptomics_dim,
                 proteomics_dim,
                 n_targets,
                 encoder_hidden_dims=[512, 256, 128],
                 fusion_dim=128,
                 predictor_hidden_dims=[256, 128],
                 dropout=0.3):
        """
        Args:
            genomics_dim: Genomics input dimension
            transcriptomics_dim: Transcriptomics input dimension
            proteomics_dim: Proteomics input dimension
            n_targets: Number of drug targets to predict
            encoder_hidden_dims: Hidden dimensions for omics encoders
            fusion_dim: Dimension for attention fusion
            predictor_hidden_dims: Hidden dimensions for target predictor
            dropout: Dropout rate
        """
        super(MultiOmicsIntegrationModel, self).__init__()

        logger.info("Initializing Multi-Omics Integration Model...")

        # Individual omics encoders
        self.genomics_encoder = OmicsEncoder(genomics_dim, encoder_hidden_dims, dropout)
        self.transcriptomics_encoder = OmicsEncoder(transcriptomics_dim, encoder_hidden_dims, dropout)
        self.proteomics_encoder = OmicsEncoder(proteomics_dim, encoder_hidden_dims, dropout)

        # Attention fusion layer
        self.fusion = AttentionFusion(encoder_hidden_dims[-1], fusion_dim)

        # Target prediction head
        self.predictor = nn.ModuleList()
        dims = [fusion_dim] + predictor_hidden_dims + [n_targets]

        for i in range(len(dims) - 1):
            self.predictor.append(nn.Linear(dims[i], dims[i + 1]))
            if i < len(dims) - 2:  # No activation after last layer
                self.predictor.append(nn.ReLU())
                self.predictor.append(nn.Dropout(dropout))

        self.n_targets = n_targets

        logger.info(f"Model initialized with {self.count_parameters()} parameters")

    def forward(self, genomics, transcriptomics, proteomics, return_attention=False):
        """
        Forward pass through the entire model

        Args:
            genomics: Genomics data (batch_size, genomics_dim)
            transcriptomics: Transcriptomics data (batch_size, transcriptomics_dim)
            proteomics: Proteomics data (batch_size, proteomics_dim)
            return_attention: Whether to return attention weights

        Returns:
            predictions: Drug target predictions (batch_size, n_targets)
            attention_weights: Attention weights (if return_attention=True)
        """
        # Encode each omics type
        genomics_encoded = self.genomics_encoder(genomics)
        transcriptomics_encoded = self.transcriptomics_encoder(transcriptomics)
        proteomics_encoded = self.proteomics_encoder(proteomics)

        # Fuse multi-omics data
        fused, attention_weights = self.fusion(
            genomics_encoded,
            transcriptomics_encoded,
            proteomics_encoded
        )

        # Predict targets
        x = fused
        for layer in self.predictor:
            x = layer(x)

        predictions = torch.sigmoid(x)  # Sigmoid for multi-label classification

        if return_attention:
            return predictions, attention_weights
        return predictions

    def count_parameters(self):
        """Count trainable parameters"""
        return sum(p.numel() for p in self.parameters() if p.requires_grad)

    def get_embeddings(self, genomics, transcriptomics, proteomics):
        """
        Get the fused embeddings without prediction

        Args:
            genomics: Genomics data
            transcriptomics: Transcriptomics data
            proteomics: Proteomics data

        Returns:
            Fused embeddings
        """
        with torch.no_grad():
            genomics_encoded = self.genomics_encoder(genomics)
            transcriptomics_encoded = self.transcriptomics_encoder(transcriptomics)
            proteomics_encoded = self.proteomics_encoder(proteomics)

            fused, _ = self.fusion(
                genomics_encoded,
                transcriptomics_encoded,
                proteomics_encoded
            )

        return fused


class MultiOmicsTrainer:
    """
    Trainer class for multi-omics integration model
    """

    def __init__(self, model, device='cuda' if torch.cuda.is_available() else 'cpu'):
        """
        Args:
            model: MultiOmicsIntegrationModel instance
            device: Device to train on ('cuda' or 'cpu')
        """
        self.model = model.to(device)
        self.device = device
        self.history = {
            'train_loss': [],
            'val_loss': [],
            'train_acc': [],
            'val_acc': []
        }

        logger.info(f"Trainer initialized on device: {device}")

    def train_epoch(self, train_loader, optimizer, criterion):
        """
        Train for one epoch

        Args:
            train_loader: DataLoader for training data
            optimizer: Optimizer
            criterion: Loss function

        Returns:
            Average training loss and accuracy
        """
        self.model.train()
        total_loss = 0
        total_correct = 0
        total_samples = 0

        for batch in train_loader:
            genomics = batch['genomics'].to(self.device)
            transcriptomics = batch['transcriptomics'].to(self.device)
            proteomics = batch['proteomics'].to(self.device)
            targets = batch['target'].to(self.device)

            # Forward pass
            optimizer.zero_grad()
            predictions = self.model(genomics, transcriptomics, proteomics)

            # Compute loss
            loss = criterion(predictions, targets)

            # Backward pass
            loss.backward()
            optimizer.step()

            # Track metrics
            total_loss += loss.item() * genomics.size(0)
            total_correct += ((predictions > 0.5) == targets).float().sum().item()
            total_samples += targets.numel()

        avg_loss = total_loss / len(train_loader.dataset)
        avg_acc = total_correct / total_samples

        return avg_loss, avg_acc

    def validate(self, val_loader, criterion):
        """
        Validate the model

        Args:
            val_loader: DataLoader for validation data
            criterion: Loss function

        Returns:
            Average validation loss and accuracy
        """
        self.model.eval()
        total_loss = 0
        total_correct = 0
        total_samples = 0

        with torch.no_grad():
            for batch in val_loader:
                genomics = batch['genomics'].to(self.device)
                transcriptomics = batch['transcriptomics'].to(self.device)
                proteomics = batch['proteomics'].to(self.device)
                targets = batch['target'].to(self.device)

                # Forward pass
                predictions = self.model(genomics, transcriptomics, proteomics)

                # Compute loss
                loss = criterion(predictions, targets)

                # Track metrics
                total_loss += loss.item() * genomics.size(0)
                total_correct += ((predictions > 0.5) == targets).float().sum().item()
                total_samples += targets.numel()

        avg_loss = total_loss / len(val_loader.dataset)
        avg_acc = total_correct / total_samples

        return avg_loss, avg_acc

    def fit(self, train_loader, val_loader, n_epochs=100, lr=0.001, patience=10):
        """
        Train the model

        Args:
            train_loader: Training data loader
            val_loader: Validation data loader
            n_epochs: Number of training epochs
            lr: Learning rate
            patience: Early stopping patience

        Returns:
            Training history
        """
        optimizer = torch.optim.Adam(self.model.parameters(), lr=lr, weight_decay=1e-5)
        criterion = nn.BCELoss()  # Binary cross-entropy for multi-label

        best_val_loss = float('inf')
        patience_counter = 0

        logger.info(f"Starting training for {n_epochs} epochs...")

        for epoch in range(n_epochs):
            # Train
            train_loss, train_acc = self.train_epoch(train_loader, optimizer, criterion)
            self.history['train_loss'].append(train_loss)
            self.history['train_acc'].append(train_acc)

            # Validate
            val_loss, val_acc = self.validate(val_loader, criterion)
            self.history['val_loss'].append(val_loss)
            self.history['val_acc'].append(val_acc)

            logger.info(f"Epoch {epoch+1}/{n_epochs} - "
                       f"Train Loss: {train_loss:.4f}, Train Acc: {train_acc:.4f}, "
                       f"Val Loss: {val_loss:.4f}, Val Acc: {val_acc:.4f}")

            # Early stopping
            if val_loss < best_val_loss:
                best_val_loss = val_loss
                patience_counter = 0
                # Save best model
                torch.save(self.model.state_dict(), 'data/models/best_model.pth')
            else:
                patience_counter += 1
                if patience_counter >= patience:
                    logger.info(f"Early stopping at epoch {epoch+1}")
                    break

        logger.info("Training complete!")
        return self.history

    def save_model(self, path):
        """Save model checkpoint"""
        torch.save({
            'model_state_dict': self.model.state_dict(),
            'history': self.history
        }, path)
        logger.info(f"Model saved to {path}")

    def load_model(self, path):
        """Load model checkpoint"""
        checkpoint = torch.load(path, map_location=self.device)
        self.model.load_state_dict(checkpoint['model_state_dict'])
        self.history = checkpoint['history']
        logger.info(f"Model loaded from {path}")
