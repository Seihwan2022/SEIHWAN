"""
Enhanced Cross-Attention DTI/DTA Prediction Model
Integrates 3D structure information and pharmacokinetic features
"""

import torch
import torch.nn as nn
import torch.nn.functional as F
from typing import Dict, Optional, Tuple
import sys
sys.path.append('..')

from models.attention import (
    MultiHeadAttention, CrossAttentionLayer, BilinearAttention,
    PositionalEncoding, CoAttentionModule
)


class DrugEncoder(nn.Module):
    """
    Drug encoder that processes SMILES and molecular features
    Supports both sequence-based and graph-based representations
    """

    def __init__(self, vocab_size: int, embedding_dim: int, hidden_dim: int,
                 num_layers: int, dropout: float = 0.2):
        super().__init__()

        self.embedding = nn.Embedding(vocab_size, embedding_dim, padding_idx=0)
        self.positional_encoding = PositionalEncoding(embedding_dim, dropout=dropout)

        # Bidirectional LSTM for sequence processing
        self.lstm = nn.LSTM(
            embedding_dim,
            hidden_dim // 2,  # Bidirectional, so divide by 2
            num_layers,
            batch_first=True,
            bidirectional=True,
            dropout=dropout if num_layers > 1 else 0
        )

        # Self-attention layer
        self.self_attention = MultiHeadAttention(hidden_dim, num_heads=4, dropout=dropout)

        self.layer_norm = nn.LayerNorm(hidden_dim)
        self.dropout = nn.Dropout(dropout)

    def forward(self, drug_tokens: torch.Tensor,
                mask: Optional[torch.Tensor] = None) -> torch.Tensor:
        """
        Args:
            drug_tokens: (batch_size, seq_len) - tokenized SMILES
            mask: (batch_size, seq_len) - padding mask

        Returns:
            drug_features: (batch_size, seq_len, hidden_dim)
        """
        # Embedding
        embedded = self.embedding(drug_tokens)
        embedded = self.positional_encoding(embedded)

        # LSTM encoding
        lstm_out, _ = self.lstm(embedded)

        # Self-attention
        attn_out, _ = self.self_attention(lstm_out, lstm_out, lstm_out, mask)

        # Residual connection and normalization
        output = self.layer_norm(lstm_out + self.dropout(attn_out))

        return output


class ProteinEncoder(nn.Module):
    """
    Protein encoder that processes sequences and 3D structural features
    """

    def __init__(self, vocab_size: int, embedding_dim: int, hidden_dim: int,
                 num_layers: int, dropout: float = 0.2):
        super().__init__()

        self.embedding = nn.Embedding(vocab_size, embedding_dim, padding_idx=0)
        self.positional_encoding = PositionalEncoding(embedding_dim, dropout=dropout)

        # Bidirectional LSTM
        self.lstm = nn.LSTM(
            embedding_dim,
            hidden_dim // 2,
            num_layers,
            batch_first=True,
            bidirectional=True,
            dropout=dropout if num_layers > 1 else 0
        )

        # Self-attention
        self.self_attention = MultiHeadAttention(hidden_dim, num_heads=4, dropout=dropout)

        self.layer_norm = nn.LayerNorm(hidden_dim)
        self.dropout = nn.Dropout(dropout)

    def forward(self, protein_tokens: torch.Tensor,
                mask: Optional[torch.Tensor] = None) -> torch.Tensor:
        """
        Args:
            protein_tokens: (batch_size, seq_len) - tokenized sequence
            mask: (batch_size, seq_len) - padding mask

        Returns:
            protein_features: (batch_size, seq_len, hidden_dim)
        """
        # Embedding
        embedded = self.embedding(protein_tokens)
        embedded = self.positional_encoding(embedded)

        # LSTM encoding
        lstm_out, _ = self.lstm(embedded)

        # Self-attention
        attn_out, _ = self.self_attention(lstm_out, lstm_out, lstm_out, mask)

        # Residual connection and normalization
        output = self.layer_norm(lstm_out + self.dropout(attn_out))

        return output


class Structure3DEncoder(nn.Module):
    """
    Encoder for 3D structural information
    Processes distance matrices and coordinates
    """

    def __init__(self, input_dim: int, hidden_dim: int, output_dim: int, dropout: float = 0.2):
        super().__init__()

        self.encoder = nn.Sequential(
            nn.Linear(input_dim, hidden_dim),
            nn.ReLU(),
            nn.Dropout(dropout),
            nn.Linear(hidden_dim, hidden_dim),
            nn.ReLU(),
            nn.Dropout(dropout),
            nn.Linear(hidden_dim, output_dim),
        )

    def forward(self, structure_features: torch.Tensor) -> torch.Tensor:
        """
        Args:
            structure_features: (batch_size, num_features) - 3D features

        Returns:
            encoded: (batch_size, output_dim)
        """
        return self.encoder(structure_features)


class PharmacokineticEncoder(nn.Module):
    """
    Encoder for pharmacokinetic properties
    Processes drug-like properties (MW, LogP, TPSA, etc.)
    """

    def __init__(self, input_dim: int, hidden_dim: int, output_dim: int, dropout: float = 0.2):
        super().__init__()

        self.encoder = nn.Sequential(
            nn.Linear(input_dim, hidden_dim),
            nn.ReLU(),
            nn.Dropout(dropout),
            nn.Linear(hidden_dim, output_dim),
        )

    def forward(self, pk_features: torch.Tensor) -> torch.Tensor:
        """
        Args:
            pk_features: (batch_size, input_dim) - PK features

        Returns:
            encoded: (batch_size, output_dim)
        """
        return self.encoder(pk_features)


class InteractionPredictor(nn.Module):
    """
    Predicts binding affinity from attended features
    """

    def __init__(self, drug_dim: int, protein_dim: int, hidden_dim: int,
                 pk_dim: int = 0, structure_dim: int = 0, dropout: float = 0.2):
        super().__init__()

        total_dim = drug_dim + protein_dim + pk_dim + structure_dim

        self.predictor = nn.Sequential(
            nn.Linear(total_dim, hidden_dim),
            nn.ReLU(),
            nn.Dropout(dropout),
            nn.Linear(hidden_dim, hidden_dim // 2),
            nn.ReLU(),
            nn.Dropout(dropout),
            nn.Linear(hidden_dim // 2, hidden_dim // 4),
            nn.ReLU(),
            nn.Dropout(dropout),
            nn.Linear(hidden_dim // 4, 1),
        )

    def forward(self, drug_features: torch.Tensor, protein_features: torch.Tensor,
                pk_features: Optional[torch.Tensor] = None,
                structure_features: Optional[torch.Tensor] = None) -> torch.Tensor:
        """
        Args:
            drug_features: (batch_size, drug_dim)
            protein_features: (batch_size, protein_dim)
            pk_features: (batch_size, pk_dim) - optional
            structure_features: (batch_size, structure_dim) - optional

        Returns:
            affinity: (batch_size, 1) - predicted binding affinity
        """
        # Concatenate all features
        features = [drug_features, protein_features]
        if pk_features is not None:
            features.append(pk_features)
        if structure_features is not None:
            features.append(structure_features)

        combined = torch.cat(features, dim=1)
        affinity = self.predictor(combined)

        return affinity


class CrossAttentionDTI(nn.Module):
    """
    Enhanced Cross-Attention based DTI/DTA Prediction Model
    Integrates:
    - SMILES-based drug representations
    - Sequence-based protein representations
    - 3D structural information
    - Pharmacokinetic features
    - Multi-layer cross-attention for interaction modeling
    """

    def __init__(self, config):
        super().__init__()

        self.config = config

        # Drug encoder
        self.drug_encoder = DrugEncoder(
            vocab_size=len(config.SMILES_VOCAB),
            embedding_dim=config.DRUG_EMBEDDING_DIM,
            hidden_dim=config.DRUG_HIDDEN_DIM,
            num_layers=config.DRUG_NUM_LAYERS,
            dropout=config.DRUG_DROPOUT
        )

        # Protein encoder
        self.protein_encoder = ProteinEncoder(
            vocab_size=len(config.PROTEIN_VOCAB),
            embedding_dim=config.PROTEIN_EMBEDDING_DIM,
            hidden_dim=config.PROTEIN_HIDDEN_DIM,
            num_layers=config.PROTEIN_NUM_LAYERS,
            dropout=config.PROTEIN_DROPOUT
        )

        # 3D structure encoder (optional)
        if config.USE_3D_STRUCTURE:
            self.structure_encoder = Structure3DEncoder(
                input_dim=config.MAX_ATOMS * 3,  # x, y, z coordinates
                hidden_dim=128,
                output_dim=config.STRUCTURE_FEATURE_DIM,
                dropout=config.DRUG_DROPOUT
            )

        # Pharmacokinetic encoder (optional)
        if config.USE_PHARMACOKINETIC:
            self.pk_encoder = PharmacokineticEncoder(
                input_dim=len(config.PK_FEATURES),
                hidden_dim=64,
                output_dim=config.PK_FEATURE_DIM,
                dropout=config.DRUG_DROPOUT
            )

        # Cross-attention layers
        self.cross_attention_layers = nn.ModuleList([
            CrossAttentionLayer(
                d_model=config.CROSS_ATTENTION_DIM,
                num_heads=config.CROSS_ATTENTION_HEADS,
                d_ff=config.INTERACTION_DIM,
                dropout=config.CROSS_ATTENTION_DROPOUT
            )
            for _ in range(config.NUM_CROSS_ATTENTION_LAYERS)
        ])

        # Projection layers to match cross-attention dimension
        self.drug_proj = nn.Linear(config.DRUG_HIDDEN_DIM, config.CROSS_ATTENTION_DIM)
        self.protein_proj = nn.Linear(config.PROTEIN_HIDDEN_DIM, config.CROSS_ATTENTION_DIM)

        # Co-attention module for final interaction
        self.co_attention = CoAttentionModule(
            drug_dim=config.CROSS_ATTENTION_DIM,
            protein_dim=config.CROSS_ATTENTION_DIM,
            hidden_dim=config.INTERACTION_HIDDEN_DIM,
            dropout=config.CROSS_ATTENTION_DROPOUT
        )

        # Interaction predictor
        pk_dim = config.PK_FEATURE_DIM if config.USE_PHARMACOKINETIC else 0
        structure_dim = config.STRUCTURE_FEATURE_DIM if config.USE_3D_STRUCTURE else 0

        self.predictor = InteractionPredictor(
            drug_dim=config.INTERACTION_HIDDEN_DIM,
            protein_dim=config.INTERACTION_HIDDEN_DIM,
            hidden_dim=config.INTERACTION_DIM,
            pk_dim=pk_dim,
            structure_dim=structure_dim,
            dropout=config.CROSS_ATTENTION_DROPOUT
        )

    def forward(self, batch: Dict[str, torch.Tensor]) -> torch.Tensor:
        """
        Forward pass

        Args:
            batch: Dictionary containing:
                - drug_tokens: (batch_size, drug_seq_len)
                - protein_tokens: (batch_size, protein_seq_len)
                - drug_mask: (batch_size, drug_seq_len) - optional
                - protein_mask: (batch_size, protein_seq_len) - optional
                - pk_features: (batch_size, num_pk_features) - optional
                - structure_features: (batch_size, structure_dim) - optional

        Returns:
            affinity: (batch_size, 1) - predicted binding affinity (pKd)
        """
        drug_tokens = batch['drug_tokens']
        protein_tokens = batch['protein_tokens']
        drug_mask = batch.get('drug_mask', None)
        protein_mask = batch.get('protein_mask', None)

        # Encode drug
        drug_features = self.drug_encoder(drug_tokens, drug_mask)
        drug_features = self.drug_proj(drug_features)

        # Encode protein
        protein_features = self.protein_encoder(protein_tokens, protein_mask)
        protein_features = self.protein_proj(protein_features)

        # Apply cross-attention layers
        for cross_attn_layer in self.cross_attention_layers:
            drug_features, protein_features = cross_attn_layer(
                drug_features, protein_features, drug_mask, protein_mask
            )

        # Co-attention for final interaction
        drug_context, protein_context = self.co_attention(drug_features, protein_features)

        # Global pooling (mean)
        drug_global = drug_context.mean(dim=1)
        protein_global = protein_context.mean(dim=1)

        # Optional: Add PK features
        pk_encoded = None
        if self.config.USE_PHARMACOKINETIC and 'pk_features' in batch:
            pk_encoded = self.pk_encoder(batch['pk_features'])

        # Optional: Add 3D structure features
        structure_encoded = None
        if self.config.USE_3D_STRUCTURE and 'structure_features' in batch:
            structure_encoded = self.structure_encoder(batch['structure_features'])

        # Predict affinity
        affinity = self.predictor(drug_global, protein_global, pk_encoded, structure_encoded)

        return affinity

    def predict(self, batch: Dict[str, torch.Tensor]) -> torch.Tensor:
        """
        Prediction mode (no gradient computation)
        """
        self.eval()
        with torch.no_grad():
            affinity = self.forward(batch)
        return affinity


def create_model(config):
    """
    Factory function to create the model
    """
    model = CrossAttentionDTI(config)
    return model
