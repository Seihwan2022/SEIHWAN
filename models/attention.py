"""
Cross-Attention Mechanisms for Drug-Target Interaction
Enhanced with multi-head attention and positional encoding
"""

import torch
import torch.nn as nn
import torch.nn.functional as F
import math
from typing import Optional, Tuple


class MultiHeadAttention(nn.Module):
    """
    Multi-head attention mechanism
    Used for self-attention within drug or protein sequences
    """

    def __init__(self, d_model: int, num_heads: int, dropout: float = 0.1):
        super().__init__()

        assert d_model % num_heads == 0, "d_model must be divisible by num_heads"

        self.d_model = d_model
        self.num_heads = num_heads
        self.d_k = d_model // num_heads

        self.W_q = nn.Linear(d_model, d_model)
        self.W_k = nn.Linear(d_model, d_model)
        self.W_v = nn.Linear(d_model, d_model)
        self.W_o = nn.Linear(d_model, d_model)

        self.dropout = nn.Dropout(dropout)
        self.scale = math.sqrt(self.d_k)

    def forward(self, query: torch.Tensor, key: torch.Tensor, value: torch.Tensor,
                mask: Optional[torch.Tensor] = None) -> Tuple[torch.Tensor, torch.Tensor]:
        """
        Args:
            query: (batch_size, seq_len_q, d_model)
            key: (batch_size, seq_len_k, d_model)
            value: (batch_size, seq_len_v, d_model)
            mask: (batch_size, seq_len_q, seq_len_k) or broadcastable

        Returns:
            output: (batch_size, seq_len_q, d_model)
            attention_weights: (batch_size, num_heads, seq_len_q, seq_len_k)
        """
        batch_size = query.size(0)

        # Linear projections and reshape for multi-head
        Q = self.W_q(query).view(batch_size, -1, self.num_heads, self.d_k).transpose(1, 2)
        K = self.W_k(key).view(batch_size, -1, self.num_heads, self.d_k).transpose(1, 2)
        V = self.W_v(value).view(batch_size, -1, self.num_heads, self.d_k).transpose(1, 2)

        # Scaled dot-product attention
        scores = torch.matmul(Q, K.transpose(-2, -1)) / self.scale

        if mask is not None:
            scores = scores.masked_fill(mask == 0, -1e9)

        attention_weights = F.softmax(scores, dim=-1)
        attention_weights = self.dropout(attention_weights)

        # Apply attention to values
        context = torch.matmul(attention_weights, V)

        # Reshape and apply output projection
        context = context.transpose(1, 2).contiguous().view(batch_size, -1, self.d_model)
        output = self.W_o(context)

        return output, attention_weights


class CrossAttention(nn.Module):
    """
    Cross-attention mechanism between drug and protein representations
    Drug attends to protein and vice versa
    """

    def __init__(self, d_model: int, num_heads: int, dropout: float = 0.1):
        super().__init__()

        self.drug_to_protein_attn = MultiHeadAttention(d_model, num_heads, dropout)
        self.protein_to_drug_attn = MultiHeadAttention(d_model, num_heads, dropout)

        self.norm1 = nn.LayerNorm(d_model)
        self.norm2 = nn.LayerNorm(d_model)
        self.dropout = nn.Dropout(dropout)

    def forward(self, drug_features: torch.Tensor, protein_features: torch.Tensor,
                drug_mask: Optional[torch.Tensor] = None,
                protein_mask: Optional[torch.Tensor] = None) -> Tuple[torch.Tensor, torch.Tensor]:
        """
        Args:
            drug_features: (batch_size, drug_seq_len, d_model)
            protein_features: (batch_size, protein_seq_len, d_model)
            drug_mask: (batch_size, drug_seq_len)
            protein_mask: (batch_size, protein_seq_len)

        Returns:
            drug_attended: (batch_size, drug_seq_len, d_model)
            protein_attended: (batch_size, protein_seq_len, d_model)
        """
        # Drug attends to protein
        drug_attended, _ = self.drug_to_protein_attn(
            query=drug_features,
            key=protein_features,
            value=protein_features,
            mask=protein_mask
        )
        drug_attended = self.norm1(drug_features + self.dropout(drug_attended))

        # Protein attends to drug
        protein_attended, _ = self.protein_to_drug_attn(
            query=protein_features,
            key=drug_features,
            value=drug_features,
            mask=drug_mask
        )
        protein_attended = self.norm2(protein_features + self.dropout(protein_attended))

        return drug_attended, protein_attended


class CrossAttentionLayer(nn.Module):
    """
    Complete cross-attention layer with feed-forward network
    """

    def __init__(self, d_model: int, num_heads: int, d_ff: int, dropout: float = 0.1):
        super().__init__()

        self.cross_attention = CrossAttention(d_model, num_heads, dropout)

        # Feed-forward networks
        self.ffn_drug = nn.Sequential(
            nn.Linear(d_model, d_ff),
            nn.ReLU(),
            nn.Dropout(dropout),
            nn.Linear(d_ff, d_model),
        )

        self.ffn_protein = nn.Sequential(
            nn.Linear(d_model, d_ff),
            nn.ReLU(),
            nn.Dropout(dropout),
            nn.Linear(d_ff, d_model),
        )

        self.norm_drug = nn.LayerNorm(d_model)
        self.norm_protein = nn.LayerNorm(d_model)
        self.dropout = nn.Dropout(dropout)

    def forward(self, drug_features: torch.Tensor, protein_features: torch.Tensor,
                drug_mask: Optional[torch.Tensor] = None,
                protein_mask: Optional[torch.Tensor] = None) -> Tuple[torch.Tensor, torch.Tensor]:
        """
        Args:
            drug_features: (batch_size, drug_seq_len, d_model)
            protein_features: (batch_size, protein_seq_len, d_model)

        Returns:
            drug_output: (batch_size, drug_seq_len, d_model)
            protein_output: (batch_size, protein_seq_len, d_model)
        """
        # Cross-attention
        drug_attended, protein_attended = self.cross_attention(
            drug_features, protein_features, drug_mask, protein_mask
        )

        # Feed-forward for drug
        drug_ff = self.ffn_drug(drug_attended)
        drug_output = self.norm_drug(drug_attended + self.dropout(drug_ff))

        # Feed-forward for protein
        protein_ff = self.ffn_protein(protein_attended)
        protein_output = self.norm_protein(protein_attended + self.dropout(protein_ff))

        return drug_output, protein_output


class BilinearAttention(nn.Module):
    """
    Bilinear attention for computing interaction scores
    """

    def __init__(self, drug_dim: int, protein_dim: int, hidden_dim: int):
        super().__init__()

        self.W = nn.Linear(drug_dim, hidden_dim)
        self.V = nn.Linear(protein_dim, hidden_dim)
        self.b = nn.Parameter(torch.zeros(hidden_dim))

    def forward(self, drug_features: torch.Tensor,
                protein_features: torch.Tensor) -> torch.Tensor:
        """
        Args:
            drug_features: (batch_size, drug_seq_len, drug_dim)
            protein_features: (batch_size, protein_seq_len, protein_dim)

        Returns:
            attention_scores: (batch_size, drug_seq_len, protein_seq_len)
        """
        # Project to hidden dimension
        drug_proj = self.W(drug_features)  # (batch, drug_len, hidden)
        protein_proj = self.V(protein_features)  # (batch, protein_len, hidden)

        # Compute bilinear scores
        scores = torch.bmm(drug_proj, protein_proj.transpose(1, 2))

        return scores


class PositionalEncoding(nn.Module):
    """
    Sinusoidal positional encoding for sequence position information
    """

    def __init__(self, d_model: int, max_len: int = 5000, dropout: float = 0.1):
        super().__init__()
        self.dropout = nn.Dropout(dropout)

        # Create positional encoding matrix
        pe = torch.zeros(max_len, d_model)
        position = torch.arange(0, max_len, dtype=torch.float).unsqueeze(1)
        div_term = torch.exp(torch.arange(0, d_model, 2).float() * (-math.log(10000.0) / d_model))

        pe[:, 0::2] = torch.sin(position * div_term)
        pe[:, 1::2] = torch.cos(position * div_term)

        pe = pe.unsqueeze(0)  # (1, max_len, d_model)
        self.register_buffer('pe', pe)

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        """
        Args:
            x: (batch_size, seq_len, d_model)

        Returns:
            x with positional encoding added
        """
        x = x + self.pe[:, :x.size(1), :]
        return self.dropout(x)


class CoAttentionModule(nn.Module):
    """
    Co-attention module that jointly attends drug and protein
    Captures complex interaction patterns
    """

    def __init__(self, drug_dim: int, protein_dim: int, hidden_dim: int, dropout: float = 0.1):
        super().__init__()

        self.drug_proj = nn.Linear(drug_dim, hidden_dim)
        self.protein_proj = nn.Linear(protein_dim, hidden_dim)

        self.W = nn.Parameter(torch.randn(hidden_dim, hidden_dim))
        self.dropout = nn.Dropout(dropout)

    def forward(self, drug_features: torch.Tensor,
                protein_features: torch.Tensor) -> Tuple[torch.Tensor, torch.Tensor]:
        """
        Args:
            drug_features: (batch_size, drug_seq_len, drug_dim)
            protein_features: (batch_size, protein_seq_len, protein_dim)

        Returns:
            drug_context: (batch_size, drug_seq_len, hidden_dim)
            protein_context: (batch_size, protein_seq_len, hidden_dim)
        """
        # Project to hidden dimension
        drug_hidden = torch.tanh(self.drug_proj(drug_features))
        protein_hidden = torch.tanh(self.protein_proj(protein_features))

        # Compute affinity matrix
        # F = D^T * W * P
        affinity = torch.bmm(
            torch.bmm(drug_hidden, self.W.unsqueeze(0).expand(drug_hidden.size(0), -1, -1)),
            protein_hidden.transpose(1, 2)
        )

        # Attention for drug (attend to protein)
        drug_attention = F.softmax(affinity, dim=2)
        drug_context = torch.bmm(drug_attention, protein_hidden)

        # Attention for protein (attend to drug)
        protein_attention = F.softmax(affinity.transpose(1, 2), dim=2)
        protein_context = torch.bmm(protein_attention, drug_hidden)

        return self.dropout(drug_context), self.dropout(protein_context)
