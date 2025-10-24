"""
Graph Neural Network Models for Disease-Target Network Analysis
그래프 신경망 기반 질환-타겟 네트워크 분석 모델
"""

import torch
import torch.nn as nn
import torch.nn.functional as F
from torch_geometric.nn import GATConv, GCNConv, global_mean_pool
from torch_geometric.data import Data, Batch
import numpy as np
from typing import Dict, List, Tuple, Optional


class TargetClassifierGAT(nn.Module):
    """
    Graph Attention Network 기반 타겟 분류 모델

    핵심 타겟(Core Target)과 보조 타겟(Auxiliary Target)을 동시에 분류합니다.

    Architecture:
        - Input: Node features (confidence score, druggability, expression, etc.)
        - GAT Layers: Multi-head attention for learning node importance
        - Output: 3-class classification (core/auxiliary/non-target)
    """

    def __init__(
        self,
        input_dim: int = 16,
        hidden_dim: int = 64,
        output_dim: int = 3,
        num_heads: int = 4,
        num_layers: int = 3,
        dropout: float = 0.3
    ):
        """
        Args:
            input_dim: 입력 특징 차원
            hidden_dim: 은닉층 차원
            output_dim: 출력 차원 (3: core/auxiliary/non-target)
            num_heads: Attention head 수
            num_layers: GAT 레이어 수
            dropout: Dropout 비율
        """
        super(TargetClassifierGAT, self).__init__()

        self.input_dim = input_dim
        self.hidden_dim = hidden_dim
        self.output_dim = output_dim
        self.num_heads = num_heads
        self.num_layers = num_layers
        self.dropout = dropout

        # GAT Layers
        self.gat_layers = nn.ModuleList()

        # First layer
        self.gat_layers.append(
            GATConv(input_dim, hidden_dim, heads=num_heads, dropout=dropout)
        )

        # Hidden layers
        for _ in range(num_layers - 2):
            self.gat_layers.append(
                GATConv(
                    hidden_dim * num_heads,
                    hidden_dim,
                    heads=num_heads,
                    dropout=dropout
                )
            )

        # Last layer (concatenate to single head)
        self.gat_layers.append(
            GATConv(
                hidden_dim * num_heads,
                hidden_dim,
                heads=1,
                concat=False,
                dropout=dropout
            )
        )

        # Classification layers
        self.classifier = nn.Sequential(
            nn.Linear(hidden_dim, hidden_dim // 2),
            nn.ReLU(),
            nn.Dropout(dropout),
            nn.Linear(hidden_dim // 2, output_dim)
        )

        # Attention weight storage (for interpretation)
        self.attention_weights = None

    def forward(self, x: torch.Tensor, edge_index: torch.Tensor,
                edge_attr: Optional[torch.Tensor] = None) -> torch.Tensor:
        """
        Forward pass

        Args:
            x: Node features [num_nodes, input_dim]
            edge_index: Edge indices [2, num_edges]
            edge_attr: Edge attributes [num_edges, edge_dim] (optional)

        Returns:
            Node classification logits [num_nodes, output_dim]
        """
        # GAT layers with residual connections
        h = x

        for i, gat_layer in enumerate(self.gat_layers[:-1]):
            h_new = gat_layer(h, edge_index)
            h_new = F.elu(h_new)
            h_new = F.dropout(h_new, p=self.dropout, training=self.training)

            # Residual connection (if dimensions match)
            if i > 0 and h.shape[-1] == h_new.shape[-1]:
                h = h + h_new
            else:
                h = h_new

        # Last GAT layer
        h = self.gat_layers[-1](h, edge_index)

        # Store attention weights for interpretation
        if hasattr(self.gat_layers[-1], '_alpha'):
            self.attention_weights = self.gat_layers[-1]._alpha

        # Classification
        out = self.classifier(h)

        return out

    def predict(self, x: torch.Tensor, edge_index: torch.Tensor,
               edge_attr: Optional[torch.Tensor] = None) -> Tuple[torch.Tensor, torch.Tensor]:
        """
        Predict target classes and probabilities

        Args:
            x: Node features
            edge_index: Edge indices
            edge_attr: Edge attributes (optional)

        Returns:
            (predicted_classes, probabilities)
        """
        self.eval()
        with torch.no_grad():
            logits = self.forward(x, edge_index, edge_attr)
            probs = F.softmax(logits, dim=1)
            preds = torch.argmax(probs, dim=1)

        return preds, probs


class MultiTaskTargetGNN(nn.Module):
    """
    Multi-task GNN for simultaneous target classification and scoring

    동시에 수행하는 작업:
    1. Target classification (core/auxiliary/non-target)
    2. Druggability prediction (regression)
    3. Disease relevance scoring (regression)
    """

    def __init__(
        self,
        input_dim: int = 16,
        hidden_dim: int = 64,
        num_heads: int = 4,
        num_layers: int = 3,
        dropout: float = 0.3
    ):
        super(MultiTaskTargetGNN, self).__init__()

        self.input_dim = input_dim
        self.hidden_dim = hidden_dim

        # Shared GAT encoder
        self.encoder = nn.ModuleList()

        # First layer
        self.encoder.append(
            GATConv(input_dim, hidden_dim, heads=num_heads, dropout=dropout)
        )

        # Hidden layers
        for _ in range(num_layers - 2):
            self.encoder.append(
                GATConv(
                    hidden_dim * num_heads,
                    hidden_dim,
                    heads=num_heads,
                    dropout=dropout
                )
            )

        # Last layer
        self.encoder.append(
            GATConv(
                hidden_dim * num_heads,
                hidden_dim,
                heads=1,
                concat=False,
                dropout=dropout
            )
        )

        # Task-specific heads
        self.dropout = dropout

        # Task 1: Target classification (3 classes)
        self.classifier = nn.Sequential(
            nn.Linear(hidden_dim, hidden_dim // 2),
            nn.ReLU(),
            nn.Dropout(dropout),
            nn.Linear(hidden_dim // 2, 3)
        )

        # Task 2: Druggability prediction (regression)
        self.druggability_predictor = nn.Sequential(
            nn.Linear(hidden_dim, hidden_dim // 2),
            nn.ReLU(),
            nn.Dropout(dropout),
            nn.Linear(hidden_dim // 2, 1),
            nn.Sigmoid()  # Output 0-1
        )

        # Task 3: Disease relevance scoring (regression)
        self.relevance_predictor = nn.Sequential(
            nn.Linear(hidden_dim, hidden_dim // 2),
            nn.ReLU(),
            nn.Dropout(dropout),
            nn.Linear(hidden_dim // 2, 1),
            nn.Sigmoid()  # Output 0-1
        )

    def encode(self, x: torch.Tensor, edge_index: torch.Tensor) -> torch.Tensor:
        """
        Encode nodes using GAT layers

        Args:
            x: Node features
            edge_index: Edge indices

        Returns:
            Node embeddings
        """
        h = x

        for i, layer in enumerate(self.encoder[:-1]):
            h_new = layer(h, edge_index)
            h_new = F.elu(h_new)
            h_new = F.dropout(h_new, p=self.dropout, training=self.training)

            if i > 0 and h.shape[-1] == h_new.shape[-1]:
                h = h + h_new
            else:
                h = h_new

        h = self.encoder[-1](h, edge_index)

        return h

    def forward(self, x: torch.Tensor, edge_index: torch.Tensor) -> Dict[str, torch.Tensor]:
        """
        Forward pass for all tasks

        Args:
            x: Node features
            edge_index: Edge indices

        Returns:
            Dictionary with task outputs
        """
        # Shared encoding
        h = self.encode(x, edge_index)

        # Task-specific predictions
        outputs = {
            'classification': self.classifier(h),
            'druggability': self.druggability_predictor(h),
            'relevance': self.relevance_predictor(h)
        }

        return outputs

    def predict(self, x: torch.Tensor, edge_index: torch.Tensor) -> Dict[str, torch.Tensor]:
        """
        Predict all tasks

        Args:
            x: Node features
            edge_index: Edge indices

        Returns:
            Dictionary with predictions and probabilities
        """
        self.eval()
        with torch.no_grad():
            outputs = self.forward(x, edge_index)

            # Process classification
            class_probs = F.softmax(outputs['classification'], dim=1)
            class_preds = torch.argmax(class_probs, dim=1)

            predictions = {
                'class_predictions': class_preds,
                'class_probabilities': class_probs,
                'druggability_scores': outputs['druggability'].squeeze(),
                'relevance_scores': outputs['relevance'].squeeze()
            }

        return predictions


class TargetRankingGNN(nn.Module):
    """
    GNN for learning to rank targets

    타겟의 상대적 중요도를 학습하여 순위를 매기는 모델
    """

    def __init__(
        self,
        input_dim: int = 16,
        hidden_dim: int = 64,
        num_heads: int = 4,
        num_layers: int = 3,
        dropout: float = 0.3
    ):
        super(TargetRankingGNN, self).__init__()

        # GAT encoder
        self.gat_layers = nn.ModuleList()

        self.gat_layers.append(
            GATConv(input_dim, hidden_dim, heads=num_heads, dropout=dropout)
        )

        for _ in range(num_layers - 2):
            self.gat_layers.append(
                GATConv(
                    hidden_dim * num_heads,
                    hidden_dim,
                    heads=num_heads,
                    dropout=dropout
                )
            )

        self.gat_layers.append(
            GATConv(
                hidden_dim * num_heads,
                hidden_dim,
                heads=1,
                concat=False,
                dropout=dropout
            )
        )

        self.dropout = dropout

        # Ranking score predictor
        self.score_predictor = nn.Sequential(
            nn.Linear(hidden_dim, hidden_dim // 2),
            nn.ReLU(),
            nn.Dropout(dropout),
            nn.Linear(hidden_dim // 2, 1)
        )

    def forward(self, x: torch.Tensor, edge_index: torch.Tensor) -> torch.Tensor:
        """
        Forward pass

        Args:
            x: Node features
            edge_index: Edge indices

        Returns:
            Ranking scores [num_nodes, 1]
        """
        h = x

        for i, gat_layer in enumerate(self.gat_layers[:-1]):
            h_new = gat_layer(h, edge_index)
            h_new = F.elu(h_new)
            h_new = F.dropout(h_new, p=self.dropout, training=self.training)

            if i > 0 and h.shape[-1] == h_new.shape[-1]:
                h = h + h_new
            else:
                h = h_new

        h = self.gat_layers[-1](h, edge_index)

        # Predict ranking scores
        scores = self.score_predictor(h)

        return scores

    def predict_ranking(self, x: torch.Tensor, edge_index: torch.Tensor) -> Tuple[torch.Tensor, torch.Tensor]:
        """
        Predict target rankings

        Args:
            x: Node features
            edge_index: Edge indices

        Returns:
            (scores, rankings)
        """
        self.eval()
        with torch.no_grad():
            scores = self.forward(x, edge_index).squeeze()
            rankings = torch.argsort(scores, descending=True)

        return scores, rankings


def create_pyg_data_from_network(network_data: Dict) -> Data:
    """
    Convert network data to PyTorch Geometric Data object

    Args:
        network_data: Dictionary containing network information

    Returns:
        PyG Data object
    """
    # Extract node features
    targets = network_data.get('targets', {})
    pathways = network_data.get('pathways', {})

    node_features = []
    node_ids = []
    node_id_to_idx = {}

    # Add target nodes
    for idx, (target_id, target_info) in enumerate(targets.items()):
        node_ids.append(target_id)
        node_id_to_idx[target_id] = idx

        # Create feature vector
        features = [
            target_info.get('confidence_score', 0.5),
            target_info.get('attributes', {}).get('druggability', 0.5),
            target_info.get('attributes', {}).get('expression_level', 0.5),
            1.0,  # is_target
            0.0   # is_pathway
        ]

        # Pad to fixed dimension
        features += [0.0] * (16 - len(features))
        node_features.append(features)

    # Add pathway nodes
    for target_id, pathway_info in pathways.items():
        idx = len(node_ids)
        node_ids.append(target_id)
        node_id_to_idx[target_id] = idx

        features = [
            pathway_info.get('enrichment_score', 0.5),
            0.0,  # druggability (N/A for pathways)
            0.0,  # expression (N/A for pathways)
            0.0,  # is_target
            1.0   # is_pathway
        ]

        features += [0.0] * (16 - len(features))
        node_features.append(features)

    # Convert to tensor
    x = torch.tensor(node_features, dtype=torch.float)

    # Extract edges
    interactions = network_data.get('interactions', [])
    edge_index = []
    edge_attr = []

    for interaction in interactions:
        source = interaction['source']
        target = interaction['target']

        if source in node_id_to_idx and target in node_id_to_idx:
            src_idx = node_id_to_idx[source]
            tgt_idx = node_id_to_idx[target]

            edge_index.append([src_idx, tgt_idx])
            edge_index.append([tgt_idx, src_idx])  # Undirected

            conf = interaction.get('confidence', 0.5)
            edge_attr.append([conf])
            edge_attr.append([conf])

    edge_index = torch.tensor(edge_index, dtype=torch.long).t().contiguous()
    edge_attr = torch.tensor(edge_attr, dtype=torch.float)

    # Create PyG Data object
    data = Data(x=x, edge_index=edge_index, edge_attr=edge_attr)
    data.node_ids = node_ids

    return data
