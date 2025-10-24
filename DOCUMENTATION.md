# Cross-Attention DTI/DTA Model - Technical Documentation

## Table of Contents

1. [Model Architecture](#model-architecture)
2. [Components](#components)
3. [Training](#training)
4. [API Reference](#api-reference)
5. [Configuration](#configuration)
6. [Data Processing](#data-processing)

## Model Architecture

### Overview

The Cross-Attention DTI/DTA model integrates multiple components to predict drug-target binding affinity:

```
Input Processing
├── Drug Encoder (SMILES → Embedding)
│   ├── SMILES Tokenization
│   ├── Embedding Layer (dim=128)
│   ├── Bi-LSTM (hidden=256, layers=3)
│   ├── Self-Attention (heads=4)
│   └── Positional Encoding
│
├── Protein Encoder (Sequence → Embedding)
│   ├── Sequence Tokenization
│   ├── Embedding Layer (dim=128)
│   ├── Bi-LSTM (hidden=256, layers=3)
│   ├── Self-Attention (heads=4)
│   └── Positional Encoding
│
├── Pharmacokinetic Encoder
│   ├── Molecular Weight
│   ├── LogP
│   ├── TPSA
│   ├── H-bond Donors/Acceptors
│   ├── Rotatable Bonds
│   ├── Aromatic Rings
│   └── QED Score
│
└── 3D Structure Encoder
    ├── Molecular Fingerprints
    └── 3D Coordinates

Interaction Modeling
├── Cross-Attention Layers (N=3)
│   ├── Drug → Protein Attention
│   ├── Protein → Drug Attention
│   └── Feed-Forward Networks
│
└── Co-Attention Module
    └── Joint Attention Matrix

Output Prediction
└── Interaction Predictor
    ├── Feature Concatenation
    ├── Multi-layer Perceptron
    └── Affinity Score (pKd)
```

### Layer Specifications

#### Drug Encoder
- **Input**: SMILES string (max length: 100)
- **Embedding**: 128-dim vectors
- **LSTM**: Bidirectional, 3 layers, hidden=128 per direction
- **Attention**: 4 heads, dropout=0.2
- **Output**: (batch, seq_len, 256)

#### Protein Encoder
- **Input**: Amino acid sequence (max length: 1000)
- **Embedding**: 128-dim vectors
- **LSTM**: Bidirectional, 3 layers, hidden=128 per direction
- **Attention**: 4 heads, dropout=0.2
- **Output**: (batch, seq_len, 256)

#### Cross-Attention
- **Dimension**: 256
- **Heads**: 8
- **Layers**: 3
- **Dropout**: 0.1

#### Interaction Predictor
- **Input**: Drug + Protein + PK + 3D features
- **Hidden layers**: [512, 256, 128, 64]
- **Activation**: ReLU
- **Output**: Single value (pKd)

## Components

### 1. Molecular Feature Extractor

```python
from utils.molecular_features import MolecularFeatureExtractor

extractor = MolecularFeatureExtractor(morgan_radius=2, morgan_nbits=2048)

# Get fingerprints
fingerprint = extractor.get_morgan_fingerprint("CC(=O)Oc1ccccc1C(=O)O")

# Get descriptors
descriptors = extractor.get_molecular_descriptors("CC(=O)Oc1ccccc1C(=O)O")

# Get pharmacokinetic features
pk_features = extractor.get_pharmacokinetic_features("CC(=O)Oc1ccccc1C(=O)O")

# Convert to graph
graph = extractor.smiles_to_graph("CC(=O)Oc1ccccc1C(=O)O")

# Get 3D conformer
coords = extractor.get_3d_conformer("CC(=O)Oc1ccccc1C(=O)O")
```

### 2. Protein Feature Extractor

```python
from utils.protein_features import ProteinFeatureExtractor

extractor = ProteinFeatureExtractor()

# Extract from PDB
features = extractor.extract_3d_features_from_pdb("protein.pdb", chain_id="A")

# Get distance matrix
dist_matrix = extractor.get_distance_matrix(coords)

# Get contact map
contact_map = extractor.get_contact_map(coords, threshold=8.0)

# Extract binding site features
binding_site = extractor.extract_binding_site_features(
    "protein.pdb",
    ligand_coords,
    distance_cutoff=5.0
)
```

### 3. Attention Mechanisms

#### Multi-Head Attention

```python
from models.attention import MultiHeadAttention

attention = MultiHeadAttention(d_model=256, num_heads=8, dropout=0.1)
output, attn_weights = attention(query, key, value, mask=None)
```

#### Cross-Attention

```python
from models.attention import CrossAttention

cross_attn = CrossAttention(d_model=256, num_heads=8, dropout=0.1)
drug_attended, protein_attended = cross_attn(
    drug_features,
    protein_features,
    drug_mask,
    protein_mask
)
```

#### Co-Attention

```python
from models.attention import CoAttentionModule

co_attn = CoAttentionModule(
    drug_dim=256,
    protein_dim=256,
    hidden_dim=256,
    dropout=0.1
)
drug_context, protein_context = co_attn(drug_features, protein_features)
```

## Training

### Training Script

```bash
python train.py \
  --epochs 100 \
  --batch_size 32 \
  --lr 0.0001 \
  --device cuda \
  --checkpoint_dir checkpoints
```

### Training Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--epochs` | 100 | Number of training epochs |
| `--batch_size` | 32 | Batch size |
| `--lr` | 1e-4 | Learning rate |
| `--weight_decay` | 1e-5 | L2 regularization |
| `--device` | cuda | Device (cuda/cpu) |
| `--checkpoint_dir` | checkpoints | Checkpoint directory |

### Evaluation Metrics

The trainer computes the following metrics:

- **MSE**: Mean Squared Error
- **MAE**: Mean Absolute Error
- **RMSE**: Root Mean Squared Error
- **Pearson R**: Pearson correlation coefficient
- **Spearman R**: Spearman correlation coefficient
- **CI**: Concordance Index (ranking metric)

### TensorBoard Monitoring

```bash
tensorboard --logdir runs/dti_experiment
```

Access at `http://localhost:6006`

## API Reference

### Predict Affinity

**Endpoint**: `POST /api/predict_affinity`

**Request**:
```json
{
  "smiles": "CC(=O)Oc1ccccc1C(=O)O",
  "protein_sequence": "MVLSPADKTNVKAAWGKVGAHAGEYGAEA..."
}
```

**Response**:
```json
{
  "affinity": 7.245,
  "affinity_unit": "pKd",
  "binding_strength": "Strong",
  "canonical_smiles": "CC(=O)Oc1ccccc1C(=O)O",
  "protein_length": 150,
  "molecular_properties": {
    "molecular_weight": 180.16,
    "logp": 1.19,
    "tpsa": 63.60,
    "num_hba": 4,
    "num_hbd": 1,
    "qed": 0.452
  },
  "notes": {
    "pKd_explanation": "pKd = -log10(Kd), where Kd is the dissociation constant",
    "interpretation": "Higher pKd values indicate stronger binding",
    "typical_range": "4-12 (most drugs are 5-10)"
  }
}
```

### Batch Prediction

**Endpoint**: `POST /api/batch_predict`

**Request**:
```json
{
  "pairs": [
    {
      "smiles": "CC(=O)Oc1ccccc1C(=O)O",
      "protein_sequence": "MVLSPADKTN..."
    },
    {
      "smiles": "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
      "protein_sequence": "MLARALLLCA..."
    }
  ]
}
```

**Response**:
```json
{
  "results": [
    {
      "index": 0,
      "smiles": "CC(=O)Oc1ccccc1C(=O)O",
      "affinity": 7.245,
      "affinity_unit": "pKd"
    },
    {
      "index": 1,
      "smiles": "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
      "affinity": 5.832,
      "affinity_unit": "pKd"
    }
  ]
}
```

## Configuration

### Model Configuration

```python
from config.model_config import ModelConfig

config = ModelConfig()

# Drug encoder settings
config.DRUG_EMBEDDING_DIM = 128
config.DRUG_HIDDEN_DIM = 256
config.DRUG_NUM_LAYERS = 3

# Protein encoder settings
config.PROTEIN_EMBEDDING_DIM = 128
config.PROTEIN_HIDDEN_DIM = 256
config.PROTEIN_NUM_LAYERS = 3

# Cross-attention settings
config.CROSS_ATTENTION_HEADS = 8
config.CROSS_ATTENTION_DIM = 256
config.NUM_CROSS_ATTENTION_LAYERS = 3

# Features
config.USE_3D_STRUCTURE = True
config.USE_PHARMACOKINETIC = True
```

### Training Configuration

```python
from config.model_config import TrainingConfig

train_config = TrainingConfig()

# Optimization
train_config.OPTIMIZER = 'Adam'
train_config.SCHEDULER = 'ReduceLROnPlateau'
train_config.SCHEDULER_PATIENCE = 5
train_config.SCHEDULER_FACTOR = 0.5

# Loss and metrics
train_config.LOSS_FUNCTION = 'MSE'
train_config.METRICS = ['MSE', 'MAE', 'RMSE', 'PearsonR', 'SpearmanR', 'CI']

# Checkpointing
train_config.SAVE_BEST_ONLY = True
train_config.SAVE_FREQUENCY = 5

# Logging
train_config.USE_TENSORBOARD = True
train_config.LOG_FREQUENCY = 10
```

## Data Processing

### Dataset Creation

```python
import pandas as pd
from data.dataset import DTIDataset, prepare_dataloaders

# Create DataFrame
df = pd.DataFrame({
    'smiles': ['CC(=O)O', 'CN1C=NC2=C1C(=O)N(C(=O)N2C)C'],
    'protein_sequence': ['MVLSPAD...', 'MLARALLL...'],
    'affinity': [6.5, 7.2]
})

# Split data
train_df = df[:800]
val_df = df[800:900]
test_df = df[900:]

# Create dataloaders
train_loader, val_loader, test_loader = prepare_dataloaders(
    config, train_df, val_df, test_df
)
```

### Custom Dataset

```python
from data.dataset import DTIDataset

dataset = DTIDataset(
    data=df,
    smiles_vocab=config.SMILES_VOCAB,
    protein_vocab=config.PROTEIN_VOCAB,
    max_drug_len=100,
    max_protein_len=1000,
    use_pk_features=True,
    use_3d_features=True
)

# Get a sample
sample = dataset[0]
# Returns: {
#   'drug_tokens': tensor,
#   'protein_tokens': tensor,
#   'drug_mask': tensor,
#   'protein_mask': tensor,
#   'affinity': tensor,
#   'pk_features': tensor,
#   'structure_features': tensor
# }
```

## Performance Guidelines

### Memory Requirements

- **Training**: ~8-12 GB GPU memory (batch_size=32)
- **Inference**: ~2-4 GB GPU memory (batch_size=1)

### Speed Benchmarks

On NVIDIA Tesla V100:
- **Training**: ~1000 samples/second
- **Inference**: ~5000 samples/second

### Optimization Tips

1. **Use AMP (Automatic Mixed Precision)**:
   ```python
   train_config.USE_AMP = True
   ```

2. **Adjust batch size based on GPU memory**:
   ```python
   config.BATCH_SIZE = 64  # For V100
   config.BATCH_SIZE = 32  # For RTX 3080
   config.BATCH_SIZE = 16  # For RTX 2060
   ```

3. **Use gradient accumulation for larger effective batch size**:
   ```python
   accumulation_steps = 4
   ```

4. **Enable DataLoader workers**:
   ```python
   config.NUM_WORKERS = 4
   ```

## Troubleshooting

### CUDA Out of Memory

- Reduce `BATCH_SIZE`
- Reduce `MAX_PROTEIN_SEQ_LEN`
- Enable gradient checkpointing
- Use CPU for inference

### Model Not Converging

- Adjust learning rate
- Check data quality
- Increase model capacity
- Add data augmentation
- Check for data leakage

### Slow Training

- Increase `NUM_WORKERS`
- Use SSD for data storage
- Enable AMP
- Optimize data preprocessing

## Citation

If you use this code in your research, please cite:

```bibtex
@software{crossattention_dti,
  title={Cross-Attention based DTI/DTA Prediction Model},
  author={Your Name},
  year={2025},
  url={https://github.com/your-username/SEIHWAN}
}
```
