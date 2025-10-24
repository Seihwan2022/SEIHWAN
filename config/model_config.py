"""
Cross-Attention based DTI/DTA Model Configuration
Enhanced with 3D structural information and pharmacokinetic features
"""

class ModelConfig:
    """Configuration for the enhanced DTI/DTA prediction model"""

    # Model Architecture
    MODEL_NAME = "CrossAttentionDTI"
    MODEL_VERSION = "2.0"

    # Drug Encoder Settings
    DRUG_EMBEDDING_DIM = 128
    DRUG_HIDDEN_DIM = 256
    DRUG_NUM_LAYERS = 3
    DRUG_DROPOUT = 0.2

    # Graph Neural Network Settings (for molecular graphs)
    GNN_HIDDEN_CHANNELS = 128
    GNN_NUM_LAYERS = 4
    GNN_HEADS = 4  # Multi-head attention
    GNN_DROPOUT = 0.2

    # Protein Encoder Settings
    PROTEIN_EMBEDDING_DIM = 128
    PROTEIN_HIDDEN_DIM = 256
    PROTEIN_NUM_LAYERS = 3
    PROTEIN_DROPOUT = 0.2

    # 3D Structure Features
    USE_3D_STRUCTURE = True
    STRUCTURE_FEATURE_DIM = 64
    MAX_ATOMS = 100
    DISTANCE_CUTOFF = 10.0  # Angstroms

    # Pharmacokinetic Features
    USE_PHARMACOKINETIC = True
    PK_FEATURE_DIM = 32
    PK_FEATURES = [
        'molecular_weight',
        'logp',
        'tpsa',
        'num_hba',  # hydrogen bond acceptors
        'num_hbd',  # hydrogen bond donors
        'num_rotatable_bonds',
        'num_aromatic_rings',
        'qed',  # drug-likeness
    ]

    # Cross-Attention Settings
    CROSS_ATTENTION_HEADS = 8
    CROSS_ATTENTION_DIM = 256
    CROSS_ATTENTION_DROPOUT = 0.1
    NUM_CROSS_ATTENTION_LAYERS = 3

    # Interaction Module
    INTERACTION_DIM = 512
    INTERACTION_HIDDEN_DIM = 256

    # Output Settings
    OUTPUT_DIM = 1  # Binding affinity score

    # Training Settings
    BATCH_SIZE = 32
    LEARNING_RATE = 1e-4
    WEIGHT_DECAY = 1e-5
    NUM_EPOCHS = 100
    EARLY_STOPPING_PATIENCE = 10

    # Data Processing
    MAX_DRUG_SEQ_LEN = 100  # SMILES length
    MAX_PROTEIN_SEQ_LEN = 1000

    # Molecular Fingerprint Settings
    MORGAN_RADIUS = 2
    MORGAN_NBITS = 2048

    # Device Settings
    DEVICE = 'cuda'  # or 'cpu'
    NUM_WORKERS = 4

    # Paths
    CHECKPOINT_DIR = 'checkpoints'
    DATA_DIR = 'data'
    CACHE_DIR = 'cache'

    # Vocabulary
    SMILES_VOCAB = {
        'C': 1, 'N': 2, 'O': 3, 'S': 4, 'F': 5, 'Cl': 6, 'Br': 7, 'I': 8,
        'P': 9, 'B': 10, 'Si': 11, 'Se': 12, 'c': 13, 'n': 14, 'o': 15, 's': 16,
        '(': 17, ')': 18, '[': 19, ']': 20, '=': 21, '#': 22, '@': 23, '*': 24,
        '%': 25, '0': 26, '1': 27, '2': 28, '3': 29, '4': 30, '5': 31, '6': 32,
        '7': 33, '8': 34, '9': 35, '+': 36, '-': 37, 'H': 38, '.': 39, '/': 40, '\\': 41,
        '<PAD>': 0, '<UNK>': 42
    }

    PROTEIN_VOCAB = {
        'A': 1, 'C': 2, 'D': 3, 'E': 4, 'F': 5, 'G': 6, 'H': 7, 'I': 8,
        'K': 9, 'L': 10, 'M': 11, 'N': 12, 'P': 13, 'Q': 14, 'R': 15, 'S': 16,
        'T': 17, 'V': 18, 'W': 19, 'Y': 20, 'X': 21,
        '<PAD>': 0, '<UNK>': 22
    }


class DataConfig:
    """Configuration for data processing and datasets"""

    # Dataset paths
    BINDINGDB_PATH = 'data/BindingDB'
    PDBBIND_PATH = 'data/PDBbind'
    DAVIS_PATH = 'data/DAVIS'
    KIBA_PATH = 'data/KIBA'

    # Data split ratios
    TRAIN_RATIO = 0.8
    VAL_RATIO = 0.1
    TEST_RATIO = 0.1

    # Random seed for reproducibility
    RANDOM_SEED = 42

    # Affinity value ranges (for normalization)
    MIN_AFFINITY = 0.0
    MAX_AFFINITY = 15.0  # pKd values

    # Data augmentation
    USE_AUGMENTATION = True
    SMILES_AUGMENTATION = True  # Random SMILES enumeration
    NOISE_LEVEL = 0.01


class TrainingConfig:
    """Configuration for model training"""

    # Optimization
    OPTIMIZER = 'Adam'
    SCHEDULER = 'ReduceLROnPlateau'
    SCHEDULER_PATIENCE = 5
    SCHEDULER_FACTOR = 0.5
    MIN_LR = 1e-6

    # Loss function
    LOSS_FUNCTION = 'MSE'  # or 'MAE', 'Huber'

    # Metrics
    METRICS = ['MSE', 'MAE', 'RMSE', 'PearsonR', 'SpearmanR', 'CI']

    # Checkpointing
    SAVE_BEST_ONLY = True
    SAVE_FREQUENCY = 5  # epochs

    # Logging
    LOG_FREQUENCY = 10  # batches
    USE_TENSORBOARD = True

    # Mixed precision training
    USE_AMP = True

    # Gradient clipping
    GRAD_CLIP = 1.0
