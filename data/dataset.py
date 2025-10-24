"""
Dataset and DataLoader for DTI/DTA Prediction
Handles SMILES, protein sequences, and additional features
"""

import torch
from torch.utils.data import Dataset, DataLoader
import pandas as pd
import numpy as np
from typing import Dict, List, Tuple, Optional
import sys
sys.path.append('..')

from utils.molecular_features import MolecularFeatureExtractor, SMILESTokenizer
from utils.protein_features import ProteinSequenceTokenizer


class DTIDataset(Dataset):
    """
    Dataset for Drug-Target Interaction prediction
    """

    def __init__(self, data: pd.DataFrame, smiles_vocab: Dict, protein_vocab: Dict,
                 max_drug_len: int = 100, max_protein_len: int = 1000,
                 use_pk_features: bool = True, use_3d_features: bool = False):
        """
        Args:
            data: DataFrame with columns ['smiles', 'protein_sequence', 'affinity']
            smiles_vocab: Vocabulary for SMILES tokenization
            protein_vocab: Vocabulary for protein sequence tokenization
            max_drug_len: Maximum length for drug sequences
            max_protein_len: Maximum length for protein sequences
            use_pk_features: Whether to compute pharmacokinetic features
            use_3d_features: Whether to compute 3D structural features
        """
        self.data = data
        self.max_drug_len = max_drug_len
        self.max_protein_len = max_protein_len
        self.use_pk_features = use_pk_features
        self.use_3d_features = use_3d_features

        # Tokenizers
        self.smiles_tokenizer = SMILESTokenizer(smiles_vocab)
        self.protein_tokenizer = ProteinSequenceTokenizer(protein_vocab)

        # Feature extractors
        if use_pk_features or use_3d_features:
            self.mol_extractor = MolecularFeatureExtractor()

    def __len__(self) -> int:
        return len(self.data)

    def __getitem__(self, idx: int) -> Dict[str, torch.Tensor]:
        """
        Get a single data sample

        Returns:
            Dictionary containing:
                - drug_tokens: (max_drug_len,)
                - protein_tokens: (max_protein_len,)
                - drug_mask: (max_drug_len,)
                - protein_mask: (max_protein_len,)
                - affinity: scalar
                - pk_features: (num_pk_features,) - optional
                - structure_features: (structure_dim,) - optional
        """
        row = self.data.iloc[idx]

        smiles = row['smiles']
        protein_seq = row['protein_sequence']
        affinity = row['affinity']

        # Tokenize drug (SMILES)
        drug_tokens = self.smiles_tokenizer.tokenize(smiles, self.max_drug_len)
        drug_mask = [1 if t != 0 else 0 for t in drug_tokens]

        # Tokenize protein
        protein_tokens = self.protein_tokenizer.tokenize(protein_seq, self.max_protein_len)
        protein_mask = [1 if t != 0 else 0 for t in protein_tokens]

        # Prepare output
        sample = {
            'drug_tokens': torch.tensor(drug_tokens, dtype=torch.long),
            'protein_tokens': torch.tensor(protein_tokens, dtype=torch.long),
            'drug_mask': torch.tensor(drug_mask, dtype=torch.float),
            'protein_mask': torch.tensor(protein_mask, dtype=torch.float),
            'affinity': torch.tensor(affinity, dtype=torch.float),
        }

        # Add pharmacokinetic features
        if self.use_pk_features:
            pk_features = self.mol_extractor.get_pharmacokinetic_features(smiles)
            if pk_features is not None:
                sample['pk_features'] = torch.tensor(pk_features, dtype=torch.float)
            else:
                # Use zeros if feature extraction fails
                sample['pk_features'] = torch.zeros(8, dtype=torch.float)

        # Add 3D structure features (simplified)
        if self.use_3d_features:
            # In practice, this would use precomputed 3D conformers
            # For now, use fingerprint as proxy
            fingerprint = self.mol_extractor.get_morgan_fingerprint(smiles)
            if fingerprint is not None:
                # Dimensionality reduction (simple approach)
                sample['structure_features'] = torch.tensor(
                    fingerprint[:100], dtype=torch.float
                )
            else:
                sample['structure_features'] = torch.zeros(100, dtype=torch.float)

        return sample


class DTIDataLoader:
    """
    DataLoader wrapper for DTI datasets
    """

    def __init__(self, dataset: Dataset, batch_size: int = 32,
                 shuffle: bool = True, num_workers: int = 0):
        self.dataset = dataset
        self.batch_size = batch_size
        self.shuffle = shuffle
        self.num_workers = num_workers

    def get_dataloader(self) -> DataLoader:
        """
        Create PyTorch DataLoader
        """
        return DataLoader(
            self.dataset,
            batch_size=self.batch_size,
            shuffle=self.shuffle,
            num_workers=self.num_workers,
            collate_fn=self._collate_fn
        )

    def _collate_fn(self, batch: List[Dict]) -> Dict[str, torch.Tensor]:
        """
        Custom collate function to handle variable-length sequences
        """
        collated = {
            'drug_tokens': torch.stack([item['drug_tokens'] for item in batch]),
            'protein_tokens': torch.stack([item['protein_tokens'] for item in batch]),
            'drug_mask': torch.stack([item['drug_mask'] for item in batch]),
            'protein_mask': torch.stack([item['protein_mask'] for item in batch]),
            'affinity': torch.stack([item['affinity'] for item in batch]),
        }

        # Add optional features if present
        if 'pk_features' in batch[0]:
            collated['pk_features'] = torch.stack([item['pk_features'] for item in batch])

        if 'structure_features' in batch[0]:
            collated['structure_features'] = torch.stack([item['structure_features'] for item in batch])

        return collated


def load_davis_dataset(data_path: str) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """
    Load DAVIS dataset
    Format: SMILES, Protein Sequence, Kd (dissociation constant)
    """
    # This is a placeholder - actual implementation depends on dataset format
    df = pd.read_csv(data_path)

    # Convert Kd to pKd (negative log)
    if 'Kd' in df.columns:
        df['affinity'] = -np.log10(df['Kd'] * 1e-9)  # Convert nM to M, then to pKd
    elif 'affinity' not in df.columns:
        raise ValueError("Dataset must contain 'Kd' or 'affinity' column")

    # Split into train/val/test
    train_size = int(0.8 * len(df))
    val_size = int(0.1 * len(df))

    train_df = df[:train_size]
    val_df = df[train_size:train_size + val_size]
    test_df = df[train_size + val_size:]

    return train_df, val_df, test_df


def load_bindingdb_dataset(data_path: str) -> pd.DataFrame:
    """
    Load BindingDB dataset
    """
    df = pd.read_csv(data_path)

    # Process affinity values
    # BindingDB typically has IC50, Ki, or Kd values
    if 'IC50' in df.columns:
        df['affinity'] = -np.log10(df['IC50'] * 1e-9)
    elif 'Ki' in df.columns:
        df['affinity'] = -np.log10(df['Ki'] * 1e-9)

    return df


def create_sample_dataset(num_samples: int = 100) -> pd.DataFrame:
    """
    Create a synthetic dataset for testing
    """
    np.random.seed(42)

    # Sample SMILES strings (simplified)
    sample_smiles = [
        'CCO',  # Ethanol
        'CC(=O)O',  # Acetic acid
        'c1ccccc1',  # Benzene
        'CC(C)CC1=CC=C(C=C1)C(C)C(=O)O',  # Ibuprofen
        'CN1C=NC2=C1C(=O)N(C(=O)N2C)C',  # Caffeine
    ]

    # Sample protein sequences (simplified)
    sample_proteins = [
        'MVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHFDLSHGSAQVKGHGKKVADALTNAVAHVDDMPNALSALSDLHAHKLRVDPVNFKLLSHCLLVTLAAHLPAEFTPAVHASLDKFLASVSTVLTSKYR',  # Hemoglobin
        'GSHMETTKVIMGAAGLGIGLATAKALAEAGARVVVTNDFPQLPSPEETVSDLLKEFQKRFGCVDSDFEQTTTAKGLGVPEFTQAWIAAMTKEVSQFEGKVVTDGERILGISSGSSTAAIDCGKLYCITRTVNAAKGVDYNINNS',  # Dehydrogenase
    ]

    data = []
    for i in range(num_samples):
        smiles = np.random.choice(sample_smiles)
        protein = np.random.choice(sample_proteins)
        affinity = np.random.uniform(4.0, 10.0)  # pKd values

        data.append({
            'smiles': smiles,
            'protein_sequence': protein,
            'affinity': affinity
        })

    return pd.DataFrame(data)


def prepare_dataloaders(config, train_df: pd.DataFrame, val_df: pd.DataFrame,
                        test_df: pd.DataFrame) -> Tuple[DataLoader, DataLoader, DataLoader]:
    """
    Prepare train, validation, and test dataloaders
    """
    # Create datasets
    train_dataset = DTIDataset(
        train_df,
        config.SMILES_VOCAB,
        config.PROTEIN_VOCAB,
        config.MAX_DRUG_SEQ_LEN,
        config.MAX_PROTEIN_SEQ_LEN,
        use_pk_features=config.USE_PHARMACOKINETIC,
        use_3d_features=config.USE_3D_STRUCTURE
    )

    val_dataset = DTIDataset(
        val_df,
        config.SMILES_VOCAB,
        config.PROTEIN_VOCAB,
        config.MAX_DRUG_SEQ_LEN,
        config.MAX_PROTEIN_SEQ_LEN,
        use_pk_features=config.USE_PHARMACOKINETIC,
        use_3d_features=config.USE_3D_STRUCTURE
    )

    test_dataset = DTIDataset(
        test_df,
        config.SMILES_VOCAB,
        config.PROTEIN_VOCAB,
        config.MAX_DRUG_SEQ_LEN,
        config.MAX_PROTEIN_SEQ_LEN,
        use_pk_features=config.USE_PHARMACOKINETIC,
        use_3d_features=config.USE_3D_STRUCTURE
    )

    # Create dataloaders
    train_loader = DTIDataLoader(
        train_dataset,
        batch_size=config.BATCH_SIZE,
        shuffle=True,
        num_workers=config.NUM_WORKERS
    ).get_dataloader()

    val_loader = DTIDataLoader(
        val_dataset,
        batch_size=config.BATCH_SIZE,
        shuffle=False,
        num_workers=config.NUM_WORKERS
    ).get_dataloader()

    test_loader = DTIDataLoader(
        test_dataset,
        batch_size=config.BATCH_SIZE,
        shuffle=False,
        num_workers=config.NUM_WORKERS
    ).get_dataloader()

    return train_loader, val_loader, test_loader
