"""
Molecular Feature Extraction Utilities
Supports SMILES processing, molecular fingerprints, graphs, and pharmacokinetic properties
"""

import numpy as np
from typing import List, Dict, Tuple, Optional
try:
    from rdkit import Chem
    from rdkit.Chem import AllChem, Descriptors, Lipinski, Crippen, QED
    from rdkit.Chem import rdMolDescriptors
    RDKIT_AVAILABLE = True
except ImportError:
    RDKIT_AVAILABLE = False
    print("Warning: RDKit not installed. Install with: pip install rdkit")


class MolecularFeatureExtractor:
    """Extract various molecular features from SMILES strings"""

    def __init__(self, morgan_radius: int = 2, morgan_nbits: int = 2048):
        if not RDKIT_AVAILABLE:
            raise ImportError("RDKit is required for molecular feature extraction")

        self.morgan_radius = morgan_radius
        self.morgan_nbits = morgan_nbits

    def smiles_to_mol(self, smiles: str) -> Optional[Chem.Mol]:
        """Convert SMILES string to RDKit molecule object"""
        try:
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                return None
            return mol
        except:
            return None

    def canonicalize_smiles(self, smiles: str) -> Optional[str]:
        """Convert SMILES to canonical form"""
        mol = self.smiles_to_mol(smiles)
        if mol is None:
            return None
        return Chem.MolToSmiles(mol, canonical=True)

    def get_morgan_fingerprint(self, smiles: str) -> Optional[np.ndarray]:
        """
        Generate Morgan (circular) fingerprint
        Similar to ECFP (Extended Connectivity Fingerprints)
        """
        mol = self.smiles_to_mol(smiles)
        if mol is None:
            return None

        fp = AllChem.GetMorganFingerprintAsBitVect(
            mol,
            radius=self.morgan_radius,
            nBits=self.morgan_nbits
        )
        return np.array(fp)

    def get_molecular_descriptors(self, smiles: str) -> Optional[Dict[str, float]]:
        """Calculate basic molecular descriptors"""
        mol = self.smiles_to_mol(smiles)
        if mol is None:
            return None

        descriptors = {
            'molecular_weight': Descriptors.MolWt(mol),
            'logp': Crippen.MolLogP(mol),
            'tpsa': Descriptors.TPSA(mol),
            'num_hba': Lipinski.NumHAcceptors(mol),
            'num_hbd': Lipinski.NumHDonors(mol),
            'num_rotatable_bonds': Lipinski.NumRotatableBonds(mol),
            'num_aromatic_rings': Lipinski.NumAromaticRings(mol),
            'num_heavy_atoms': Lipinski.HeavyAtomCount(mol),
            'num_rings': Lipinski.RingCount(mol),
            'qed': QED.qed(mol),  # Drug-likeness score
        }
        return descriptors

    def get_pharmacokinetic_features(self, smiles: str) -> Optional[np.ndarray]:
        """
        Extract pharmacokinetic-relevant features
        Returns normalized feature vector
        """
        descriptors = self.get_molecular_descriptors(smiles)
        if descriptors is None:
            return None

        # Extract specific features
        features = np.array([
            descriptors['molecular_weight'] / 500.0,  # Normalize by typical drug MW
            (descriptors['logp'] + 5.0) / 10.0,  # Normalize LogP
            descriptors['tpsa'] / 150.0,  # Normalize TPSA
            descriptors['num_hba'] / 10.0,
            descriptors['num_hbd'] / 5.0,
            descriptors['num_rotatable_bonds'] / 10.0,
            descriptors['num_aromatic_rings'] / 5.0,
            descriptors['qed'],  # Already in [0, 1]
        ])

        return features

    def get_atom_features(self, atom: Chem.Atom) -> np.ndarray:
        """
        Get feature vector for a single atom
        Used for graph neural network representations
        """
        features = [
            atom.GetAtomicNum(),  # Atomic number
            atom.GetDegree(),  # Number of bonded neighbors
            atom.GetFormalCharge(),  # Formal charge
            atom.GetHybridization().real,  # Hybridization type
            atom.GetIsAromatic(),  # Aromaticity
            atom.IsInRing(),  # In ring
            atom.GetTotalNumHs(),  # Total hydrogens
        ]
        return np.array(features, dtype=np.float32)

    def get_bond_features(self, bond: Chem.Bond) -> np.ndarray:
        """Get feature vector for a single bond"""
        features = [
            bond.GetBondTypeAsDouble(),  # Bond type (1.0, 2.0, 3.0, 1.5 for aromatic)
            bond.IsInRing(),  # In ring
            bond.GetIsConjugated(),  # Conjugated
        ]
        return np.array(features, dtype=np.float32)

    def smiles_to_graph(self, smiles: str) -> Optional[Dict]:
        """
        Convert SMILES to graph representation
        Returns dict with node features, edge indices, and edge features
        """
        mol = self.smiles_to_mol(smiles)
        if mol is None:
            return None

        # Get atom features
        atom_features = []
        for atom in mol.GetAtoms():
            atom_features.append(self.get_atom_features(atom))
        atom_features = np.array(atom_features, dtype=np.float32)

        # Get edge indices and features
        edge_indices = []
        edge_features = []

        for bond in mol.GetBonds():
            i = bond.GetBeginAtomIdx()
            j = bond.GetEndAtomIdx()

            # Add both directions for undirected graph
            edge_indices.append([i, j])
            edge_indices.append([j, i])

            bond_feat = self.get_bond_features(bond)
            edge_features.append(bond_feat)
            edge_features.append(bond_feat)

        edge_indices = np.array(edge_indices, dtype=np.int64).T
        edge_features = np.array(edge_features, dtype=np.float32)

        return {
            'node_features': atom_features,
            'edge_index': edge_indices,
            'edge_features': edge_features,
            'num_nodes': len(atom_features),
        }

    def get_3d_conformer(self, smiles: str, num_confs: int = 1) -> Optional[np.ndarray]:
        """
        Generate 3D conformer and return atomic coordinates
        """
        mol = self.smiles_to_mol(smiles)
        if mol is None:
            return None

        # Add hydrogens
        mol = Chem.AddHs(mol)

        # Generate 3D conformer
        try:
            AllChem.EmbedMolecule(mol, randomSeed=42)
            AllChem.MMFFOptimizeMolecule(mol)
        except:
            return None

        # Get conformer coordinates
        conf = mol.GetConformer()
        coords = []
        for i in range(mol.GetNumAtoms()):
            pos = conf.GetAtomPosition(i)
            coords.append([pos.x, pos.y, pos.z])

        return np.array(coords, dtype=np.float32)

    def get_3d_distance_matrix(self, smiles: str) -> Optional[np.ndarray]:
        """
        Generate 3D distance matrix between atoms
        """
        coords = self.get_3d_conformer(smiles)
        if coords is None:
            return None

        # Calculate pairwise distances
        num_atoms = len(coords)
        dist_matrix = np.zeros((num_atoms, num_atoms))

        for i in range(num_atoms):
            for j in range(num_atoms):
                dist_matrix[i, j] = np.linalg.norm(coords[i] - coords[j])

        return dist_matrix


class SMILESTokenizer:
    """Tokenizer for SMILES strings"""

    def __init__(self, vocab: Dict[str, int]):
        self.vocab = vocab
        self.reverse_vocab = {v: k for k, v in vocab.items()}

    def tokenize(self, smiles: str, max_length: int = 100) -> List[int]:
        """
        Convert SMILES string to list of token indices
        """
        tokens = []
        i = 0
        while i < len(smiles) and len(tokens) < max_length:
            # Try two-character tokens first (like 'Cl', 'Br')
            if i < len(smiles) - 1:
                two_char = smiles[i:i+2]
                if two_char in self.vocab:
                    tokens.append(self.vocab[two_char])
                    i += 2
                    continue

            # Single character token
            char = smiles[i]
            if char in self.vocab:
                tokens.append(self.vocab[char])
            else:
                tokens.append(self.vocab['<UNK>'])
            i += 1

        # Pad to max_length
        while len(tokens) < max_length:
            tokens.append(self.vocab['<PAD>'])

        return tokens

    def decode(self, tokens: List[int]) -> str:
        """Convert token indices back to SMILES string"""
        smiles = ''
        for token in tokens:
            if token == self.vocab['<PAD>']:
                break
            if token in self.reverse_vocab:
                smiles += self.reverse_vocab[token]
        return smiles


def compute_molecular_similarity(smiles1: str, smiles2: str,
                                  method: str = 'tanimoto') -> Optional[float]:
    """
    Compute similarity between two molecules
    """
    if not RDKIT_AVAILABLE:
        return None

    try:
        mol1 = Chem.MolFromSmiles(smiles1)
        mol2 = Chem.MolFromSmiles(smiles2)

        if mol1 is None or mol2 is None:
            return None

        fp1 = AllChem.GetMorganFingerprintAsBitVect(mol1, 2, nBits=2048)
        fp2 = AllChem.GetMorganFingerprintAsBitVect(mol2, 2, nBits=2048)

        if method == 'tanimoto':
            similarity = Chem.DataStructs.TanimotoSimilarity(fp1, fp2)
        elif method == 'dice':
            similarity = Chem.DataStructs.DiceSimilarity(fp1, fp2)
        else:
            similarity = Chem.DataStructs.TanimotoSimilarity(fp1, fp2)

        return similarity

    except:
        return None
