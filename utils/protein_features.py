"""
Protein Feature Extraction Utilities
Supports sequence processing, 3D structure features, and binding site analysis
"""

import numpy as np
from typing import List, Dict, Tuple, Optional
from Bio.PDB import PDBParser, NeighborSearch, Selection
from Bio.PDB.Polypeptide import is_aa, three_to_one
import warnings
warnings.filterwarnings('ignore')


class ProteinFeatureExtractor:
    """Extract various protein features from sequences and 3D structures"""

    # Amino acid properties
    AA_PROPERTIES = {
        'A': [0.0, 0.0, 0.0, 0.0, 1.0],  # Alanine: small, hydrophobic
        'C': [0.0, 0.0, 1.0, 0.0, 0.0],  # Cysteine: sulfur-containing
        'D': [1.0, 0.0, 0.0, 0.0, 0.0],  # Aspartic acid: acidic
        'E': [1.0, 0.0, 0.0, 0.0, 0.0],  # Glutamic acid: acidic
        'F': [0.0, 0.0, 0.0, 1.0, 0.0],  # Phenylalanine: aromatic
        'G': [0.0, 0.0, 0.0, 0.0, 1.0],  # Glycine: small
        'H': [0.0, 1.0, 0.0, 1.0, 0.0],  # Histidine: basic, aromatic
        'I': [0.0, 0.0, 0.0, 0.0, 1.0],  # Isoleucine: hydrophobic
        'K': [0.0, 1.0, 0.0, 0.0, 0.0],  # Lysine: basic
        'L': [0.0, 0.0, 0.0, 0.0, 1.0],  # Leucine: hydrophobic
        'M': [0.0, 0.0, 1.0, 0.0, 0.0],  # Methionine: sulfur-containing
        'N': [0.0, 0.0, 0.0, 0.0, 0.0],  # Asparagine: polar
        'P': [0.0, 0.0, 0.0, 0.0, 0.0],  # Proline: unique structure
        'Q': [0.0, 0.0, 0.0, 0.0, 0.0],  # Glutamine: polar
        'R': [0.0, 1.0, 0.0, 0.0, 0.0],  # Arginine: basic
        'S': [0.0, 0.0, 0.0, 0.0, 1.0],  # Serine: small, polar
        'T': [0.0, 0.0, 0.0, 0.0, 0.0],  # Threonine: polar
        'V': [0.0, 0.0, 0.0, 0.0, 1.0],  # Valine: hydrophobic
        'W': [0.0, 0.0, 0.0, 1.0, 0.0],  # Tryptophan: aromatic
        'Y': [0.0, 0.0, 0.0, 1.0, 0.0],  # Tyrosine: aromatic
        'X': [0.0, 0.0, 0.0, 0.0, 0.0],  # Unknown
    }

    # Properties: [acidic, basic, sulfur, aromatic, hydrophobic]

    def __init__(self):
        self.pdb_parser = PDBParser(QUIET=True)

    def sequence_to_features(self, sequence: str) -> np.ndarray:
        """
        Convert protein sequence to feature matrix
        Each amino acid is represented by its properties
        """
        features = []
        for aa in sequence:
            aa = aa.upper()
            if aa in self.AA_PROPERTIES:
                features.append(self.AA_PROPERTIES[aa])
            else:
                features.append(self.AA_PROPERTIES['X'])

        return np.array(features, dtype=np.float32)

    def extract_3d_features_from_pdb(self, pdb_file: str,
                                      chain_id: Optional[str] = None) -> Dict:
        """
        Extract 3D structural features from PDB file
        """
        structure = self.pdb_parser.get_structure('protein', pdb_file)
        model = structure[0]

        if chain_id:
            chain = model[chain_id]
            residues = list(chain.get_residues())
        else:
            residues = list(Selection.unfold_entities(model, 'R'))

        # Filter only amino acids
        residues = [r for r in residues if is_aa(r)]

        # Extract features
        features = {
            'sequence': self._get_sequence_from_residues(residues),
            'ca_coords': self._get_ca_coordinates(residues),
            'residue_coords': self._get_residue_centers(residues),
            'secondary_structure': self._predict_secondary_structure(residues),
            'surface_accessibility': self._estimate_surface_accessibility(residues),
        }

        return features

    def _get_sequence_from_residues(self, residues: List) -> str:
        """Extract sequence from residue list"""
        sequence = ''
        for residue in residues:
            try:
                aa = three_to_one(residue.get_resname())
                sequence += aa
            except:
                sequence += 'X'
        return sequence

    def _get_ca_coordinates(self, residues: List) -> np.ndarray:
        """Get C-alpha coordinates"""
        coords = []
        for residue in residues:
            if 'CA' in residue:
                ca = residue['CA']
                coords.append(ca.get_coord())
            else:
                coords.append([0.0, 0.0, 0.0])
        return np.array(coords, dtype=np.float32)

    def _get_residue_centers(self, residues: List) -> np.ndarray:
        """Get geometric center of each residue"""
        centers = []
        for residue in residues:
            atoms = [atom for atom in residue.get_atoms()]
            if atoms:
                coords = np.array([atom.get_coord() for atom in atoms])
                center = coords.mean(axis=0)
                centers.append(center)
            else:
                centers.append([0.0, 0.0, 0.0])
        return np.array(centers, dtype=np.float32)

    def _predict_secondary_structure(self, residues: List) -> np.ndarray:
        """
        Simple secondary structure prediction based on backbone angles
        Returns one-hot encoded: [helix, sheet, coil]
        """
        # Simplified - in practice, use DSSP
        ss_features = []
        for _ in residues:
            # Default to coil [0, 0, 1]
            ss_features.append([0.0, 0.0, 1.0])
        return np.array(ss_features, dtype=np.float32)

    def _estimate_surface_accessibility(self, residues: List) -> np.ndarray:
        """
        Estimate surface accessibility based on neighbor count
        More neighbors = less accessible (buried)
        """
        coords = self._get_ca_coordinates(residues)
        accessibility = []

        for i, coord in enumerate(coords):
            # Count neighbors within 10 Angstrom
            distances = np.linalg.norm(coords - coord, axis=1)
            num_neighbors = np.sum((distances > 0) & (distances < 10.0))

            # Normalize: fewer neighbors = more accessible
            acc = max(0.0, 1.0 - num_neighbors / 20.0)
            accessibility.append(acc)

        return np.array(accessibility, dtype=np.float32)

    def get_distance_matrix(self, coords: np.ndarray) -> np.ndarray:
        """
        Calculate pairwise distance matrix from coordinates
        """
        n = len(coords)
        dist_matrix = np.zeros((n, n), dtype=np.float32)

        for i in range(n):
            for j in range(n):
                dist_matrix[i, j] = np.linalg.norm(coords[i] - coords[j])

        return dist_matrix

    def get_contact_map(self, coords: np.ndarray, threshold: float = 8.0) -> np.ndarray:
        """
        Generate binary contact map
        1 if residues are within threshold distance, 0 otherwise
        """
        dist_matrix = self.get_distance_matrix(coords)
        contact_map = (dist_matrix < threshold).astype(np.float32)
        return contact_map

    def extract_binding_site_features(self, pdb_file: str,
                                       ligand_coords: np.ndarray,
                                       distance_cutoff: float = 5.0) -> Dict:
        """
        Extract features of the binding site near ligand
        """
        structure = self.pdb_parser.get_structure('protein', pdb_file)
        model = structure[0]

        # Get all atoms
        atoms = list(model.get_atoms())

        # Build neighbor search
        ns = NeighborSearch(atoms)

        # Find binding site residues
        binding_site_residues = set()

        for lig_coord in ligand_coords:
            nearby_atoms = ns.search(lig_coord, distance_cutoff, level='R')
            for residue in nearby_atoms:
                if is_aa(residue):
                    binding_site_residues.add(residue)

        binding_site_residues = list(binding_site_residues)

        # Extract features
        features = {
            'num_residues': len(binding_site_residues),
            'residues': [r.get_resname() for r in binding_site_residues],
            'sequence': self._get_sequence_from_residues(binding_site_residues),
            'coords': self._get_ca_coordinates(binding_site_residues),
        }

        return features

    def compute_residue_graph(self, coords: np.ndarray,
                               distance_threshold: float = 8.0) -> Tuple[np.ndarray, np.ndarray]:
        """
        Create residue-level graph representation
        Returns edge indices and edge features (distances)
        """
        n = len(coords)
        edge_indices = []
        edge_features = []

        for i in range(n):
            for j in range(i + 1, n):
                dist = np.linalg.norm(coords[i] - coords[j])

                if dist < distance_threshold:
                    # Add both directions
                    edge_indices.append([i, j])
                    edge_indices.append([j, i])

                    # Edge feature: normalized distance
                    edge_feat = np.array([dist / distance_threshold])
                    edge_features.append(edge_feat)
                    edge_features.append(edge_feat)

        edge_indices = np.array(edge_indices, dtype=np.int64).T
        edge_features = np.array(edge_features, dtype=np.float32)

        return edge_indices, edge_features


class ProteinSequenceTokenizer:
    """Tokenizer for protein sequences"""

    def __init__(self, vocab: Dict[str, int]):
        self.vocab = vocab
        self.reverse_vocab = {v: k for k, v in vocab.items()}

    def tokenize(self, sequence: str, max_length: int = 1000) -> List[int]:
        """
        Convert protein sequence to list of token indices
        """
        tokens = []
        for aa in sequence.upper():
            if aa in self.vocab:
                tokens.append(self.vocab[aa])
            else:
                tokens.append(self.vocab['<UNK>'])

            if len(tokens) >= max_length:
                break

        # Pad to max_length
        while len(tokens) < max_length:
            tokens.append(self.vocab['<PAD>'])

        return tokens

    def decode(self, tokens: List[int]) -> str:
        """Convert token indices back to sequence"""
        sequence = ''
        for token in tokens:
            if token == self.vocab['<PAD>']:
                break
            if token in self.reverse_vocab:
                sequence += self.reverse_vocab[token]
        return sequence


def compute_sequence_identity(seq1: str, seq2: str) -> float:
    """
    Compute sequence identity between two protein sequences
    """
    if len(seq1) != len(seq2):
        min_len = min(len(seq1), len(seq2))
        seq1 = seq1[:min_len]
        seq2 = seq2[:min_len]

    if len(seq1) == 0:
        return 0.0

    matches = sum(a == b for a, b in zip(seq1, seq2))
    return matches / len(seq1)


def extract_motifs(sequence: str, motif_length: int = 3) -> List[str]:
    """
    Extract k-mer motifs from protein sequence
    """
    motifs = []
    for i in range(len(sequence) - motif_length + 1):
        motifs.append(sequence[i:i + motif_length])
    return motifs
