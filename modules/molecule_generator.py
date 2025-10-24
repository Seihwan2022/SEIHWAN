"""
Molecule Generator Module
Generates and transforms molecular structures for lead optimization
"""

import random
from typing import List, Optional, Tuple
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, Lipinski
from rdkit.Chem import BRICS
import numpy as np


class MoleculeGenerator:
    """
    Generates and modifies molecules using various transformation strategies
    """

    def __init__(self, seed: Optional[int] = None):
        """
        Initialize the molecule generator

        Args:
            seed: Random seed for reproducibility
        """
        if seed is not None:
            random.seed(seed)
            np.random.seed(seed)

    def smiles_to_mol(self, smiles: str) -> Optional[Chem.Mol]:
        """
        Convert SMILES string to RDKit molecule object

        Args:
            smiles: SMILES string

        Returns:
            RDKit molecule object or None if invalid
        """
        try:
            mol = Chem.MolFromSmiles(smiles)
            if mol is not None:
                Chem.SanitizeMol(mol)
            return mol
        except:
            return None

    def mol_to_smiles(self, mol: Chem.Mol) -> Optional[str]:
        """
        Convert RDKit molecule to SMILES string

        Args:
            mol: RDKit molecule object

        Returns:
            Canonical SMILES string or None if invalid
        """
        try:
            return Chem.MolToSmiles(mol)
        except:
            return None

    def is_valid_molecule(self, mol: Chem.Mol) -> bool:
        """
        Check if molecule is valid and drug-like

        Args:
            mol: RDKit molecule object

        Returns:
            True if molecule is valid and passes basic filters
        """
        if mol is None:
            return False

        try:
            # Basic Lipinski's Rule of Five
            mw = Descriptors.MolWt(mol)
            logp = Descriptors.MolLogP(mol)
            hbd = Descriptors.NumHDonors(mol)
            hba = Descriptors.NumHAcceptors(mol)

            # Check Lipinski's rules
            if mw > 500 or mw < 150:
                return False
            if logp > 5 or logp < -2:
                return False
            if hbd > 5:
                return False
            if hba > 10:
                return False

            # Check for valid structure
            Chem.SanitizeMol(mol)

            return True
        except:
            return False

    def generate_neighbors(self, smiles: str, n_neighbors: int = 10) -> List[str]:
        """
        Generate neighboring molecules by applying random transformations

        Args:
            smiles: Input SMILES string
            n_neighbors: Number of neighbors to generate

        Returns:
            List of SMILES strings for neighboring molecules
        """
        mol = self.smiles_to_mol(smiles)
        if mol is None:
            return []

        neighbors = []
        transformations = [
            self._add_substituent,
            self._remove_substituent,
            self._replace_atom,
            self._modify_ring,
            self._add_functional_group
        ]

        attempts = 0
        max_attempts = n_neighbors * 10

        while len(neighbors) < n_neighbors and attempts < max_attempts:
            attempts += 1

            # Apply random transformation
            transform_func = random.choice(transformations)
            new_mol = transform_func(mol)

            if new_mol is not None and self.is_valid_molecule(new_mol):
                new_smiles = self.mol_to_smiles(new_mol)
                if new_smiles and new_smiles not in neighbors and new_smiles != smiles:
                    neighbors.append(new_smiles)

        return neighbors

    def _add_substituent(self, mol: Chem.Mol) -> Optional[Chem.Mol]:
        """Add a substituent group to the molecule"""
        try:
            mol_copy = Chem.RWMol(mol)

            # Common substituents
            substituents = ['C', 'CC', 'C(C)C', 'F', 'Cl', 'Br', 'O', 'N', 'CF3', 'OC']
            substituent = random.choice(substituents)

            # Find suitable attachment point
            atoms = [atom for atom in mol_copy.GetAtoms()
                    if atom.GetTotalValence() < atom.GetTotalValence() + 1]

            if not atoms:
                return None

            attach_atom = random.choice(atoms)
            attach_idx = attach_atom.GetIdx()

            # Add substituent
            sub_mol = Chem.MolFromSmiles(substituent)
            if sub_mol is None:
                return None

            combined = Chem.CombineMols(mol_copy, sub_mol)
            combined_rw = Chem.RWMol(combined)

            # Add bond
            combined_rw.AddBond(attach_idx, mol_copy.GetNumAtoms(), Chem.BondType.SINGLE)

            result = combined_rw.GetMol()
            Chem.SanitizeMol(result)
            return result
        except:
            return None

    def _remove_substituent(self, mol: Chem.Mol) -> Optional[Chem.Mol]:
        """Remove a terminal substituent from the molecule"""
        try:
            mol_copy = Chem.RWMol(mol)

            # Find terminal atoms (degree 1)
            terminal_atoms = [atom.GetIdx() for atom in mol_copy.GetAtoms()
                            if atom.GetDegree() == 1 and atom.GetSymbol() != 'H']

            if not terminal_atoms:
                return None

            # Remove random terminal atom
            atom_to_remove = random.choice(terminal_atoms)
            mol_copy.RemoveAtom(atom_to_remove)

            result = mol_copy.GetMol()
            Chem.SanitizeMol(result)
            return result
        except:
            return None

    def _replace_atom(self, mol: Chem.Mol) -> Optional[Chem.Mol]:
        """Replace an atom with a similar one"""
        try:
            mol_copy = Chem.RWMol(mol)

            # Replacement pairs (bioisosteres)
            replacements = {
                'C': ['N', 'O', 'S'],
                'N': ['C', 'O'],
                'O': ['N', 'S'],
                'S': ['O'],
            }

            atoms = [atom for atom in mol_copy.GetAtoms() if atom.GetSymbol() in replacements]
            if not atoms:
                return None

            atom = random.choice(atoms)
            old_symbol = atom.GetSymbol()
            new_symbol = random.choice(replacements[old_symbol])

            atom.SetAtomicNum(Chem.GetPeriodicTable().GetAtomicNumber(new_symbol))

            result = mol_copy.GetMol()
            Chem.SanitizeMol(result)
            return result
        except:
            return None

    def _modify_ring(self, mol: Chem.Mol) -> Optional[Chem.Mol]:
        """Modify ring systems"""
        try:
            # This is a simplified ring modification
            # In practice, you would use more sophisticated methods
            mol_copy = Chem.RWMol(mol)

            ring_info = mol_copy.GetRingInfo()
            rings = ring_info.AtomRings()

            if not rings:
                return None

            # For now, just return a copy
            # More sophisticated ring transformations would be implemented here
            result = mol_copy.GetMol()
            Chem.SanitizeMol(result)
            return result
        except:
            return None

    def _add_functional_group(self, mol: Chem.Mol) -> Optional[Chem.Mol]:
        """Add a functional group"""
        try:
            mol_copy = Chem.RWMol(mol)

            # Common functional groups
            functional_groups = [
                'C(=O)O',  # Carboxylic acid
                'C(=O)N',  # Amide
                'S(=O)(=O)N',  # Sulfonamide
                'C#N',  # Nitrile
                'C(=O)C',  # Ketone
            ]

            fg = random.choice(functional_groups)
            fg_mol = Chem.MolFromSmiles(fg)

            if fg_mol is None:
                return None

            # Find attachment point
            atoms = [atom for atom in mol_copy.GetAtoms()]
            if not atoms:
                return None

            attach_atom = random.choice(atoms)
            attach_idx = attach_atom.GetIdx()

            # Combine molecules
            combined = Chem.CombineMols(mol_copy, fg_mol)
            combined_rw = Chem.RWMol(combined)

            # Add bond
            combined_rw.AddBond(attach_idx, mol_copy.GetNumAtoms(), Chem.BondType.SINGLE)

            result = combined_rw.GetMol()
            Chem.SanitizeMol(result)
            return result
        except:
            return None

    def fragment_and_recombine(self, smiles_list: List[str]) -> List[str]:
        """
        Fragment molecules and recombine fragments to generate new molecules

        Args:
            smiles_list: List of SMILES strings

        Returns:
            List of new SMILES strings
        """
        new_molecules = []

        # Fragment molecules using BRICS
        all_fragments = []
        for smiles in smiles_list:
            mol = self.smiles_to_mol(smiles)
            if mol is not None:
                fragments = BRICS.BRICSDecompose(mol)
                all_fragments.extend(list(fragments))

        if len(all_fragments) < 2:
            return []

        # Recombine fragments
        for _ in range(min(10, len(all_fragments) * 2)):
            try:
                # Select random fragments
                frags = random.sample(all_fragments, min(2, len(all_fragments)))

                # Try to build molecule from fragments
                mols = [self.smiles_to_mol(f) for f in frags]
                mols = [m for m in mols if m is not None]

                if len(mols) >= 2:
                    # Build molecules from fragments
                    built_mols = BRICS.BRICSBuild(mols)
                    for new_mol in built_mols:
                        if self.is_valid_molecule(new_mol):
                            new_smiles = self.mol_to_smiles(new_mol)
                            if new_smiles and new_smiles not in new_molecules:
                                new_molecules.append(new_smiles)
                                if len(new_molecules) >= 10:
                                    return new_molecules
            except:
                continue

        return new_molecules

    def calculate_molecular_properties(self, smiles: str) -> dict:
        """
        Calculate molecular properties

        Args:
            smiles: SMILES string

        Returns:
            Dictionary of molecular properties
        """
        mol = self.smiles_to_mol(smiles)
        if mol is None:
            return {}

        try:
            properties = {
                'molecular_weight': Descriptors.MolWt(mol),
                'logp': Descriptors.MolLogP(mol),
                'hbd': Descriptors.NumHDonors(mol),
                'hba': Descriptors.NumHAcceptors(mol),
                'tpsa': Descriptors.TPSA(mol),
                'rotatable_bonds': Descriptors.NumRotatableBonds(mol),
                'aromatic_rings': Descriptors.NumAromaticRings(mol),
                'num_atoms': mol.GetNumAtoms(),
                'num_heavy_atoms': Lipinski.HeavyAtomCount(mol),
            }
            return properties
        except:
            return {}
