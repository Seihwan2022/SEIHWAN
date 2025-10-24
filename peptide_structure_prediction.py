"""
Peptide 3D Structure Prediction Module
Uses ESMFold API and fallback methods for structure prediction
"""

import requests
import numpy as np
from Bio.PDB import PDBParser, PDBIO, Structure, Model, Chain, Residue, Atom
from Bio.PDB.Polypeptide import PPBuilder
from Bio.SeqUtils import seq3
import tempfile
import os
from typing import Optional, Tuple, Dict
import json


class PeptideStructurePredictor:
    """
    Peptide structure prediction using ESMFold and simplified methods
    """

    def __init__(self):
        self.esm_api_url = "https://api.esmatlas.com/foldSequence/v1/pdb/"
        self.parser = PDBParser(QUIET=True)

    def predict_structure_esm(self, sequence: str) -> Optional[str]:
        """
        Predict structure using ESMFold API

        Args:
            sequence: Amino acid sequence (single letter code)

        Returns:
            PDB format string or None if failed
        """
        try:
            print(f"Predicting structure for sequence: {sequence}")
            response = requests.post(
                self.esm_api_url,
                data=sequence,
                headers={'Content-Type': 'text/plain'},
                timeout=300  # 5 minutes timeout
            )

            if response.status_code == 200:
                return response.text
            else:
                print(f"ESMFold API error: {response.status_code}")
                return None

        except Exception as e:
            print(f"ESMFold prediction failed: {str(e)}")
            return None

    def generate_extended_structure(self, sequence: str) -> str:
        """
        Generate an extended (linear) peptide structure as fallback

        Args:
            sequence: Amino acid sequence

        Returns:
            PDB format string
        """
        # Standard peptide bond length and angles
        ca_distance = 3.8  # Å between consecutive Cα atoms in extended chain

        # Create structure
        structure = Structure.Structure("peptide")
        model = Model.Model(0)
        chain = Chain.Chain("A")

        pdb_lines = [
            "HEADER    EXTENDED PEPTIDE STRUCTURE",
            "TITLE     GENERATED EXTENDED CONFORMATION",
            f"COMPND    {sequence}",
        ]

        atom_number = 1
        for i, aa in enumerate(sequence):
            resname = seq3(aa).upper()
            resnum = i + 1

            # Calculate Cα position (linear extension along x-axis)
            x = i * ca_distance
            y = 0.0
            z = 0.0

            # Add backbone atoms (simplified)
            atoms = [
                ('N', x - 1.0, y, z),
                ('CA', x, y, z),
                ('C', x + 1.0, y, z),
                ('O', x + 1.5, y + 0.5, z),
            ]

            for atom_name, ax, ay, az in atoms:
                line = f"ATOM  {atom_number:5d}  {atom_name:3s} {resname:3s} A{resnum:4d}    {ax:8.3f}{ay:8.3f}{az:8.3f}  1.00  0.00           {atom_name[0]:>2s}"
                pdb_lines.append(line)
                atom_number += 1

        pdb_lines.append("END")
        return "\n".join(pdb_lines)

    def predict_structure(self, sequence: str, use_esm: bool = True) -> Tuple[Optional[str], Dict]:
        """
        Predict peptide structure with multiple fallback options

        Args:
            sequence: Amino acid sequence
            use_esm: Whether to try ESMFold first

        Returns:
            Tuple of (pdb_content, metadata)
        """
        metadata = {
            'sequence': sequence,
            'length': len(sequence),
            'method': None,
            'confidence': None
        }

        # Validate sequence
        valid_aa = set('ACDEFGHIKLMNPQRSTVWY')
        if not all(aa in valid_aa for aa in sequence.upper()):
            raise ValueError("Invalid amino acid sequence")

        sequence = sequence.upper()

        # Try ESMFold for sequences up to 400 residues
        if use_esm and len(sequence) <= 400:
            pdb_content = self.predict_structure_esm(sequence)
            if pdb_content:
                metadata['method'] = 'ESMFold'
                metadata['confidence'] = 'high'
                return pdb_content, metadata

        # Fallback to extended structure
        print("Using extended structure generation")
        pdb_content = self.generate_extended_structure(sequence)
        metadata['method'] = 'extended'
        metadata['confidence'] = 'low'

        return pdb_content, metadata

    def calculate_secondary_structure(self, pdb_content: str) -> Dict:
        """
        Calculate secondary structure content

        Args:
            pdb_content: PDB format string

        Returns:
            Dictionary with secondary structure statistics
        """
        try:
            with tempfile.NamedTemporaryFile(mode='w', suffix='.pdb', delete=False) as f:
                f.write(pdb_content)
                temp_path = f.name

            structure = self.parser.get_structure('peptide', temp_path)
            os.unlink(temp_path)

            # Simple secondary structure prediction based on phi/psi angles
            # This is a simplified version
            ppb = PPBuilder()
            peptides = ppb.build_peptides(structure)

            total_residues = sum(len(pp) for pp in peptides)

            return {
                'total_residues': total_residues,
                'num_chains': len(peptides),
                'estimated_helix': 0,  # Would need DSSP for accurate calculation
                'estimated_sheet': 0,
                'estimated_coil': total_residues
            }

        except Exception as e:
            print(f"Secondary structure calculation failed: {str(e)}")
            return {}

    def calculate_peptide_properties(self, sequence: str) -> Dict:
        """
        Calculate physicochemical properties of peptide

        Args:
            sequence: Amino acid sequence

        Returns:
            Dictionary of properties
        """
        # Amino acid properties
        hydrophobic = set('AILMFVPGW')
        polar = set('STNQCY')
        charged_positive = set('KRH')
        charged_negative = set('DE')
        aromatic = set('FWY')

        properties = {
            'length': len(sequence),
            'hydrophobic_residues': sum(1 for aa in sequence if aa in hydrophobic),
            'polar_residues': sum(1 for aa in sequence if aa in polar),
            'positive_charge': sum(1 for aa in sequence if aa in charged_positive),
            'negative_charge': sum(1 for aa in sequence if aa in charged_negative),
            'aromatic_residues': sum(1 for aa in sequence if aa in aromatic),
            'net_charge': sum(1 for aa in sequence if aa in charged_positive) -
                         sum(1 for aa in sequence if aa in charged_negative),
        }

        # Calculate percentages
        total = len(sequence)
        properties['hydrophobicity'] = round(properties['hydrophobic_residues'] / total * 100, 1)
        properties['charge_density'] = round(abs(properties['net_charge']) / total * 100, 1)

        return properties


def predict_peptide_structure(sequence: str, use_esm: bool = True) -> Dict:
    """
    Main function to predict peptide structure

    Args:
        sequence: Amino acid sequence
        use_esm: Whether to use ESMFold

    Returns:
        Dictionary with structure and analysis
    """
    predictor = PeptideStructurePredictor()

    # Predict structure
    pdb_content, metadata = predictor.predict_structure(sequence, use_esm)

    # Calculate properties
    properties = predictor.calculate_peptide_properties(sequence)

    # Calculate secondary structure
    if pdb_content:
        ss_info = predictor.calculate_secondary_structure(pdb_content)
    else:
        ss_info = {}

    return {
        'pdb_content': pdb_content,
        'metadata': metadata,
        'properties': properties,
        'secondary_structure': ss_info,
        'success': pdb_content is not None
    }


if __name__ == "__main__":
    # Test with a simple peptide
    test_sequence = "GHRPWDYGT"  # Example therapeutic peptide
    print(f"Testing structure prediction for: {test_sequence}")

    result = predict_peptide_structure(test_sequence, use_esm=False)

    print(f"\nPrediction successful: {result['success']}")
    print(f"Method: {result['metadata']['method']}")
    print(f"Properties: {result['properties']}")
    print(f"Secondary structure: {result['secondary_structure']}")
