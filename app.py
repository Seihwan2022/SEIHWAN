from flask import Flask, render_template, request, jsonify
from flask_cors import CORS
import requests
from Bio.PDB import PDBParser, PDBIO, Select
from Bio.PDB.Polypeptide import is_aa
import numpy as np
import os
import tempfile
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors
from pyscf import gto, scf, dft
import json
import io

app = Flask(__name__)
CORS(app)

# Create directory for storing PDB files
PDB_DIR = "pdb_files"
os.makedirs(PDB_DIR, exist_ok=True)


def download_pdb(pdb_id):
    """Download PDB file from RCSB PDB database"""
    pdb_id = pdb_id.lower()
    url = f"https://files.rcsb.org/download/{pdb_id}.pdb"

    try:
        response = requests.get(url)
        response.raise_for_status()

        file_path = os.path.join(PDB_DIR, f"{pdb_id}.pdb")
        with open(file_path, 'w') as f:
            f.write(response.text)

        return file_path, response.text
    except requests.exceptions.RequestException as e:
        raise Exception(f"Failed to download PDB {pdb_id}: {str(e)}")


def calculate_distance(atom1, atom2):
    """Calculate Euclidean distance between two atoms"""
    diff = atom1.coord - atom2.coord
    return np.sqrt(np.sum(diff ** 2))


def find_ligands(structure):
    """Find all ligand (HETATM) residues excluding water"""
    ligands = []

    for model in structure:
        for chain in model:
            for residue in chain:
                # HETATM records that are not water
                if residue.id[0].startswith('H_') and residue.resname not in ['HOH', 'WAT']:
                    ligands.append({
                        'chain': chain.id,
                        'resname': residue.resname,
                        'resnum': residue.id[1],
                        'residue': residue
                    })

    return ligands


def find_binding_site(structure, ligand_residue, cutoff=5.0):
    """Find protein residues within cutoff distance of ligand"""
    binding_residues = []

    for model in structure:
        for chain in model:
            for residue in chain:
                # Only consider standard amino acids
                if is_aa(residue, standard=True):
                    for ligand_atom in ligand_residue:
                        for protein_atom in residue:
                            distance = calculate_distance(ligand_atom, protein_atom)

                            if distance <= cutoff:
                                binding_residues.append({
                                    'chain': chain.id,
                                    'resname': residue.resname,
                                    'resnum': residue.id[1],
                                    'residue': residue
                                })
                                break
                        else:
                            continue
                        break

    return binding_residues


def detect_interactions(ligand_residue, binding_residues):
    """Detect various types of interactions between ligand and binding site"""
    interactions = {
        'hydrogen_bonds': [],
        'hydrophobic': [],
        'pi_stacking': [],
        'salt_bridges': []
    }

    # Hydrogen bond donors and acceptors
    h_bond_donors = ['N', 'O']
    h_bond_acceptors = ['O', 'N']

    # Hydrophobic residues
    hydrophobic_residues = ['ALA', 'VAL', 'LEU', 'ILE', 'MET', 'PHE', 'TRP', 'PRO']

    # Aromatic residues for pi-stacking
    aromatic_residues = ['PHE', 'TYR', 'TRP', 'HIS']

    # Charged residues for salt bridges
    positive_residues = ['ARG', 'LYS', 'HIS']
    negative_residues = ['ASP', 'GLU']

    for binding_res_info in binding_residues:
        binding_res = binding_res_info['residue']

        for ligand_atom in ligand_residue:
            for protein_atom in binding_res:
                distance = calculate_distance(ligand_atom, protein_atom)

                # Hydrogen bonds (2.5 - 3.5 Å)
                if 2.5 <= distance <= 3.5:
                    ligand_element = ligand_atom.element
                    protein_element = protein_atom.element

                    if (ligand_element in h_bond_donors and protein_element in h_bond_acceptors) or \
                       (ligand_element in h_bond_acceptors and protein_element in h_bond_donors):
                        interactions['hydrogen_bonds'].append({
                            'ligand_atom': ligand_atom.name,
                            'protein_residue': binding_res_info['resname'],
                            'protein_resnum': binding_res_info['resnum'],
                            'protein_chain': binding_res_info['chain'],
                            'protein_atom': protein_atom.name,
                            'distance': round(distance, 2)
                        })

                # Hydrophobic interactions (3.5 - 5.0 Å)
                if 3.5 <= distance <= 5.0:
                    if binding_res_info['resname'] in hydrophobic_residues:
                        if ligand_atom.element == 'C' and protein_atom.element == 'C':
                            interactions['hydrophobic'].append({
                                'ligand_atom': ligand_atom.name,
                                'protein_residue': binding_res_info['resname'],
                                'protein_resnum': binding_res_info['resnum'],
                                'protein_chain': binding_res_info['chain'],
                                'distance': round(distance, 2)
                            })

                # Pi-stacking (3.5 - 5.5 Å) - simplified detection
                if 3.5 <= distance <= 5.5:
                    if binding_res_info['resname'] in aromatic_residues:
                        interactions['pi_stacking'].append({
                            'ligand_atom': ligand_atom.name,
                            'protein_residue': binding_res_info['resname'],
                            'protein_resnum': binding_res_info['resnum'],
                            'protein_chain': binding_res_info['chain'],
                            'distance': round(distance, 2)
                        })

    # Remove duplicates
    for interaction_type in interactions:
        seen = set()
        unique_interactions = []
        for interaction in interactions[interaction_type]:
            key = (interaction['protein_chain'], interaction['protein_resnum'],
                   interaction['ligand_atom'], interaction.get('protein_atom', ''))
            if key not in seen:
                seen.add(key)
                unique_interactions.append(interaction)
        interactions[interaction_type] = unique_interactions

    return interactions


@app.route('/')
def index():
    """Render main page"""
    return render_template('index.html')


@app.route('/api/load_pdb', methods=['POST'])
def load_pdb():
    """Load PDB structure and analyze ligand interactions"""
    try:
        data = request.json
        pdb_id = data.get('pdb_id', '').strip()

        if not pdb_id:
            return jsonify({'error': 'PDB ID is required'}), 400

        # Download PDB file
        file_path, pdb_content = download_pdb(pdb_id)

        # Parse PDB structure
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure(pdb_id, file_path)

        # Find ligands
        ligands = find_ligands(structure)

        if not ligands:
            return jsonify({
                'pdb_content': pdb_content,
                'message': 'No ligands found in this structure',
                'ligands': []
            })

        # Analyze each ligand
        ligand_analysis = []
        for ligand in ligands:
            binding_site = find_binding_site(structure, ligand['residue'])
            interactions = detect_interactions(ligand['residue'], binding_site)

            ligand_analysis.append({
                'chain': ligand['chain'],
                'resname': ligand['resname'],
                'resnum': ligand['resnum'],
                'binding_site': [
                    {
                        'chain': res['chain'],
                        'resname': res['resname'],
                        'resnum': res['resnum']
                    }
                    for res in binding_site
                ],
                'interactions': interactions
            })

        return jsonify({
            'pdb_content': pdb_content,
            'pdb_id': pdb_id.upper(),
            'ligands': ligand_analysis
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


# ==================== Quantum Chemistry Functions ====================

def smiles_to_mol(smiles):
    """Convert SMILES string to RDKit molecule"""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES string: {smiles}")
    return mol


def mol_to_xyz(mol, optimize=True):
    """Convert RDKit molecule to XYZ format"""
    # Add hydrogens
    mol = Chem.AddHs(mol)

    # Generate 3D coordinates
    AllChem.EmbedMolecule(mol, randomSeed=42)

    # Optimize geometry with MMFF force field
    if optimize:
        AllChem.MMFFOptimizeMolecule(mol, maxIters=200)

    # Get atom coordinates
    conf = mol.GetConformer()
    xyz_lines = []

    for atom in mol.GetAtoms():
        pos = conf.GetAtomPosition(atom.GetIdx())
        symbol = atom.GetSymbol()
        xyz_lines.append(f"{symbol} {pos.x:.6f} {pos.y:.6f} {pos.z:.6f}")

    return "\n".join(xyz_lines), mol


def calculate_quantum_properties(mol, method='HF', basis='sto-3g'):
    """
    Perform quantum chemistry calculations using PySCF

    Parameters:
    - mol: RDKit molecule object
    - method: Calculation method ('HF', 'B3LYP', 'PBE')
    - basis: Basis set ('sto-3g', '6-31g', '6-31g*')

    Returns:
    - Dictionary with energy, HOMO, LUMO, dipole moment, charges
    """
    try:
        # Get XYZ coordinates
        xyz_string, _ = mol_to_xyz(mol, optimize=True)

        # Build PySCF molecule
        atom_string = []
        conf = mol.GetConformer()
        for atom in mol.GetAtoms():
            pos = conf.GetAtomPosition(atom.GetIdx())
            symbol = atom.GetSymbol()
            atom_string.append([symbol, (pos.x, pos.y, pos.z)])

        # Create PySCF molecule
        pyscf_mol = gto.Mole()
        pyscf_mol.atom = atom_string
        pyscf_mol.basis = basis
        pyscf_mol.build()

        # Run calculation based on method
        if method.upper() == 'HF':
            mf = scf.RHF(pyscf_mol)
        elif method.upper() == 'B3LYP':
            mf = dft.RKS(pyscf_mol)
            mf.xc = 'B3LYP'
        elif method.upper() == 'PBE':
            mf = dft.RKS(pyscf_mol)
            mf.xc = 'PBE'
        else:
            mf = scf.RHF(pyscf_mol)

        # Run SCF calculation
        energy = mf.kernel()

        # Get molecular orbital energies
        mo_energy = mf.mo_energy
        mo_occ = mf.mo_occ

        # Find HOMO and LUMO
        occupied_indices = np.where(mo_occ > 0)[0]
        virtual_indices = np.where(mo_occ == 0)[0]

        homo_energy = mo_energy[occupied_indices[-1]] if len(occupied_indices) > 0 else None
        lumo_energy = mo_energy[virtual_indices[0]] if len(virtual_indices) > 0 else None
        homo_lumo_gap = (lumo_energy - homo_energy) if (homo_energy and lumo_energy) else None

        # Calculate dipole moment
        dipole = mf.dip_moment()
        dipole_magnitude = np.linalg.norm(dipole)

        # Mulliken population analysis
        mulliken_charges = mf.mulliken_pop()[1]

        # Prepare atom charges with symbols
        atom_charges = []
        for i, atom in enumerate(mol.GetAtoms()):
            atom_charges.append({
                'atom': atom.GetSymbol(),
                'index': i,
                'charge': float(mulliken_charges[i])
            })

        results = {
            'success': True,
            'method': method.upper(),
            'basis': basis,
            'total_energy': float(energy),
            'total_energy_eV': float(energy * 27.2114),  # Convert to eV
            'homo_energy': float(homo_energy) if homo_energy else None,
            'lumo_energy': float(lumo_energy) if lumo_energy else None,
            'homo_lumo_gap': float(homo_lumo_gap) if homo_lumo_gap else None,
            'homo_lumo_gap_eV': float(homo_lumo_gap * 27.2114) if homo_lumo_gap else None,
            'dipole_moment': {
                'x': float(dipole[0]),
                'y': float(dipole[1]),
                'z': float(dipole[2]),
                'magnitude': float(dipole_magnitude)
            },
            'mulliken_charges': atom_charges,
            'num_electrons': int(pyscf_mol.nelectron),
            'num_atoms': int(pyscf_mol.natm)
        }

        return results

    except Exception as e:
        return {
            'success': False,
            'error': str(e)
        }


def calculate_molecular_properties(mol):
    """Calculate molecular descriptors using RDKit"""
    try:
        return {
            'molecular_weight': Descriptors.MolWt(mol),
            'logP': Descriptors.MolLogP(mol),
            'num_h_donors': Descriptors.NumHDonors(mol),
            'num_h_acceptors': Descriptors.NumHAcceptors(mol),
            'num_rotatable_bonds': Descriptors.NumRotatableBonds(mol),
            'tpsa': Descriptors.TPSA(mol),
            'num_atoms': mol.GetNumAtoms(),
            'num_heavy_atoms': mol.GetNumHeavyAtoms(),
            'num_rings': Descriptors.RingCount(mol),
            'num_aromatic_rings': Descriptors.NumAromaticRings(mol)
        }
    except Exception as e:
        return {'error': str(e)}


# ==================== Quantum Chemistry API Endpoints ====================

@app.route('/api/quantum/calculate', methods=['POST'])
def quantum_calculate():
    """
    Perform quantum chemistry calculations on a molecule

    Request body:
    {
        "smiles": "CCO",  # SMILES string
        "method": "HF",   # HF, B3LYP, PBE
        "basis": "sto-3g" # sto-3g, 6-31g, 6-31g*
    }
    """
    try:
        data = request.json
        smiles = data.get('smiles', '').strip()
        method = data.get('method', 'HF').upper()
        basis = data.get('basis', 'sto-3g').lower()

        if not smiles:
            return jsonify({'error': 'SMILES string is required'}), 400

        # Validate method
        valid_methods = ['HF', 'B3LYP', 'PBE']
        if method not in valid_methods:
            return jsonify({'error': f'Invalid method. Choose from: {valid_methods}'}), 400

        # Validate basis
        valid_basis = ['sto-3g', '6-31g', '6-31g*', '6-31g**', 'cc-pvdz']
        if basis not in valid_basis:
            return jsonify({'error': f'Invalid basis set. Choose from: {valid_basis}'}), 400

        # Convert SMILES to molecule
        mol = smiles_to_mol(smiles)

        # Get XYZ coordinates
        xyz_string, optimized_mol = mol_to_xyz(mol, optimize=True)

        # Calculate molecular properties
        mol_properties = calculate_molecular_properties(optimized_mol)

        # Perform quantum calculations
        quantum_results = calculate_quantum_properties(optimized_mol, method=method, basis=basis)

        if not quantum_results.get('success'):
            return jsonify({
                'error': f"Quantum calculation failed: {quantum_results.get('error')}"
            }), 500

        # Generate MOL block for 3D visualization
        mol_block = Chem.MolToMolBlock(optimized_mol)

        return jsonify({
            'smiles': smiles,
            'canonical_smiles': Chem.MolToSmiles(mol),
            'xyz_coordinates': xyz_string,
            'mol_block': mol_block,
            'molecular_properties': mol_properties,
            'quantum_results': quantum_results
        })

    except ValueError as e:
        return jsonify({'error': str(e)}), 400
    except Exception as e:
        return jsonify({'error': f'Calculation failed: {str(e)}'}), 500


@app.route('/api/quantum/optimize', methods=['POST'])
def quantum_optimize():
    """
    Optimize molecular geometry using quantum chemistry

    Request body:
    {
        "smiles": "CCO",
        "method": "B3LYP",
        "basis": "6-31g"
    }
    """
    try:
        data = request.json
        smiles = data.get('smiles', '').strip()

        if not smiles:
            return jsonify({'error': 'SMILES string is required'}), 400

        # Convert SMILES to molecule
        mol = smiles_to_mol(smiles)

        # Optimize with force field first
        xyz_string, optimized_mol = mol_to_xyz(mol, optimize=True)

        # Generate MOL block
        mol_block = Chem.MolToMolBlock(optimized_mol)

        return jsonify({
            'smiles': smiles,
            'optimized_xyz': xyz_string,
            'mol_block': mol_block,
            'message': 'Geometry optimized using MMFF force field'
        })

    except Exception as e:
        return jsonify({'error': f'Optimization failed: {str(e)}'}), 500


if __name__ == '__main__':
    app.run(debug=True, port=5000)
