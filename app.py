from flask import Flask, render_template, request, jsonify
from flask_cors import CORS
import requests
from Bio.PDB import PDBParser, PDBIO, Select
from Bio.PDB.Polypeptide import is_aa
import numpy as np
import os
import tempfile
import torch

# Import DTI model components
from config.model_config import ModelConfig
from models.dti_model import create_model
from utils.molecular_features import MolecularFeatureExtractor, SMILESTokenizer
from utils.protein_features import ProteinSequenceTokenizer

app = Flask(__name__)
CORS(app)

# Create directory for storing PDB files
PDB_DIR = "pdb_files"
os.makedirs(PDB_DIR, exist_ok=True)

# Initialize DTI model (lazy loading)
dti_model = None
model_config = None
smiles_tokenizer = None
protein_tokenizer = None
mol_extractor = None


def initialize_dti_model():
    """Initialize the DTI prediction model"""
    global dti_model, model_config, smiles_tokenizer, protein_tokenizer, mol_extractor

    if dti_model is not None:
        return

    try:
        # Load configuration
        model_config = ModelConfig()

        # Initialize tokenizers
        smiles_tokenizer = SMILESTokenizer(model_config.SMILES_VOCAB)
        protein_tokenizer = ProteinSequenceTokenizer(model_config.PROTEIN_VOCAB)

        # Initialize feature extractor
        mol_extractor = MolecularFeatureExtractor()

        # Create model
        device = 'cuda' if torch.cuda.is_available() else 'cpu'
        model_config.DEVICE = device

        dti_model = create_model(model_config)
        dti_model.to(device)
        dti_model.eval()

        # Try to load trained weights if available
        checkpoint_path = os.path.join(model_config.CHECKPOINT_DIR, 'best_model.pt')
        if os.path.exists(checkpoint_path):
            checkpoint = torch.load(checkpoint_path, map_location=device)
            dti_model.load_state_dict(checkpoint['model_state_dict'])
            print(f"Loaded trained model from {checkpoint_path}")
        else:
            print("Warning: No trained model found. Using randomly initialized weights.")

    except Exception as e:
        print(f"Error initializing DTI model: {e}")
        import traceback
        traceback.print_exc()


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


@app.route('/api/predict_affinity', methods=['POST'])
def predict_affinity():
    """Predict drug-target binding affinity using the DTI model"""
    try:
        # Initialize model if not already done
        initialize_dti_model()

        if dti_model is None:
            return jsonify({'error': 'Model not initialized'}), 500

        data = request.json
        smiles = data.get('smiles', '').strip()
        protein_sequence = data.get('protein_sequence', '').strip()

        if not smiles or not protein_sequence:
            return jsonify({'error': 'Both SMILES and protein sequence are required'}), 400

        # Canonicalize SMILES
        canonical_smiles = mol_extractor.canonicalize_smiles(smiles)
        if canonical_smiles is None:
            return jsonify({'error': 'Invalid SMILES string'}), 400

        # Prepare input
        device = model_config.DEVICE

        # Tokenize
        drug_tokens = smiles_tokenizer.tokenize(canonical_smiles, model_config.MAX_DRUG_SEQ_LEN)
        protein_tokens = protein_tokenizer.tokenize(protein_sequence, model_config.MAX_PROTEIN_SEQ_LEN)

        # Create masks
        drug_mask = [1 if t != 0 else 0 for t in drug_tokens]
        protein_mask = [1 if t != 0 else 0 for t in protein_tokens]

        # Prepare batch
        batch = {
            'drug_tokens': torch.tensor([drug_tokens], dtype=torch.long).to(device),
            'protein_tokens': torch.tensor([protein_tokens], dtype=torch.long).to(device),
            'drug_mask': torch.tensor([drug_mask], dtype=torch.float).to(device),
            'protein_mask': torch.tensor([protein_mask], dtype=torch.float).to(device),
        }

        # Add pharmacokinetic features if enabled
        if model_config.USE_PHARMACOKINETIC:
            pk_features = mol_extractor.get_pharmacokinetic_features(canonical_smiles)
            if pk_features is not None:
                batch['pk_features'] = torch.tensor([pk_features], dtype=torch.float).to(device)
            else:
                batch['pk_features'] = torch.zeros((1, len(model_config.PK_FEATURES)), dtype=torch.float).to(device)

        # Add 3D structure features if enabled
        if model_config.USE_3D_STRUCTURE:
            fingerprint = mol_extractor.get_morgan_fingerprint(canonical_smiles)
            if fingerprint is not None:
                batch['structure_features'] = torch.tensor([fingerprint[:100]], dtype=torch.float).to(device)
            else:
                batch['structure_features'] = torch.zeros((1, 100), dtype=torch.float).to(device)

        # Predict
        with torch.no_grad():
            affinity = dti_model(batch)
            affinity_value = affinity.item()

        # Get molecular properties
        mol_descriptors = mol_extractor.get_molecular_descriptors(canonical_smiles)

        # Calculate binding strength category
        if affinity_value >= 9.0:
            binding_strength = "Very Strong"
        elif affinity_value >= 7.0:
            binding_strength = "Strong"
        elif affinity_value >= 5.0:
            binding_strength = "Moderate"
        else:
            binding_strength = "Weak"

        # Prepare response
        response = {
            'affinity': round(affinity_value, 3),
            'affinity_unit': 'pKd',
            'binding_strength': binding_strength,
            'canonical_smiles': canonical_smiles,
            'protein_length': len(protein_sequence),
            'molecular_properties': {
                'molecular_weight': round(mol_descriptors['molecular_weight'], 2) if mol_descriptors else None,
                'logp': round(mol_descriptors['logp'], 2) if mol_descriptors else None,
                'tpsa': round(mol_descriptors['tpsa'], 2) if mol_descriptors else None,
                'num_hba': mol_descriptors['num_hba'] if mol_descriptors else None,
                'num_hbd': mol_descriptors['num_hbd'] if mol_descriptors else None,
                'qed': round(mol_descriptors['qed'], 3) if mol_descriptors else None,
            },
            'notes': {
                'pKd_explanation': 'pKd = -log10(Kd), where Kd is the dissociation constant',
                'interpretation': 'Higher pKd values indicate stronger binding',
                'typical_range': '4-12 (most drugs are 5-10)'
            }
        }

        return jsonify(response)

    except Exception as e:
        import traceback
        traceback.print_exc()
        return jsonify({'error': str(e)}), 500


@app.route('/api/batch_predict', methods=['POST'])
def batch_predict():
    """Batch prediction for multiple drug-target pairs"""
    try:
        initialize_dti_model()

        if dti_model is None:
            return jsonify({'error': 'Model not initialized'}), 500

        data = request.json
        pairs = data.get('pairs', [])

        if not pairs:
            return jsonify({'error': 'No drug-target pairs provided'}), 400

        results = []
        for idx, pair in enumerate(pairs):
            smiles = pair.get('smiles', '').strip()
            protein_sequence = pair.get('protein_sequence', '').strip()

            if not smiles or not protein_sequence:
                results.append({
                    'index': idx,
                    'error': 'Missing SMILES or protein sequence'
                })
                continue

            try:
                # Canonicalize SMILES
                canonical_smiles = mol_extractor.canonicalize_smiles(smiles)
                if canonical_smiles is None:
                    results.append({
                        'index': idx,
                        'error': 'Invalid SMILES'
                    })
                    continue

                # Prepare input
                device = model_config.DEVICE

                drug_tokens = smiles_tokenizer.tokenize(canonical_smiles, model_config.MAX_DRUG_SEQ_LEN)
                protein_tokens = protein_tokenizer.tokenize(protein_sequence, model_config.MAX_PROTEIN_SEQ_LEN)

                drug_mask = [1 if t != 0 else 0 for t in drug_tokens]
                protein_mask = [1 if t != 0 else 0 for t in protein_tokens]

                batch = {
                    'drug_tokens': torch.tensor([drug_tokens], dtype=torch.long).to(device),
                    'protein_tokens': torch.tensor([protein_tokens], dtype=torch.long).to(device),
                    'drug_mask': torch.tensor([drug_mask], dtype=torch.float).to(device),
                    'protein_mask': torch.tensor([protein_mask], dtype=torch.float).to(device),
                }

                # Add optional features
                if model_config.USE_PHARMACOKINETIC:
                    pk_features = mol_extractor.get_pharmacokinetic_features(canonical_smiles)
                    if pk_features is not None:
                        batch['pk_features'] = torch.tensor([pk_features], dtype=torch.float).to(device)

                # Predict
                with torch.no_grad():
                    affinity = dti_model(batch)
                    affinity_value = affinity.item()

                results.append({
                    'index': idx,
                    'smiles': canonical_smiles,
                    'affinity': round(affinity_value, 3),
                    'affinity_unit': 'pKd'
                })

            except Exception as e:
                results.append({
                    'index': idx,
                    'error': str(e)
                })

        return jsonify({'results': results})

    except Exception as e:
        return jsonify({'error': str(e)}), 500


if __name__ == '__main__':
    app.run(debug=True, port=5000)
