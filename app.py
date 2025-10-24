from flask import Flask, render_template, request, jsonify
from flask_cors import CORS
import requests
from Bio.PDB import PDBParser, PDBIO, Select
from Bio.PDB.Polypeptide import is_aa
import numpy as np
import os
import tempfile
import threading
import time

# Import CPP optimizer modules
from cpp_optimizer.feature_extractor import CPPFeatureExtractor
from cpp_optimizer.prediction_model import CPPPredictionModel
from cpp_optimizer.rl_environment import CPPEnvironment
from cpp_optimizer.rl_agent import CPPAgent
from cpp_optimizer.trainer import CPPTrainer

app = Flask(__name__)
CORS(app)

# Create directories
PDB_DIR = "pdb_files"
MODEL_DIR = "models"
os.makedirs(PDB_DIR, exist_ok=True)
os.makedirs(MODEL_DIR, exist_ok=True)

# Initialize CPP optimizer components
feature_extractor = CPPFeatureExtractor()
cpp_trainer = CPPTrainer(model_dir=MODEL_DIR)

# Global training status
training_status = {
    'is_training': False,
    'progress': 0,
    'status': 'idle',
    'message': ''
}

# Try to load pre-trained models
try:
    cpp_trainer.load_models()
    print("Loaded pre-trained CPP optimization models")
except Exception as e:
    print(f"No pre-trained models found: {e}")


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


# ============================================================================
# CPP OPTIMIZATION ROUTES
# ============================================================================

@app.route('/cpp')
def cpp_optimizer():
    """Render CPP optimizer page"""
    return render_template('cpp_optimizer.html')


@app.route('/api/cpp/predict', methods=['POST'])
def predict_cpp_efficiency():
    """Predict penetration efficiency for a peptide sequence"""
    try:
        data = request.json
        sequence = data.get('sequence', '').strip().upper()

        if not sequence:
            return jsonify({'error': 'Sequence is required'}), 400

        # Validate sequence
        if not feature_extractor.validate_sequence(sequence):
            return jsonify({'error': 'Invalid sequence. Use only standard amino acids.'}), 400

        # Check if model is trained
        if cpp_trainer.prediction_model is None:
            return jsonify({'error': 'Prediction model not trained. Please train the model first.'}), 400

        # Extract features and predict
        features = feature_extractor.extract_all_features(sequence)
        features = features.reshape(1, -1)
        efficiency = cpp_trainer.prediction_model.predict(features)[0, 0]

        # Get physicochemical properties
        props = feature_extractor.calculate_physicochemical_properties(sequence)
        composition = feature_extractor.calculate_composition(sequence)
        patterns = feature_extractor.calculate_sequence_patterns(sequence)

        return jsonify({
            'sequence': sequence,
            'efficiency': float(efficiency),
            'properties': props,
            'composition': composition,
            'patterns': patterns
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/cpp/optimize', methods=['POST'])
def optimize_cpp_sequence():
    """Optimize a peptide sequence using RL agent"""
    try:
        data = request.json
        initial_sequence = data.get('sequence', '').strip().upper()
        n_iterations = data.get('iterations', 100)

        if not initial_sequence:
            return jsonify({'error': 'Initial sequence is required'}), 400

        # Validate sequence
        if not feature_extractor.validate_sequence(initial_sequence):
            return jsonify({'error': 'Invalid sequence. Use only standard amino acids.'}), 400

        # Check if models are trained
        if cpp_trainer.rl_agent is None or cpp_trainer.rl_env is None:
            return jsonify({'error': 'RL agent not trained. Please train the models first.'}), 400

        # Optimize sequence
        result = cpp_trainer.optimize_sequence(initial_sequence, n_iterations)

        return jsonify(result)

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/cpp/analyze', methods=['POST'])
def analyze_cpp_sequence():
    """Comprehensive analysis of a peptide sequence"""
    try:
        data = request.json
        sequence = data.get('sequence', '').strip().upper()

        if not sequence:
            return jsonify({'error': 'Sequence is required'}), 400

        # Validate sequence
        if not feature_extractor.validate_sequence(sequence):
            return jsonify({'error': 'Invalid sequence. Use only standard amino acids.'}), 400

        # Extract all features
        features = feature_extractor.extract_all_features(sequence)
        feature_names = feature_extractor.get_feature_names()

        # Get detailed properties
        props = feature_extractor.calculate_physicochemical_properties(sequence)
        composition = feature_extractor.calculate_composition(sequence)
        charge_dist = feature_extractor.calculate_charge_distribution(sequence)
        patterns = feature_extractor.calculate_sequence_patterns(sequence)

        # Predict efficiency if model is available
        efficiency = None
        if cpp_trainer.prediction_model is not None:
            efficiency_pred = cpp_trainer.prediction_model.predict(features.reshape(1, -1))
            efficiency = float(efficiency_pred[0, 0])

        # Feature importance if model is available
        feature_importance = None
        if cpp_trainer.prediction_model is not None:
            importance = cpp_trainer.prediction_model.get_feature_importance(features.reshape(1, -1))
            feature_importance = {
                name: float(imp) for name, imp in zip(feature_names, importance)
            }

        return jsonify({
            'sequence': sequence,
            'efficiency': efficiency,
            'properties': props,
            'composition': composition,
            'charge_distribution': charge_dist,
            'patterns': patterns,
            'feature_importance': feature_importance
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/cpp/train', methods=['POST'])
def train_models():
    """Train CPP optimization models"""
    global training_status

    if training_status['is_training']:
        return jsonify({'error': 'Training already in progress'}), 400

    try:
        data = request.json
        n_synthetic = data.get('n_synthetic', 500)
        prediction_epochs = data.get('prediction_epochs', 50)
        rl_episodes = data.get('rl_episodes', 500)

        # Start training in background thread
        def train_thread():
            global training_status
            try:
                training_status['is_training'] = True
                training_status['status'] = 'training'
                training_status['message'] = 'Starting training...'

                # Run training pipeline
                results = cpp_trainer.full_training_pipeline(
                    n_synthetic=n_synthetic,
                    prediction_epochs=prediction_epochs,
                    rl_episodes=rl_episodes
                )

                training_status['status'] = 'completed'
                training_status['message'] = 'Training completed successfully'
                training_status['results'] = results

            except Exception as e:
                training_status['status'] = 'error'
                training_status['message'] = str(e)

            finally:
                training_status['is_training'] = False

        thread = threading.Thread(target=train_thread)
        thread.daemon = True
        thread.start()

        return jsonify({
            'message': 'Training started',
            'status': 'training'
        })

    except Exception as e:
        training_status['is_training'] = False
        return jsonify({'error': str(e)}), 500


@app.route('/api/cpp/training_status', methods=['GET'])
def get_training_status():
    """Get current training status"""
    return jsonify(training_status)


@app.route('/api/cpp/models_info', methods=['GET'])
def get_models_info():
    """Get information about loaded models"""
    return jsonify({
        'prediction_model_loaded': cpp_trainer.prediction_model is not None,
        'rl_agent_loaded': cpp_trainer.rl_agent is not None,
        'models_directory': MODEL_DIR
    })


@app.route('/api/cpp/generate_random', methods=['GET'])
def generate_random_sequence():
    """Generate a random peptide sequence"""
    try:
        length = request.args.get('length', default=10, type=int)
        length = max(5, min(30, length))  # Clamp between 5 and 30

        amino_acids = feature_extractor.STANDARD_AAS
        sequence = ''.join(np.random.choice(amino_acids, size=length))

        return jsonify({'sequence': sequence})

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/cpp/known_cpps', methods=['GET'])
def get_known_cpps():
    """Get list of well-known CPP sequences"""
    known_cpps = [
        {
            'name': 'TAT',
            'sequence': 'GRKKRRQRRRPPQ',
            'description': 'HIV-1 TAT protein-derived CPP',
            'type': 'Cationic'
        },
        {
            'name': 'Penetratin',
            'sequence': 'RQIKIWFQNRRMKWKK',
            'description': 'Antennapedia homeodomain-derived CPP',
            'type': 'Amphipathic'
        },
        {
            'name': 'R9',
            'sequence': 'RRRRRRRRR',
            'description': 'Poly-arginine peptide',
            'type': 'Cationic'
        },
        {
            'name': 'R8',
            'sequence': 'RRRRRRRR',
            'description': 'Poly-arginine peptide',
            'type': 'Cationic'
        },
        {
            'name': 'MAP',
            'sequence': 'KLALKLALKALKAALKLA',
            'description': 'Model Amphipathic Peptide',
            'type': 'Amphipathic'
        },
        {
            'name': 'pVEC',
            'sequence': 'LLIILRRRIRKQAHAHSK',
            'description': 'Vascular endothelial-cadherin-derived CPP',
            'type': 'Amphipathic'
        }
    ]

    return jsonify({'cpps': known_cpps})


if __name__ == '__main__':
    app.run(debug=True, port=5000)
