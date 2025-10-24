from flask import Flask, render_template, request, jsonify
from flask_cors import CORS
import requests
from Bio.PDB import PDBParser, PDBIO, Select
from Bio.PDB.Polypeptide import is_aa
import numpy as np
import os
import tempfile
import sys

# Add project root to path for imports
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from models.target_predictor import ClinicalSuccessPredictor
from models.priority_optimizer import TargetPriorityOptimizer, ValidationConstraints

app = Flask(__name__)
CORS(app)

# Create directory for storing PDB files
PDB_DIR = "pdb_files"
os.makedirs(PDB_DIR, exist_ok=True)

# Load trained model for target prediction
MODEL_PATH = "data/trained_model.pkl"
predictor = None

def load_predictor():
    """Load the trained predictor model."""
    global predictor
    if predictor is None and os.path.exists(MODEL_PATH):
        try:
            predictor = ClinicalSuccessPredictor()
            predictor.load_model(MODEL_PATH)
            print(f"Model loaded successfully from {MODEL_PATH}")
        except Exception as e:
            print(f"Error loading model: {e}")
    return predictor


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


@app.route('/api/predict_target', methods=['POST'])
def predict_target():
    """Predict clinical success probability for a single target."""
    try:
        # Load predictor
        pred = load_predictor()
        if pred is None:
            return jsonify({
                'error': 'Model not loaded. Please train the model first.'
            }), 500

        # Get target data
        data = request.json
        target_data = data.get('target', {})

        if not target_data:
            return jsonify({'error': 'Target data is required'}), 400

        # Make prediction
        result = pred.predict_single_target(target_data)

        return jsonify({
            'success': True,
            'prediction': result
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/predict_batch', methods=['POST'])
def predict_batch():
    """Predict clinical success probability for multiple targets."""
    try:
        # Load predictor
        pred = load_predictor()
        if pred is None:
            return jsonify({
                'error': 'Model not loaded. Please train the model first.'
            }), 500

        # Get targets data
        data = request.json
        targets = data.get('targets', [])

        if not targets:
            return jsonify({'error': 'Targets list is required'}), 400

        # Make predictions
        results = pred.predict_batch(targets)

        return jsonify({
            'success': True,
            'predictions': results,
            'count': len(results)
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/optimize_priorities', methods=['POST'])
def optimize_priorities():
    """Optimize target validation priorities."""
    try:
        # Load predictor
        pred = load_predictor()
        if pred is None:
            return jsonify({
                'error': 'Model not loaded. Please train the model first.'
            }), 500

        # Get request data
        data = request.json
        targets = data.get('targets', [])
        optimize_for = data.get('optimize_for', 'balanced')
        constraints = data.get('constraints', {})

        if not targets:
            return jsonify({'error': 'Targets list is required'}), 400

        # Make predictions first
        predictions = pred.predict_batch(targets)

        # Merge predictions with target data
        targets_with_predictions = []
        for i, target in enumerate(targets):
            target_copy = target.copy()
            target_copy['success_probability'] = predictions[i]['success_probability']
            targets_with_predictions.append(target_copy)

        # Create optimizer with constraints
        validation_constraints = ValidationConstraints(**constraints) if constraints else None
        optimizer = TargetPriorityOptimizer(constraints=validation_constraints)

        # Optimize priorities
        priorities = optimizer.optimize_priorities(
            targets_with_predictions,
            optimize_for=optimize_for
        )

        # Generate portfolio metrics
        portfolio_metrics = optimizer.calculate_portfolio_metrics()

        # Export to JSON format
        priority_list = optimizer.export_priorities_to_json()

        return jsonify({
            'success': True,
            'priorities': priority_list,
            'portfolio_metrics': portfolio_metrics,
            'optimization_strategy': optimize_for
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/validation_schedule', methods=['POST'])
def validation_schedule():
    """Generate validation schedule for prioritized targets."""
    try:
        # Load predictor
        pred = load_predictor()
        if pred is None:
            return jsonify({
                'error': 'Model not loaded. Please train the model first.'
            }), 500

        # Get request data
        data = request.json
        targets = data.get('targets', [])
        optimize_for = data.get('optimize_for', 'balanced')
        constraints = data.get('constraints', {})

        if not targets:
            return jsonify({'error': 'Targets list is required'}), 400

        # Make predictions
        predictions = pred.predict_batch(targets)

        # Merge predictions with target data
        targets_with_predictions = []
        for i, target in enumerate(targets):
            target_copy = target.copy()
            target_copy['success_probability'] = predictions[i]['success_probability']
            targets_with_predictions.append(target_copy)

        # Create optimizer and optimize
        validation_constraints = ValidationConstraints(**constraints) if constraints else None
        optimizer = TargetPriorityOptimizer(constraints=validation_constraints)
        priorities = optimizer.optimize_priorities(
            targets_with_predictions,
            optimize_for=optimize_for
        )

        # Generate schedule
        schedule_df = optimizer.generate_validation_schedule()

        # Convert to JSON-friendly format
        schedule = schedule_df.to_dict('records')

        return jsonify({
            'success': True,
            'schedule': schedule,
            'total_targets': len(schedule)
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/model_info', methods=['GET'])
def model_info():
    """Get information about the trained model."""
    try:
        # Load predictor
        pred = load_predictor()
        if pred is None:
            return jsonify({
                'error': 'Model not loaded. Please train the model first.'
            }), 500

        # Get model info
        info = pred.get_model_info()

        return jsonify({
            'success': True,
            'model_info': info
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


if __name__ == '__main__':
    # Load model on startup
    load_predictor()
    app.run(debug=True, port=5000)
