from flask import Flask, render_template, request, jsonify
from flask_cors import CORS
import requests
from Bio.PDB import PDBParser, PDBIO, Select
from Bio.PDB.Polypeptide import is_aa
import numpy as np
import os
import tempfile
import json

# Import kinase selectivity modules
from kinase_selectivity import (
    KinaseSelectivityPredictor,
    SelectivityOptimizer,
    MolecularDesigner,
    KINASE_DATABASE,
    get_kinase_list
)

app = Flask(__name__)
CORS(app)

# Initialize kinase selectivity system
print("Initializing Kinase Selectivity AI System...")
kinase_predictor = KinaseSelectivityPredictor()
selectivity_optimizer = SelectivityOptimizer(kinase_predictor)
molecular_designer = MolecularDesigner(kinase_predictor)
print("Kinase Selectivity AI System ready!")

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


@app.route('/kinase')
def kinase_selectivity():
    """Render kinase selectivity page"""
    return render_template('kinase_selectivity.html')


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


@app.route('/api/kinase/list', methods=['GET'])
def get_kinases():
    """Get list of available kinases"""
    try:
        kinase_list = get_kinase_list()
        kinase_info = {
            name: {
                'name': KINASE_DATABASE[name]['name'],
                'family': KINASE_DATABASE[name]['family'],
                'therapeutic_area': KINASE_DATABASE[name]['therapeutic_area'],
                'selectivity_importance': KINASE_DATABASE[name]['selectivity_importance']
            }
            for name in kinase_list
        }

        return jsonify({
            'kinases': kinase_info,
            'count': len(kinase_list)
        })
    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/kinase/predict', methods=['POST'])
def predict_selectivity():
    """Predict kinase selectivity for a molecule"""
    try:
        data = request.json
        smiles = data.get('smiles', '').strip()
        target_kinase = data.get('target_kinase', '').strip().upper()

        if not smiles:
            return jsonify({'error': 'SMILES string is required'}), 400

        if not target_kinase:
            return jsonify({'error': 'Target kinase is required'}), 400

        # Predict selectivity
        profile = kinase_predictor.calculate_selectivity_profile(
            smiles, target_kinase, top_k=15
        )

        if profile is None:
            return jsonify({'error': 'Could not analyze molecule. Check SMILES format.'}), 400

        return jsonify(profile)

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/kinase/optimize', methods=['POST'])
def optimize_selectivity():
    """Optimize molecule for selectivity"""
    try:
        data = request.json
        smiles = data.get('smiles', '').strip()
        target_kinase = data.get('target_kinase', '').strip().upper()
        off_targets = data.get('off_targets', [])
        n_iterations = data.get('n_iterations', 3)

        if not smiles:
            return jsonify({'error': 'SMILES string is required'}), 400

        if not target_kinase:
            return jsonify({'error': 'Target kinase is required'}), 400

        # Convert off_targets to uppercase
        off_targets = [k.upper() for k in off_targets] if off_targets else None

        # Optimize
        result = selectivity_optimizer.optimize_selectivity(
            smiles,
            target_kinase,
            off_target_kinases=off_targets,
            n_iterations=min(n_iterations, 5),  # Limit iterations
            n_analogs_per_iteration=10
        )

        return jsonify(result)

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/kinase/design', methods=['POST'])
def design_molecule():
    """Design new molecule with desired selectivity"""
    try:
        data = request.json
        target_kinase = data.get('target_kinase', '').strip().upper()
        off_targets = data.get('off_targets', [])
        n_generations = data.get('n_generations', 5)

        if not target_kinase:
            return jsonify({'error': 'Target kinase is required'}), 400

        # Convert off_targets to uppercase
        off_targets = [k.upper() for k in off_targets] if off_targets else None

        # Design
        result = molecular_designer.design_selective_inhibitor(
            target_kinase,
            off_target_kinases=off_targets,
            n_generations=min(n_generations, 10)  # Limit generations
        )

        return jsonify(result)

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/kinase/suggestions', methods=['POST'])
def get_suggestions():
    """Get modification suggestions for a molecule"""
    try:
        data = request.json
        smiles = data.get('smiles', '').strip()
        target_kinase = data.get('target_kinase', '').strip().upper()
        off_targets = data.get('off_targets', [])

        if not smiles:
            return jsonify({'error': 'SMILES string is required'}), 400

        if not target_kinase:
            return jsonify({'error': 'Target kinase is required'}), 400

        # Convert off_targets to uppercase
        off_targets = [k.upper() for k in off_targets] if off_targets else None

        # Get suggestions
        result = selectivity_optimizer.suggest_modifications(
            smiles,
            target_kinase,
            off_target_kinases=off_targets
        )

        if result is None:
            return jsonify({'error': 'Could not analyze molecule'}), 400

        return jsonify(result)

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/kinase/compare', methods=['POST'])
def compare_molecules():
    """Compare selectivity profiles of multiple molecules"""
    try:
        data = request.json
        smiles_list = data.get('smiles_list', [])
        target_kinase = data.get('target_kinase', '').strip().upper()

        if not smiles_list:
            return jsonify({'error': 'SMILES list is required'}), 400

        if not target_kinase:
            return jsonify({'error': 'Target kinase is required'}), 400

        # Compare
        comparison = kinase_predictor.compare_molecules(smiles_list, target_kinase)

        return jsonify({
            'target_kinase': target_kinase,
            'comparison': comparison.to_dict(orient='records')
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


if __name__ == '__main__':
    app.run(debug=True, port=5000)
