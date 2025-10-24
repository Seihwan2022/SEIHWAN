from flask import Flask, render_template, request, jsonify
from flask_cors import CORS
import requests
from Bio.PDB import PDBParser, PDBIO, Select
from Bio.PDB.Polypeptide import is_aa
import numpy as np
import os
import tempfile
import json
from datetime import datetime

# Import lead optimization modules
from modules.lead_optimizer import LeadOptimizer
from modules.molecule_generator import MoleculeGenerator
from modules.admet_predictor import ADMETPredictor
from modules.synthetic_accessibility import SyntheticAccessibilityScorer
from modules.activity_predictor import ActivityPredictor

app = Flask(__name__)
CORS(app)

# Store active optimization jobs
optimization_jobs = {}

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


# ==================== LEAD OPTIMIZATION API ENDPOINTS ====================

@app.route('/optimizer')
def optimizer():
    """Render lead optimizer page"""
    return render_template('optimizer.html')


@app.route('/api/analyze_molecule', methods=['POST'])
def analyze_molecule():
    """Analyze a single molecule for all properties"""
    try:
        data = request.json
        smiles = data.get('smiles', '').strip()

        if not smiles:
            return jsonify({'error': 'SMILES is required'}), 400

        # Initialize predictors
        mol_gen = MoleculeGenerator()
        admet = ADMETPredictor()
        sa_scorer = SyntheticAccessibilityScorer()
        activity = ActivityPredictor()

        # Validate molecule
        mol = mol_gen.smiles_to_mol(smiles)
        if not mol:
            return jsonify({'error': 'Invalid SMILES string'}), 400

        # Calculate all properties
        results = {
            'smiles': smiles,
            'molecular_properties': mol_gen.calculate_molecular_properties(smiles),
            'admet': admet.predict_all(smiles),
            'synthetic_accessibility': sa_scorer.calculate_retrosynthetic_score(smiles),
            'activity': activity.comprehensive_activity_prediction(smiles),
            'qed_score': activity.calculate_qed_score(smiles)
        }

        return jsonify(results)

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/generate_analogs', methods=['POST'])
def generate_analogs():
    """Generate analog molecules"""
    try:
        data = request.json
        smiles = data.get('smiles', '').strip()
        n_analogs = data.get('n_analogs', 10)

        if not smiles:
            return jsonify({'error': 'SMILES is required'}), 400

        mol_gen = MoleculeGenerator()

        # Validate molecule
        mol = mol_gen.smiles_to_mol(smiles)
        if not mol:
            return jsonify({'error': 'Invalid SMILES string'}), 400

        # Generate analogs
        analogs = mol_gen.generate_neighbors(smiles, n_neighbors=n_analogs)

        return jsonify({
            'parent_smiles': smiles,
            'analogs': analogs,
            'count': len(analogs)
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/start_optimization', methods=['POST'])
def start_optimization():
    """Start lead optimization workflow"""
    try:
        data = request.json
        seed_smiles = data.get('seed_molecules', [])

        if not seed_smiles:
            return jsonify({'error': 'At least one seed molecule is required'}), 400

        # Configuration
        config = {
            'population_size': data.get('population_size', 30),
            'n_generations': data.get('n_generations', 5),
            'n_neighbors': data.get('n_neighbors', 5),
            'seed': 42
        }

        # Create optimizer
        optimizer = LeadOptimizer(config)

        # Run optimization (synchronous for now)
        results = optimizer.optimize(seed_smiles)

        # Generate job ID
        job_id = f"opt_{datetime.now().strftime('%Y%m%d_%H%M%S')}"
        optimization_jobs[job_id] = {
            'optimizer': optimizer,
            'results': results,
            'status': 'completed',
            'timestamp': datetime.now().isoformat()
        }

        return jsonify({
            'job_id': job_id,
            'status': 'completed',
            'summary': {
                'total_molecules_evaluated': results['statistics']['total_molecules_evaluated'],
                'unique_molecules': results['statistics']['unique_molecules'],
                'generations_completed': results['statistics']['generations_completed'],
                'best_score': results['top_molecules'][0]['overall_score'] if results['top_molecules'] else 0
            }
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/optimization_results/<job_id>', methods=['GET'])
def get_optimization_results(job_id):
    """Get optimization results"""
    try:
        if job_id not in optimization_jobs:
            return jsonify({'error': 'Job not found'}), 404

        job = optimization_jobs[job_id]
        results = job['results']

        # Return top molecules with details
        return jsonify({
            'job_id': job_id,
            'status': job['status'],
            'timestamp': job['timestamp'],
            'top_molecules': results['top_molecules'][:20],
            'statistics': results['statistics'],
            'configuration': results['configuration']
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/optimization_summary/<job_id>', methods=['GET'])
def get_optimization_summary(job_id):
    """Get optimization summary"""
    try:
        if job_id not in optimization_jobs:
            return jsonify({'error': 'Job not found'}), 404

        job = optimization_jobs[job_id]
        optimizer = job['optimizer']

        summary = optimizer.get_optimization_summary()

        return jsonify({
            'job_id': job_id,
            'summary': summary
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/compare_molecules', methods=['POST'])
def compare_molecules():
    """Compare multiple molecules"""
    try:
        data = request.json
        smiles_list = data.get('smiles_list', [])

        if not smiles_list or len(smiles_list) < 2:
            return jsonify({'error': 'At least 2 molecules required'}), 400

        # Initialize predictors
        mol_gen = MoleculeGenerator()
        admet = ADMETPredictor()
        sa_scorer = SyntheticAccessibilityScorer()
        activity = ActivityPredictor()

        comparisons = []

        for smiles in smiles_list:
            mol = mol_gen.smiles_to_mol(smiles)
            if not mol:
                comparisons.append({
                    'smiles': smiles,
                    'valid': False,
                    'error': 'Invalid SMILES'
                })
                continue

            # Quick analysis
            mol_props = mol_gen.calculate_molecular_properties(smiles)
            admet_results = admet.predict_all(smiles)
            sa_score = sa_scorer.calculate_sa_score(smiles)
            qed = activity.calculate_qed_score(smiles)

            comparisons.append({
                'smiles': smiles,
                'valid': True,
                'molecular_weight': mol_props.get('molecular_weight', 0),
                'logp': mol_props.get('logp', 0),
                'admet_score': admet_results.get('overall_score', 0),
                'sa_score': sa_score,
                'qed_score': qed
            })

        return jsonify({
            'comparisons': comparisons,
            'count': len(comparisons)
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


if __name__ == '__main__':
    app.run(debug=True, port=5000)
