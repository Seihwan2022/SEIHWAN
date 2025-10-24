from flask import Flask, render_template, request, jsonify
from flask_cors import CORS
import requests
from Bio.PDB import PDBParser, PDBIO, Select
from Bio.PDB.Polypeptide import is_aa
import numpy as np
import os
import tempfile

# Import hybrid model components
from hybrid_model import HybridAffinityPredictor
from fep_calculator import FEPCalculator, estimate_binding_affinity_from_interactions

app = Flask(__name__)
CORS(app)

# Initialize hybrid predictor
hybrid_predictor = HybridAffinityPredictor()
fep_calculator = FEPCalculator()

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


@app.route('/api/predict_affinity', methods=['POST'])
def predict_affinity():
    """
    Predict binding affinity using hybrid FEP + AI model
    """
    try:
        data = request.json
        pdb_id = data.get('pdb_id', '').strip()
        ligand_index = data.get('ligand_index', 0)
        method = data.get('method', 'hybrid')  # 'hybrid', 'fep', 'ml', or 'consensus'

        if not pdb_id:
            return jsonify({'error': 'PDB ID is required'}), 400

        # Load PDB structure
        file_path = os.path.join(PDB_DIR, f"{pdb_id.lower()}.pdb")

        if not os.path.exists(file_path):
            # Download if not cached
            file_path, _ = download_pdb(pdb_id)

        # Parse structure
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure(pdb_id, file_path)

        # Find ligands
        ligands = find_ligands(structure)

        if not ligands or ligand_index >= len(ligands):
            return jsonify({'error': 'Ligand not found'}), 404

        # Get specific ligand
        ligand = ligands[ligand_index]
        ligand_residue = ligand['residue']

        # Analyze binding site and interactions
        binding_site = find_binding_site(structure, ligand_residue)
        interactions = detect_interactions(ligand_residue, binding_site)

        # Predict affinity based on method
        if method == 'hybrid' or method == 'consensus':
            result = hybrid_predictor.predict_with_consensus(
                interactions,
                binding_site,
                ligand_residue,
                structure
            )

            # Add explanation
            if method == 'hybrid':
                hybrid_only = result['methods']['hybrid']
                explanation = hybrid_predictor.explain_prediction(hybrid_only)
                result['explanation'] = explanation

        elif method == 'fep':
            ligand_atoms = list(ligand_residue.get_atoms())
            result = fep_calculator.calculate_binding_free_energy(
                interactions,
                binding_site,
                ligand_atoms
            )
            result['method'] = 'FEP (MM-GBSA)'

        elif method == 'ml':
            result = hybrid_predictor.predict_binding_affinity(
                interactions,
                binding_site,
                ligand_residue,
                structure,
                return_components=False
            )
            result['method'] = 'Machine Learning'

        else:
            return jsonify({'error': 'Invalid method'}), 400

        # Add ligand info
        result['ligand'] = {
            'chain': ligand['chain'],
            'resname': ligand['resname'],
            'resnum': ligand['resnum']
        }

        # Add interaction summary
        result['interaction_summary'] = {
            'n_hbonds': len(interactions.get('hydrogen_bonds', [])),
            'n_hydrophobic': len(interactions.get('hydrophobic', [])),
            'n_pi_stacking': len(interactions.get('pi_stacking', [])),
            'n_salt_bridges': len(interactions.get('salt_bridges', [])),
            'n_binding_residues': len(binding_site)
        }

        return jsonify(result)

    except Exception as e:
        import traceback
        traceback.print_exc()
        return jsonify({'error': str(e)}), 500


@app.route('/api/compare_ligands', methods=['POST'])
def compare_ligands():
    """
    Compare binding affinity predictions for multiple ligands
    """
    try:
        data = request.json
        pdb_id = data.get('pdb_id', '').strip()

        if not pdb_id:
            return jsonify({'error': 'PDB ID is required'}), 400

        # Load PDB structure
        file_path = os.path.join(PDB_DIR, f"{pdb_id.lower()}.pdb")

        if not os.path.exists(file_path):
            file_path, _ = download_pdb(pdb_id)

        # Parse structure
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure(pdb_id, file_path)

        # Find all ligands
        ligands = find_ligands(structure)

        if not ligands:
            return jsonify({'error': 'No ligands found'}), 404

        # Predict affinity for each ligand
        predictions = []

        for idx, ligand in enumerate(ligands):
            ligand_residue = ligand['residue']

            # Analyze binding site and interactions
            binding_site = find_binding_site(structure, ligand_residue)
            interactions = detect_interactions(ligand_residue, binding_site)

            # Predict using hybrid model
            result = hybrid_predictor.predict_binding_affinity(
                interactions,
                binding_site,
                ligand_residue,
                structure,
                return_components=False
            )

            predictions.append({
                'ligand_index': idx,
                'chain': ligand['chain'],
                'resname': ligand['resname'],
                'resnum': ligand['resnum'],
                'dG': result['hybrid_dG'],
                'Kd_nM': result['hybrid_Kd_nM'],
                'pKd': result['hybrid_pKd'],
                'confidence': result['confidence'],
                'n_interactions': sum(len(v) for v in interactions.values())
            })

        # Sort by affinity (most negative dG = strongest binding)
        predictions.sort(key=lambda x: x['dG'])

        return jsonify({
            'pdb_id': pdb_id.upper(),
            'n_ligands': len(ligands),
            'predictions': predictions
        })

    except Exception as e:
        import traceback
        traceback.print_exc()
        return jsonify({'error': str(e)}), 500


@app.route('/api/analyze_interactions', methods=['POST'])
def analyze_interactions():
    """
    Detailed interaction analysis and energy decomposition
    """
    try:
        data = request.json
        pdb_id = data.get('pdb_id', '').strip()
        ligand_index = data.get('ligand_index', 0)

        if not pdb_id:
            return jsonify({'error': 'PDB ID is required'}), 400

        # Load structure
        file_path = os.path.join(PDB_DIR, f"{pdb_id.lower()}.pdb")

        if not os.path.exists(file_path):
            file_path, _ = download_pdb(pdb_id)

        parser = PDBParser(QUIET=True)
        structure = parser.get_structure(pdb_id, file_path)

        # Find ligand
        ligands = find_ligands(structure)

        if not ligands or ligand_index >= len(ligands):
            return jsonify({'error': 'Ligand not found'}), 404

        ligand = ligands[ligand_index]
        ligand_residue = ligand['residue']

        # Analyze
        binding_site = find_binding_site(structure, ligand_residue)
        interactions = detect_interactions(ligand_residue, binding_site)

        # Calculate energies
        ligand_atoms = list(ligand_residue.get_atoms())
        fep_results = fep_calculator.calculate_binding_free_energy(
            interactions,
            binding_site,
            ligand_atoms
        )

        # Empirical scoring
        empirical_score = estimate_binding_affinity_from_interactions(interactions)

        return jsonify({
            'ligand': {
                'chain': ligand['chain'],
                'resname': ligand['resname'],
                'resnum': ligand['resnum']
            },
            'interactions': interactions,
            'binding_site': [
                {
                    'chain': res['chain'],
                    'resname': res['resname'],
                    'resnum': res['resnum']
                }
                for res in binding_site
            ],
            'energy_decomposition': {
                'van_der_waals': fep_results['delta_E_vdw'],
                'electrostatic': fep_results['delta_E_elec'],
                'hydrogen_bonds': fep_results['delta_E_hbond'],
                'solvation': fep_results['delta_G_solv'],
                'conformational_entropy': fep_results['delta_G_conf'],
                'total': fep_results['delta_G_bind']
            },
            'empirical_score': empirical_score,
            'summary': {
                'n_hbonds': len(interactions.get('hydrogen_bonds', [])),
                'n_hydrophobic': len(interactions.get('hydrophobic', [])),
                'n_pi_stacking': len(interactions.get('pi_stacking', [])),
                'n_salt_bridges': len(interactions.get('salt_bridges', [])),
                'n_binding_residues': len(binding_site)
            }
        })

    except Exception as e:
        import traceback
        traceback.print_exc()
        return jsonify({'error': str(e)}), 500


if __name__ == '__main__':
    app.run(debug=True, port=5000)
