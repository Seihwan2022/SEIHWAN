from flask import Flask, render_template, request, jsonify
from flask_cors import CORS
import requests
from Bio.PDB import PDBParser, PDBIO, Select
from Bio.PDB.Polypeptide import is_aa
import numpy as np
import os
import tempfile

# Import molecular generation modules
from patent_avoidance_ai import PatentAvoidanceAI
from admet_predictor import ADMETPredictor
from patent_checker import PatentChecker, create_sample_patent_database

app = Flask(__name__)
CORS(app)

# Initialize AI systems
patent_ai = None
admet_predictor = None
patent_checker = None

def initialize_ai_systems():
    """Initialize AI systems lazily"""
    global patent_ai, admet_predictor, patent_checker

    if patent_ai is None:
        # Create sample patent database if it doesn't exist
        if not os.path.exists("patent_database.json"):
            print("Creating sample patent database...")
            create_sample_patent_database()

        patent_ai = PatentAvoidanceAI(
            patent_db_path="patent_database.json",
            similarity_threshold=0.85,
            min_admet_score=0.6
        )
        admet_predictor = patent_ai.admet_predictor
        patent_checker = patent_ai.patent_checker
        print("AI systems initialized successfully")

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


# ==============================================================================
# Molecular Generation API Endpoints
# ==============================================================================

@app.route('/api/generate_molecules', methods=['POST'])
def generate_molecules():
    """Generate novel patent-avoiding molecules with good ADMET properties"""
    try:
        initialize_ai_systems()

        data = request.json
        template_smiles = data.get('template_smiles', None)
        num_molecules = data.get('num_molecules', 10)
        similarity_threshold = data.get('similarity_threshold', 0.85)
        min_admet_score = data.get('min_admet_score', 0.6)
        optimize_for = data.get('optimize_for', 'both')  # 'admet', 'patent', or 'both'

        # Validate inputs
        if num_molecules < 1 or num_molecules > 50:
            return jsonify({'error': 'num_molecules must be between 1 and 50'}), 400

        if similarity_threshold < 0 or similarity_threshold > 1:
            return jsonify({'error': 'similarity_threshold must be between 0 and 1'}), 400

        # Update AI settings
        patent_ai.similarity_threshold = similarity_threshold
        patent_ai.min_admet_score = min_admet_score

        # Generate molecules
        results = patent_ai.generate_novel_molecules(
            template_smiles=template_smiles,
            num_candidates=num_molecules * 10,
            num_final=num_molecules,
            optimize_for=optimize_for
        )

        return jsonify({
            'success': True,
            'molecules': results,
            'count': len(results),
            'parameters': {
                'template_smiles': template_smiles,
                'similarity_threshold': similarity_threshold,
                'min_admet_score': min_admet_score,
                'optimize_for': optimize_for
            }
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/optimize_molecule', methods=['POST'])
def optimize_molecule():
    """Optimize a molecule to avoid patents and improve ADMET"""
    try:
        initialize_ai_systems()

        data = request.json
        smiles = data.get('smiles', '').strip()
        num_variants = data.get('num_variants', 50)
        num_final = data.get('num_final', 5)

        if not smiles:
            return jsonify({'error': 'SMILES is required'}), 400

        if num_variants < 1 or num_variants > 100:
            return jsonify({'error': 'num_variants must be between 1 and 100'}), 400

        # Optimize molecule
        results = patent_ai.optimize_molecule(
            smiles=smiles,
            num_variants=num_variants,
            num_final=num_final
        )

        return jsonify({
            'success': True,
            'original_smiles': smiles,
            'optimized_molecules': results,
            'count': len(results)
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/evaluate_molecule', methods=['POST'])
def evaluate_molecule():
    """Evaluate a single molecule for ADMET and patent similarity"""
    try:
        initialize_ai_systems()

        data = request.json
        smiles = data.get('smiles', '').strip()

        if not smiles:
            return jsonify({'error': 'SMILES is required'}), 400

        # Evaluate molecule
        result = patent_ai.evaluate_molecule(smiles)

        return jsonify({
            'success': True,
            'evaluation': result
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/predict_admet', methods=['POST'])
def predict_admet():
    """Predict ADMET properties for a molecule"""
    try:
        initialize_ai_systems()

        data = request.json
        smiles = data.get('smiles', '').strip()

        if not smiles:
            return jsonify({'error': 'SMILES is required'}), 400

        # Predict ADMET
        result = admet_predictor.predict_all(smiles)

        return jsonify({
            'success': True,
            'admet': result
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/check_patent', methods=['POST'])
def check_patent():
    """Check patent similarity for a molecule"""
    try:
        initialize_ai_systems()

        data = request.json
        smiles = data.get('smiles', '').strip()
        similarity_threshold = data.get('similarity_threshold', 0.85)

        if not smiles:
            return jsonify({'error': 'SMILES is required'}), 400

        # Check patent similarity
        result = patent_checker.check_similarity(smiles, similarity_threshold)

        return jsonify({
            'success': True,
            'patent_check': result
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/patent_stats', methods=['GET'])
def get_patent_stats():
    """Get patent database statistics"""
    try:
        initialize_ai_systems()

        stats = patent_checker.get_statistics()

        return jsonify({
            'success': True,
            'statistics': stats
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


# ==============================================================================
# PDB Analysis API Endpoints (Original)
# ==============================================================================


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


if __name__ == '__main__':
    app.run(debug=True, port=5000)
