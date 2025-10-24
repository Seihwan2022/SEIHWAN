from flask import Flask, render_template, request, jsonify
from flask_cors import CORS
import requests
from Bio.PDB import PDBParser, PDBIO, Select
from Bio.PDB.Polypeptide import is_aa
import numpy as np
import os
import tempfile

# Import peptide analysis modules
from peptide_structure_prediction import predict_peptide_structure
from molecular_dynamics import simulate_peptide_dynamics
from peptide_optimizer import PeptideStabilityAnalyzer, PeptideOptimizer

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


@app.route('/peptide')
def peptide():
    """Render peptide analysis page"""
    return render_template('peptide.html')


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


@app.route('/api/predict_peptide', methods=['POST'])
def predict_peptide():
    """Predict 3D structure of peptide from sequence"""
    try:
        data = request.json
        sequence = data.get('sequence', '').strip().upper()
        use_esm = data.get('use_esm', True)

        if not sequence:
            return jsonify({'error': 'Peptide sequence is required'}), 400

        # Validate sequence
        valid_aa = set('ACDEFGHIKLMNPQRSTVWY')
        if not all(aa in valid_aa for aa in sequence):
            return jsonify({'error': 'Invalid amino acid sequence'}), 400

        # Predict structure
        result = predict_peptide_structure(sequence, use_esm=use_esm)

        if not result['success']:
            return jsonify({'error': 'Structure prediction failed'}), 500

        return jsonify(result)

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/simulate_dynamics', methods=['POST'])
def simulate_dynamics():
    """Run molecular dynamics simulation on peptide"""
    try:
        data = request.json
        pdb_content = data.get('pdb_content', '')
        n_steps = data.get('n_steps', 100)
        temperature = data.get('temperature', 300.0)

        if not pdb_content:
            return jsonify({'error': 'PDB content is required'}), 400

        # Run simulation
        result = simulate_peptide_dynamics(pdb_content, n_steps, temperature)

        return jsonify(result)

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/analyze_sequence', methods=['POST'])
def analyze_sequence():
    """Analyze peptide sequence for stability and properties"""
    try:
        data = request.json
        sequence = data.get('sequence', '').strip().upper()

        if not sequence:
            return jsonify({'error': 'Sequence is required'}), 400

        analyzer = PeptideStabilityAnalyzer()
        analysis = analyzer.analyze_sequence(sequence)

        return jsonify(analysis)

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/optimize_peptide', methods=['POST'])
def optimize_peptide():
    """Optimize peptide sequence for stability"""
    try:
        data = request.json
        sequence = data.get('sequence', '').strip().upper()
        max_iterations = data.get('max_iterations', 10)
        target_property = data.get('target_property', 'stability')

        if not sequence:
            return jsonify({'error': 'Sequence is required'}), 400

        optimizer = PeptideOptimizer()
        result = optimizer.optimize_sequence(sequence, max_iterations, target_property)

        return jsonify(result)

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/suggest_mutations', methods=['POST'])
def suggest_mutations():
    """Suggest beneficial mutations for peptide"""
    try:
        data = request.json
        sequence = data.get('sequence', '').strip().upper()
        n_suggestions = data.get('n_suggestions', 5)

        if not sequence:
            return jsonify({'error': 'Sequence is required'}), 400

        optimizer = PeptideOptimizer()
        suggestions = optimizer.suggest_mutations(sequence, n_suggestions)

        return jsonify({'suggestions': suggestions})

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/design_peptide', methods=['POST'])
def design_peptide():
    """Design therapeutic peptide from scratch"""
    try:
        data = request.json
        length = data.get('length', 10)
        target = data.get('target', 'antimicrobial')

        optimizer = PeptideOptimizer()
        result = optimizer.design_therapeutic_peptide(length, target)

        return jsonify(result)

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/full_analysis', methods=['POST'])
def full_analysis():
    """Complete peptide analysis: prediction + simulation + optimization"""
    try:
        data = request.json
        sequence = data.get('sequence', '').strip().upper()
        use_esm = data.get('use_esm', False)  # Default to False for faster testing
        n_md_steps = data.get('n_md_steps', 50)

        if not sequence:
            return jsonify({'error': 'Sequence is required'}), 400

        # Step 1: Predict structure
        print(f"Predicting structure for {sequence}...")
        structure_result = predict_peptide_structure(sequence, use_esm=use_esm)

        if not structure_result['success']:
            return jsonify({'error': 'Structure prediction failed'}), 500

        # Step 2: Analyze sequence
        print("Analyzing sequence...")
        analyzer = PeptideStabilityAnalyzer()
        sequence_analysis = analyzer.analyze_sequence(sequence)

        # Step 3: Run MD simulation
        print("Running MD simulation...")
        md_result = simulate_peptide_dynamics(
            structure_result['pdb_content'],
            n_steps=n_md_steps
        )

        # Step 4: Get optimization suggestions
        print("Generating optimization suggestions...")
        optimizer = PeptideOptimizer()
        mutations = optimizer.suggest_mutations(sequence, n_suggestions=3)

        return jsonify({
            'sequence': sequence,
            'structure_prediction': structure_result,
            'sequence_analysis': sequence_analysis,
            'molecular_dynamics': md_result,
            'mutation_suggestions': mutations,
            'success': True
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


if __name__ == '__main__':
    app.run(debug=True, port=5000)
