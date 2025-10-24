from flask import Flask, render_template, request, jsonify
from flask_cors import CORS
import requests
from Bio.PDB import PDBParser, PDBIO, Select
from Bio.PDB.Polypeptide import is_aa
import numpy as np
import os
import tempfile

# Import ML models for peptide design
from ml_models.peptide_generator import PeptideGenerator
from ml_models.binding_predictor import MultiTargetBindingPredictor
from ml_models.sequence_optimizer import SequenceOptimizer
from database import Database

app = Flask(__name__)
CORS(app)

# Create directory for storing PDB files
PDB_DIR = "pdb_files"
os.makedirs(PDB_DIR, exist_ok=True)

# Initialize ML models and database
peptide_generator = PeptideGenerator(max_length=50, temperature=1.0)
binding_predictor = MultiTargetBindingPredictor()
db = Database('peptide_design.db')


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


@app.route('/api/peptide/generate', methods=['POST'])
def generate_peptides():
    """Generate peptide sequences with desired properties"""
    try:
        data = request.json
        num_sequences = data.get('num_sequences', 10)
        min_length = data.get('min_length', 10)
        max_length = data.get('max_length', 30)
        properties = data.get('properties', {})

        # Generate sequences
        sequences = peptide_generator.generate(
            num_sequences=num_sequences,
            length_range=(min_length, max_length),
            target_properties=properties if properties else None
        )

        # Calculate properties for each sequence
        results = []
        for seq in sequences:
            props = peptide_generator.calculate_properties(seq)

            # Store in database
            peptide_id = db.add_peptide(seq, props)

            results.append({
                'sequence': seq,
                'properties': props,
                'id': peptide_id
            })

        return jsonify({
            'success': True,
            'peptides': results
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/peptide/predict', methods=['POST'])
def predict_binding():
    """Predict binding affinity to multiple targets"""
    try:
        data = request.json
        sequence = data.get('sequence', '').strip()
        target_ids = data.get('target_ids', [])

        if not sequence:
            return jsonify({'error': 'Sequence is required'}), 400

        if not target_ids:
            return jsonify({'error': 'At least one target is required'}), 400

        # Make predictions
        predictions = binding_predictor.predict(sequence, target_ids)

        # Store peptide and predictions
        props = peptide_generator.calculate_properties(sequence)
        peptide_id = db.add_peptide(sequence, props)

        results = []
        for pred in predictions:
            # Get target DB ID
            target_info = db.get_target_by_id(pred.target_id)
            if target_info:
                db.add_prediction(
                    peptide_id,
                    target_info['id'],
                    pred.binding_score,
                    pred.confidence,
                    pred.predicted_kd
                )

            results.append({
                'target_id': pred.target_id,
                'target_name': pred.target_name,
                'binding_score': pred.binding_score,
                'confidence': pred.confidence,
                'predicted_kd': pred.predicted_kd
            })

        # Calculate combined multi-target score
        weights = data.get('weights')
        multi_score = binding_predictor.predict_multi_target_score(
            sequence, target_ids, weights
        )

        return jsonify({
            'success': True,
            'sequence': sequence,
            'predictions': results,
            'multi_target_score': multi_score
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/peptide/optimize', methods=['POST'])
def optimize_sequence():
    """Optimize peptide sequence for multi-target binding"""
    try:
        data = request.json
        initial_sequence = data.get('sequence', '').strip()
        target_ids = data.get('target_ids', [])
        method = data.get('method', 'genetic')  # genetic, annealing, hill_climbing
        weights = data.get('weights')

        if not initial_sequence:
            return jsonify({'error': 'Initial sequence is required'}), 400

        if not target_ids:
            return jsonify({'error': 'At least one target is required'}), 400

        # Define scoring function for optimization
        def scoring_func(seq):
            return binding_predictor.predict_multi_target_score(seq, target_ids, weights)

        # Create optimizer
        optimizer = SequenceOptimizer(
            scoring_function=scoring_func,
            mutation_rate=data.get('mutation_rate', 0.1),
            max_iterations=data.get('max_iterations', 100)
        )

        # Run optimization
        if method == 'genetic':
            result = optimizer.optimize_genetic_algorithm(
                initial_sequence,
                population_size=data.get('population_size', 50)
            )
        elif method == 'annealing':
            result = optimizer.optimize_simulated_annealing(initial_sequence)
        elif method == 'hill_climbing':
            result = optimizer.optimize_hill_climbing(initial_sequence)
        else:
            return jsonify({'error': f'Unknown optimization method: {method}'}), 400

        # Calculate properties of optimized sequence
        opt_props = peptide_generator.calculate_properties(result.optimized_sequence)
        init_props = peptide_generator.calculate_properties(initial_sequence)

        # Store in database
        init_peptide_id = db.add_peptide(initial_sequence, init_props)
        opt_peptide_id = db.add_peptide(result.optimized_sequence, opt_props)

        db.add_optimization_history(
            init_peptide_id,
            opt_peptide_id,
            method,
            result.initial_score,
            result.final_score,
            result.iterations,
            result.score_history
        )

        return jsonify({
            'success': True,
            'initial_sequence': initial_sequence,
            'optimized_sequence': result.optimized_sequence,
            'initial_score': result.initial_score,
            'final_score': result.final_score,
            'improvement': result.final_score - result.initial_score,
            'iterations': result.iterations,
            'score_history': result.score_history,
            'initial_properties': init_props,
            'optimized_properties': opt_props
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/peptide/design', methods=['POST'])
def design_multi_target_peptides():
    """
    Complete pipeline: Generate, predict, and optimize peptides for multiple targets
    """
    try:
        data = request.json
        target_ids = data.get('target_ids', [])
        num_sequences = data.get('num_sequences', 20)
        optimize_top = data.get('optimize_top', 5)
        session_name = data.get('session_name', 'Untitled Session')

        if not target_ids:
            return jsonify({'error': 'At least one target is required'}), 400

        # Create design session
        session_id = db.create_design_session(
            session_name,
            target_ids,
            {
                'num_sequences': num_sequences,
                'optimize_top': optimize_top,
                'generation_params': data.get('generation_params', {})
            }
        )

        # Step 1: Generate initial sequences
        sequences = peptide_generator.generate(
            num_sequences=num_sequences,
            length_range=(data.get('min_length', 10), data.get('max_length', 30)),
            target_properties=data.get('properties')
        )

        # Step 2: Score all sequences
        def scoring_func(seq):
            return binding_predictor.predict_multi_target_score(
                seq, target_ids, data.get('weights')
            )

        scored = [(seq, scoring_func(seq)) for seq in sequences]
        scored.sort(key=lambda x: x[1], reverse=True)

        # Step 3: Optimize top sequences
        optimizer = SequenceOptimizer(
            scoring_function=scoring_func,
            mutation_rate=0.1,
            max_iterations=50
        )

        optimized_results = []
        for seq, score in scored[:optimize_top]:
            result = optimizer.optimize_genetic_algorithm(seq, population_size=30)
            optimized_results.append({
                'initial_sequence': seq,
                'optimized_sequence': result.optimized_sequence,
                'initial_score': result.initial_score,
                'final_score': result.final_score,
                'improvement': result.final_score - result.initial_score
            })

        # Find overall best
        best = max(optimized_results, key=lambda x: x['final_score'])
        best_props = peptide_generator.calculate_properties(best['optimized_sequence'])
        best_peptide_id = db.add_peptide(best['optimized_sequence'], best_props)

        # Update session
        db.update_design_session(
            session_id,
            best_peptide_id,
            best['final_score'],
            num_sequences
        )

        return jsonify({
            'success': True,
            'session_id': session_id,
            'session_name': session_name,
            'initial_sequences': [{'sequence': s, 'score': sc} for s, sc in scored],
            'optimized_results': optimized_results,
            'best_sequence': best['optimized_sequence'],
            'best_score': best['final_score'],
            'best_properties': best_props
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/targets', methods=['GET'])
def get_targets():
    """Get all available targets"""
    try:
        targets = list(binding_predictor.targets.values())
        return jsonify({
            'success': True,
            'targets': targets
        })
    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/targets/add', methods=['POST'])
def add_target():
    """Add a new protein target"""
    try:
        data = request.json
        target_id = data.get('target_id', '').strip()
        name = data.get('name', '').strip()
        sequence = data.get('sequence')
        pdb_id = data.get('pdb_id')
        binding_site = data.get('binding_site')

        if not target_id or not name:
            return jsonify({'error': 'Target ID and name are required'}), 400

        # Add to predictor
        binding_predictor.add_target(target_id, name, sequence, binding_site)

        # Add to database
        db_id = db.add_target(
            target_id,
            name,
            sequence,
            pdb_id,
            binding_site,
            data.get('description')
        )

        return jsonify({
            'success': True,
            'message': f'Target {target_id} added successfully',
            'db_id': db_id
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/sessions', methods=['GET'])
def get_sessions():
    """Get design session history"""
    try:
        sessions = db.get_design_sessions(limit=20)
        return jsonify({
            'success': True,
            'sessions': sessions
        })
    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/peptides/top', methods=['POST'])
def get_top_peptides():
    """Get top peptides for given targets"""
    try:
        data = request.json
        target_ids = data.get('target_ids', [])
        limit = data.get('limit', 10)

        if not target_ids:
            return jsonify({'error': 'Target IDs are required'}), 400

        peptides = db.get_top_peptides(target_ids, limit)

        return jsonify({
            'success': True,
            'peptides': peptides
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


if __name__ == '__main__':
    app.run(debug=True, port=5000)
