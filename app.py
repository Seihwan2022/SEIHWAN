from flask import Flask, render_template, request, jsonify
from flask_cors import CORS
import requests
from Bio.PDB import PDBParser, PDBIO, Select
from Bio.PDB.Polypeptide import is_aa
import numpy as np
import os
import tempfile
import torch

# ML 모듈 임포트
from ml.pipeline import DynamicBindingPipeline, run_full_pipeline
from ml.prediction import BindingPredictor

app = Flask(__name__)
CORS(app)

# Create directories for storing PDB files and models
PDB_DIR = "pdb_files"
MODELS_DIR = "models"
DATA_DIR = "data"
os.makedirs(PDB_DIR, exist_ok=True)
os.makedirs(MODELS_DIR, exist_ok=True)
os.makedirs(DATA_DIR, exist_ok=True)

# 글로벌 파이프라인 인스턴스
pipeline = None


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


@app.route('/api/train_dynamic_model', methods=['POST'])
def train_dynamic_model():
    """
    동적 결합 모드 예측 모델 학습

    Request body:
    {
        "pdb_id": "1ATP",
        "ligand_resname": "ATP",
        "n_frames": 200,
        "epochs": 100
    }
    """
    global pipeline

    try:
        data = request.json
        pdb_id = data.get('pdb_id', '').strip()
        ligand_resname = data.get('ligand_resname', '').strip()
        n_frames = data.get('n_frames', 200)
        epochs = data.get('epochs', 100)

        if not pdb_id or not ligand_resname:
            return jsonify({'error': 'PDB ID and ligand name are required'}), 400

        # PDB 파일 다운로드
        file_path, _ = download_pdb(pdb_id)

        # 모델 저장 디렉토리
        model_save_dir = os.path.join(MODELS_DIR, f"{pdb_id}_{ligand_resname}")

        # 파이프라인 실행
        pipeline = run_full_pipeline(
            pdb_file=file_path,
            ligand_resname=ligand_resname,
            n_frames=n_frames,
            epochs=epochs,
            save_dir=model_save_dir
        )

        return jsonify({
            'message': 'Model training completed successfully',
            'pdb_id': pdb_id.upper(),
            'ligand_resname': ligand_resname,
            'model_dir': model_save_dir
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/predict_dynamics', methods=['POST'])
def predict_dynamics():
    """
    동적 결합 양상 예측

    Request body:
    {
        "pdb_id": "1ATP",
        "ligand_resname": "ATP",
        "n_steps": 50,
        "use_existing_model": true
    }
    """
    global pipeline

    try:
        data = request.json
        pdb_id = data.get('pdb_id', '').strip()
        ligand_resname = data.get('ligand_resname', '').strip()
        n_steps = data.get('n_steps', 50)
        use_existing = data.get('use_existing_model', True)

        if not pdb_id or not ligand_resname:
            return jsonify({'error': 'PDB ID and ligand name are required'}), 400

        # 모델 로드
        model_dir = os.path.join(MODELS_DIR, f"{pdb_id}_{ligand_resname}")

        if use_existing and os.path.exists(model_dir):
            # 기존 모델 로드
            pipeline = DynamicBindingPipeline.load_pipeline(model_dir)
        elif pipeline is None:
            return jsonify({
                'error': 'No trained model found. Please train a model first.'
            }), 400

        # PDB 파일 다운로드
        file_path, _ = download_pdb(pdb_id)

        # 초기 시퀀스 생성
        df = pipeline.process_trajectory_data(
            file_path,
            ligand_resname,
            n_frames=pipeline.sequence_length + 10
        )

        # 학습 데이터 준비 (스케일링)
        X, _ = pipeline.prepare_training_data(df)

        # 초기 시퀀스 선택 (첫 번째 시퀀스)
        initial_sequence = X[0]  # (sequence_length, n_features)

        # 역스케일링된 초기 시퀀스 가져오기
        feature_cols = [col for col in df.columns if col not in ['frame', 'time']]
        initial_sequence_raw = df[feature_cols].iloc[:pipeline.sequence_length].values

        # 미래 예측
        result = pipeline.predict_future(initial_sequence_raw, n_steps)

        # 결과를 JSON 직렬화 가능한 형태로 변환
        return jsonify({
            'pdb_id': pdb_id.upper(),
            'ligand_resname': ligand_resname,
            'n_steps': n_steps,
            'trajectory': result['trajectory'].tolist(),
            'stability': result['stability'],
            'binding_mode': result['binding_mode'],
            'feature_names': feature_cols
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/analyze_stability', methods=['POST'])
def analyze_stability():
    """
    결합 안정성 분석

    Request body:
    {
        "pdb_id": "1ATP",
        "ligand_resname": "ATP"
    }
    """
    global pipeline

    try:
        data = request.json
        pdb_id = data.get('pdb_id', '').strip()
        ligand_resname = data.get('ligand_resname', '').strip()

        if not pdb_id or not ligand_resname:
            return jsonify({'error': 'PDB ID and ligand name are required'}), 400

        # 모델 로드
        model_dir = os.path.join(MODELS_DIR, f"{pdb_id}_{ligand_resname}")

        if os.path.exists(model_dir):
            pipeline = DynamicBindingPipeline.load_pipeline(model_dir)
        elif pipeline is None:
            return jsonify({
                'error': 'No trained model found. Please train a model first.'
            }), 400

        # PDB 파일 다운로드
        file_path, _ = download_pdb(pdb_id)

        # 트라젝토리 생성
        df = pipeline.process_trajectory_data(
            file_path,
            ligand_resname,
            n_frames=100
        )

        # 특징 추출
        feature_cols = [col for col in df.columns if col not in ['frame', 'time']]
        trajectory = df[feature_cols].values

        # 안정성 분석
        stability = pipeline.predictor.analyze_binding_stability(trajectory)

        # 결합 모드 분류
        binding_mode = pipeline.predictor.classify_binding_mode(trajectory)

        return jsonify({
            'pdb_id': pdb_id.upper(),
            'ligand_resname': ligand_resname,
            'stability': stability,
            'binding_mode': binding_mode,
            'n_frames_analyzed': len(trajectory)
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/list_models', methods=['GET'])
def list_models():
    """
    학습된 모델 목록 반환
    """
    try:
        models = []
        if os.path.exists(MODELS_DIR):
            for model_dir in os.listdir(MODELS_DIR):
                model_path = os.path.join(MODELS_DIR, model_dir)
                if os.path.isdir(model_path):
                    config_path = os.path.join(model_path, 'config.json')
                    if os.path.exists(config_path):
                        import json
                        with open(config_path, 'r') as f:
                            config = json.load(f)
                        models.append({
                            'name': model_dir,
                            'config': config
                        })

        return jsonify({
            'models': models,
            'total': len(models)
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


if __name__ == '__main__':
    app.run(debug=True, port=5000)
