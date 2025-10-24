from flask import Flask, render_template, request, jsonify
from flask_cors import CORS
import requests
from Bio.PDB import PDBParser, PDBIO, Select
from Bio.PDB.Polypeptide import is_aa
import numpy as np
import os
import tempfile
import torch

# Import custom modules
from data.network_data import DiseaseTargetNetwork, NetworkDataLoader
from models.gnn_model import TargetClassifierGAT, MultiTaskTargetGNN, create_pyg_data_from_network
from utils.target_ranking import TargetRanker, create_ranking_report
from utils.network_analysis import NetworkAnalyzer, PathwayEnrichmentAnalyzer, convert_network_to_cytoscape_format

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


@app.route('/api/analyze_disease_network', methods=['POST'])
def analyze_disease_network():
    """
    질환 특이적 타겟-경로 네트워크 분석 및 GNN 기반 타겟 발굴

    Request body:
    {
        "disease_name": "Cancer",
        "use_sample_data": true,  # true면 샘플 데이터 사용
        "top_k": 10  # 상위 k개 타겟 반환 (optional)
    }
    """
    try:
        data = request.json
        disease_name = data.get('disease_name', 'Cancer')
        use_sample = data.get('use_sample_data', True)
        top_k = data.get('top_k', None)

        # 네트워크 생성 (샘플 데이터 또는 실제 데이터)
        if use_sample:
            network = NetworkDataLoader.create_sample_network(disease_name)
        else:
            # TODO: 실제 데이터베이스에서 로드
            network = NetworkDataLoader.create_sample_network(disease_name)

        # 네트워크 분석
        analyzer = NetworkAnalyzer(network.graph)
        network_stats = analyzer.get_network_summary()

        # 커뮤니티 탐지
        communities = analyzer.identify_communities()

        # 허브 노드 및 브릿지 노드 찾기
        hub_nodes = analyzer.find_hub_nodes(top_k=10)
        bridge_nodes = analyzer.find_bridge_nodes(top_k=10)

        # GNN 모델 초기화 및 예측
        # 실제 학습된 모델을 로드해야 하지만, 여기서는 랜덤 초기화 사용
        model = MultiTaskTargetGNN(input_dim=16, hidden_dim=64, num_heads=4)
        model.eval()

        # PyG Data 객체 생성
        pyg_data = create_pyg_data_from_network(network.to_dict())

        # GNN 예측
        with torch.no_grad():
            predictions = model.predict(pyg_data.x, pyg_data.edge_index)

        # 타겟 노드만 추출
        target_indices = [i for i, node_id in enumerate(pyg_data.node_ids)
                         if node_id in network.targets]

        gnn_scores = {}
        for idx in target_indices:
            target_id = pyg_data.node_ids[idx]
            # Classification probabilities에서 core + auxiliary 확률의 가중합 사용
            class_probs = predictions['class_probabilities'][idx].numpy()
            gnn_score = class_probs[0] * 1.0 + class_probs[1] * 0.5  # core: 1.0, aux: 0.5
            gnn_scores[target_id] = float(gnn_score)

        # 타겟 순위 매기기
        ranker = TargetRanker()
        ranking = ranker.rank_targets(
            network.graph,
            network.targets,
            gnn_predictions=gnn_scores,
            top_k=top_k
        )

        # 통합 점수 계산
        target_ids = list(network.targets.keys())
        target_indices_map = {node_id: i for i, node_id in enumerate(pyg_data.node_ids)}

        centrality_scores = ranker.scorer.calculate_centrality_scores(network.graph, target_ids)
        disease_scores = {tid: network.targets[tid].get('confidence_score', 0.5)
                         for tid in target_ids}
        druggability_scores = {tid: predictions['druggability_scores'][target_indices_map[tid]].item()
                              for tid in target_ids if tid in target_indices_map}
        pathway_nodes = [n for n, d in network.graph.nodes(data=True)
                        if d.get('node_type') == 'pathway']
        pathway_scores = ranker.scorer.calculate_pathway_enrichment_scores(
            network.graph, target_ids, pathway_nodes
        )

        integrated_scores = ranker.scorer.integrate_scores(
            target_ids,
            gnn_scores,
            centrality_scores,
            disease_scores,
            druggability_scores,
            pathway_scores
        )

        # 보고서 생성
        report = create_ranking_report(ranking, network.targets, integrated_scores)

        # 경로 농축 분석
        pathway_analyzer = PathwayEnrichmentAnalyzer(network.graph)
        core_targets = set([tid for tid, score, cls in ranking if cls == 'core'])
        pathway_ranking = pathway_analyzer.rank_pathways(core_targets, top_k=10)

        # Cytoscape.js 형식으로 변환
        cytoscape_data = convert_network_to_cytoscape_format(network.graph)

        return jsonify({
            'disease_id': network.disease_id,
            'disease_name': network.disease_name,
            'network_statistics': network_stats,
            'target_ranking': report,
            'pathway_enrichment': [
                {
                    'pathway_id': pid,
                    'score': float(score),
                    'info': info
                }
                for pid, score, info in pathway_ranking
            ],
            'hub_nodes': [{'node_id': nid, 'centrality': float(cent)} for nid, cent in hub_nodes],
            'bridge_nodes': [{'node_id': nid, 'centrality': float(cent)} for nid, cent in bridge_nodes],
            'communities': {int(k): v for k, v in communities.items()},
            'network_visualization': cytoscape_data
        })

    except Exception as e:
        import traceback
        return jsonify({
            'error': str(e),
            'traceback': traceback.format_exc()
        }), 500


@app.route('/api/get_target_details', methods=['POST'])
def get_target_details():
    """
    특정 타겟의 상세 정보 조회

    Request body:
    {
        "disease_name": "Cancer",
        "target_id": "P04637",
        "use_sample_data": true
    }
    """
    try:
        data = request.json
        disease_name = data.get('disease_name', 'Cancer')
        target_id = data.get('target_id')
        use_sample = data.get('use_sample_data', True)

        if not target_id:
            return jsonify({'error': 'target_id is required'}), 400

        # 네트워크 생성
        if use_sample:
            network = NetworkDataLoader.create_sample_network(disease_name)
        else:
            network = NetworkDataLoader.create_sample_network(disease_name)

        # 타겟 정보 조회
        if target_id not in network.targets:
            return jsonify({'error': f'Target {target_id} not found'}), 404

        target_info = network.targets[target_id]

        # 이웃 노드 찾기
        neighbors = network.get_target_neighbors(target_id, depth=1)

        # 관련 경로 찾기
        pathway_neighbors = [n for n in neighbors
                           if network.graph.nodes[n].get('node_type') == 'pathway']
        target_neighbors = [n for n in neighbors
                          if network.graph.nodes[n].get('node_type') == 'target']

        # 상세 정보 반환
        details = {
            'target_id': target_id,
            'target_info': target_info,
            'related_pathways': [
                {
                    'pathway_id': pid,
                    'name': network.graph.nodes[pid].get('name', 'Unknown'),
                    'enrichment_score': network.graph.nodes[pid].get('enrichment_score', 0.0)
                }
                for pid in pathway_neighbors
            ],
            'interacting_targets': [
                {
                    'target_id': tid,
                    'name': network.targets[tid].get('name', 'Unknown'),
                    'gene_symbol': network.targets[tid].get('gene_symbol', 'Unknown')
                }
                for tid in target_neighbors
                if tid in network.targets
            ]
        }

        return jsonify(details)

    except Exception as e:
        import traceback
        return jsonify({
            'error': str(e),
            'traceback': traceback.format_exc()
        }), 500


@app.route('/api/compare_targets', methods=['POST'])
def compare_targets():
    """
    여러 타겟 비교 분석

    Request body:
    {
        "disease_name": "Cancer",
        "target_ids": ["P04637", "P01112", "P00533"],
        "use_sample_data": true
    }
    """
    try:
        data = request.json
        disease_name = data.get('disease_name', 'Cancer')
        target_ids = data.get('target_ids', [])
        use_sample = data.get('use_sample_data', True)

        if not target_ids or len(target_ids) < 2:
            return jsonify({'error': 'At least 2 target_ids are required'}), 400

        # 네트워크 생성
        if use_sample:
            network = NetworkDataLoader.create_sample_network(disease_name)
        else:
            network = NetworkDataLoader.create_sample_network(disease_name)

        analyzer = NetworkAnalyzer(network.graph)

        # 타겟 비교
        comparison = []

        for target_id in target_ids:
            if target_id not in network.targets:
                continue

            target_info = network.targets[target_id]

            # 중심성 계산
            degree_cent = network.graph.degree(target_id) if target_id in network.graph else 0

            # 이웃 수
            neighbors = list(network.graph.neighbors(target_id)) if target_id in network.graph else []

            comparison.append({
                'target_id': target_id,
                'name': target_info.get('name', 'Unknown'),
                'gene_symbol': target_info.get('gene_symbol', 'Unknown'),
                'confidence_score': target_info.get('confidence_score', 0.0),
                'degree_centrality': degree_cent,
                'num_neighbors': len(neighbors),
                'druggability': target_info.get('attributes', {}).get('druggability', 0.0)
            })

        # 타겟 간 유사도 계산
        similarities = {}
        for i in range(len(target_ids)):
            for j in range(i + 1, len(target_ids)):
                tid1, tid2 = target_ids[i], target_ids[j]
                if tid1 in network.graph and tid2 in network.graph:
                    sim = analyzer.calculate_node_similarity(tid1, tid2)
                    similarities[f"{tid1}_{tid2}"] = float(sim)

        return jsonify({
            'comparison': comparison,
            'similarities': similarities
        })

    except Exception as e:
        import traceback
        return jsonify({
            'error': str(e),
            'traceback': traceback.format_exc()
        }), 500


if __name__ == '__main__':
    app.run(debug=True, port=5000)
