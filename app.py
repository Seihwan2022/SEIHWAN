from flask import Flask, render_template, request, jsonify, send_file
from flask_cors import CORS
import requests
from Bio.PDB import PDBParser, PDBIO, Select
from Bio.PDB.Polypeptide import is_aa
import numpy as np
import os
import tempfile
import json
from io import BytesIO

# Import analysis modules
from modules.drug_discovery_insights import DrugDiscoveryInsights

app = Flask(__name__)
CORS(app)

# Initialize analysis system
analysis_system = DrugDiscoveryInsights()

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
    """Render PDB viewer page"""
    return render_template('index.html')


@app.route('/analysis')
def analysis():
    """Render analysis page"""
    return render_template('analysis.html')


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


@app.route('/api/analyze', methods=['POST'])
def analyze():
    """
    Analyze medical literature and patents

    Request body:
    {
        "query": "EGFR inhibitor cancer",
        "max_literature": 50,
        "max_patents": 30
    }
    """
    try:
        data = request.json
        query = data.get('query', '').strip()
        max_literature = data.get('max_literature', 50)
        max_patents = data.get('max_patents', 30)

        if not query:
            return jsonify({'error': 'Query is required'}), 400

        # Perform analysis
        print(f"\n{'='*60}")
        print(f"Starting analysis for query: {query}")
        print(f"Max literature: {max_literature}, Max patents: {max_patents}")
        print(f"{'='*60}\n")

        insights = analysis_system.analyze_research_area(
            query=query,
            max_literature=max_literature,
            max_patents=max_patents
        )

        # Store results for report generation
        app.config['LAST_ANALYSIS'] = insights

        return jsonify(insights)

    except Exception as e:
        print(f"Error during analysis: {str(e)}")
        import traceback
        traceback.print_exc()
        return jsonify({'error': str(e)}), 500


@app.route('/api/generate_report', methods=['GET'])
def generate_report():
    """Generate and download text report"""
    try:
        insights = app.config.get('LAST_ANALYSIS')

        if not insights:
            return jsonify({'error': 'No analysis data available'}), 400

        # Generate report
        report = analysis_system.generate_report(insights)

        # Create file buffer
        buffer = BytesIO()
        buffer.write(report.encode('utf-8'))
        buffer.seek(0)

        filename = f"drug_discovery_report_{insights['query'].replace(' ', '_')}.txt"

        return send_file(
            buffer,
            as_attachment=True,
            download_name=filename,
            mimetype='text/plain'
        )

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/search_literature', methods=['POST'])
def search_literature():
    """Search PubMed literature only"""
    try:
        data = request.json
        query = data.get('query', '').strip()
        max_results = data.get('max_results', 50)

        if not query:
            return jsonify({'error': 'Query is required'}), 400

        articles = analysis_system.literature_collector.search_and_fetch(
            query, max_results
        )

        stats = analysis_system.literature_collector.get_statistics(articles)

        return jsonify({
            'query': query,
            'articles': articles,
            'statistics': stats
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/search_patents', methods=['POST'])
def search_patents():
    """Search patents only"""
    try:
        data = request.json
        query = data.get('query', '').strip()
        max_results = data.get('max_results', 30)

        if not query:
            return jsonify({'error': 'Query is required'}), 400

        patents = analysis_system.patent_collector.search_google_patents(
            query, max_results
        )

        landscape = analysis_system.patent_collector.analyze_patent_landscape(patents)

        return jsonify({
            'query': query,
            'patents': patents,
            'landscape': landscape
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/health', methods=['GET'])
def health():
    """Health check endpoint"""
    return jsonify({
        'status': 'healthy',
        'services': {
            'pdb_viewer': 'active',
            'literature_analysis': 'active',
            'patent_analysis': 'active'
        }
    })


if __name__ == '__main__':
    import config
    print("\n" + "="*60)
    print("Medical Literature & Patent Analysis System")
    print("="*60)
    print(f"PDB Viewer: http://localhost:{config.PORT}/")
    print(f"Analysis Dashboard: http://localhost:{config.PORT}/analysis")
    print(f"API Documentation: http://localhost:{config.PORT}/api/health")
    print("="*60 + "\n")

    app.run(debug=config.DEBUG, port=config.PORT)
