from flask import Flask, render_template, request, jsonify
from flask_cors import CORS
import requests
from Bio.PDB import PDBParser, PDBIO, Select
from Bio.PDB.Polypeptide import is_aa
import numpy as np
import os
import sys
import tempfile

# Add modules to path
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

app = Flask(__name__)
CORS(app)

# Import AI Drug Discovery modules
try:
    from modules.target_discovery import TargetDiscovery, discover_targets
    from modules.structure_retrieval import StructureRetrieval, get_structure_for_target
    from modules.structure_based_design import StructureBasedDesign, DockingMethod
    from modules.virtual_screening import VirtualScreening, CompoundSource
    MODULES_AVAILABLE = True
except ImportError as e:
    print(f"Warning: AI modules not fully loaded: {e}")
    MODULES_AVAILABLE = False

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


# ===== AI Drug Discovery Routes =====

@app.route('/researcher')
def researcher():
    """Render AI Drug Discovery Researcher page"""
    return render_template('researcher.html')


@app.route('/api/discover_targets', methods=['POST'])
def api_discover_targets():
    """Discover drug targets for a disease"""
    if not MODULES_AVAILABLE:
        return jsonify({'error': 'AI modules not available'}), 500

    try:
        data = request.json
        disease = data.get('disease', '').strip()
        limit = data.get('limit', 10)

        if not disease:
            return jsonify({'error': 'Disease name is required'}), 400

        targets = discover_targets(disease, limit)

        return jsonify({
            'disease': disease,
            'targets': [t.to_dict() for t in targets]
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/get_structure', methods=['POST'])
def api_get_structure():
    """Get protein structure from PDB or AlphaFold"""
    if not MODULES_AVAILABLE:
        return jsonify({'error': 'AI modules not available'}), 500

    try:
        data = request.json
        uniprot_id = data.get('uniprot_id', '').strip()

        if not uniprot_id:
            return jsonify({'error': 'UniProt ID is required'}), 400

        retrieval = StructureRetrieval()
        structure = retrieval.get_structure(uniprot_id)

        if structure:
            return jsonify({
                'structure_id': structure.structure_id,
                'uniprot_id': structure.uniprot_id,
                'source': structure.source.value,
                'quality': structure.quality.value,
                'resolution': structure.resolution,
                'chains': structure.chains,
                'ligands': structure.ligands,
                'file_path': structure.file_path
            })
        else:
            return jsonify({'error': 'No structure found'}), 404

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/dock_compounds', methods=['POST'])
def api_dock_compounds():
    """Run molecular docking"""
    if not MODULES_AVAILABLE:
        return jsonify({'error': 'AI modules not available'}), 500

    try:
        data = request.json
        target_id = data.get('target_id', '')
        method = data.get('method', 'diffdock')

        designer = StructureBasedDesign()

        # Get known actives for the target
        screener = VirtualScreening()
        known_actives = screener.search_known_actives(target_id)

        # Dock known actives (demonstration)
        docking_results = []
        for compound in known_actives[:5]:
            result = designer.dock_ligand(
                protein_pdb="",  # Would use actual structure
                ligand_smiles=compound.smiles,
                ligand_name=compound.name,
                method=DockingMethod.DIFFDOCK
            )
            if result.success:
                docking_results.append({
                    'name': result.ligand_name,
                    'score': result.best_score,
                    'poses': len(result.poses)
                })

        return jsonify({
            'target_id': target_id,
            'method': method,
            'compounds_docked': len(docking_results),
            'results': docking_results
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/screen_compounds', methods=['POST'])
def api_screen_compounds():
    """Run virtual screening"""
    if not MODULES_AVAILABLE:
        return jsonify({'error': 'AI modules not available'}), 500

    try:
        data = request.json
        target_id = data.get('target_id', '')
        library = data.get('library', 'zinc')
        max_compounds = data.get('max_compounds', 100)

        screener = VirtualScreening()

        source_map = {
            'zinc': CompoundSource.ZINC,
            'chembl': CompoundSource.CHEMBL,
            'pubchem': CompoundSource.PUBCHEM
        }

        result = screener.screen_library(
            target_id=target_id,
            library_source=source_map.get(library, CompoundSource.ZINC),
            max_compounds=max_compounds
        )

        return jsonify({
            'target_id': target_id,
            'library': library,
            'total_screened': result.total_screened,
            'hits': result.passed_filters,
            'filters_applied': result.filters_applied,
            'top_compounds': [c.to_dict() for c in result.compounds[:20]]
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/analyze_binding_site', methods=['POST'])
def api_analyze_binding_site():
    """Analyze binding site"""
    if not MODULES_AVAILABLE:
        return jsonify({'error': 'AI modules not available'}), 500

    try:
        data = request.json
        pdb_content = data.get('pdb_content', '')
        ligand_resname = data.get('ligand_resname', '')

        if not pdb_content or not ligand_resname:
            return jsonify({'error': 'PDB content and ligand name required'}), 400

        designer = StructureBasedDesign()
        binding_site = designer.analyze_binding_site(pdb_content, ligand_resname)

        return jsonify({
            'site_id': binding_site.site_id,
            'center': binding_site.center,
            'residues': binding_site.residues,
            'druggability_score': binding_site.druggability_score,
            'hydrophobicity': binding_site.hydrophobicity,
            'polarity': binding_site.polarity
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/calculate_properties', methods=['POST'])
def api_calculate_properties():
    """Calculate molecular properties for a SMILES"""
    if not MODULES_AVAILABLE:
        return jsonify({'error': 'AI modules not available'}), 500

    try:
        data = request.json
        smiles = data.get('smiles', '').strip()

        if not smiles:
            return jsonify({'error': 'SMILES is required'}), 400

        screener = VirtualScreening()
        properties = screener.calculate_properties(smiles)

        lipinski_passes, lipinski_violations = properties.passes_lipinski()
        veber_passes, veber_violations = properties.passes_veber()

        return jsonify({
            'smiles': smiles,
            'properties': properties.to_dict(),
            'lipinski': {
                'passes': lipinski_passes,
                'violations': lipinski_violations
            },
            'veber': {
                'passes': veber_passes,
                'violations': veber_violations
            }
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/predict_admet', methods=['POST'])
def api_predict_admet():
    """Predict ADMET properties"""
    if not MODULES_AVAILABLE:
        return jsonify({'error': 'AI modules not available'}), 500

    try:
        data = request.json
        smiles = data.get('smiles', '').strip()

        if not smiles:
            return jsonify({'error': 'SMILES is required'}), 400

        screener = VirtualScreening()
        admet = screener.predict_admet(smiles)

        return jsonify({
            'smiles': smiles,
            'admet': admet.to_dict()
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


if __name__ == '__main__':
    print("\n" + "="*60)
    print("AI Drug Discovery Research Platform")
    print("="*60)
    print("\nAvailable endpoints:")
    print("  - /              : PDB Structure Viewer")
    print("  - /researcher    : AI Drug Discovery Pipeline")
    print("  - /api/...       : REST API endpoints")
    print("\n" + "="*60 + "\n")
    app.run(debug=True, port=5000)
