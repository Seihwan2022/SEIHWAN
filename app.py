from flask import Flask, render_template, request, jsonify
from flask_cors import CORS
import requests
from Bio.PDB import PDBParser, PDBIO, Select
from Bio.PDB.Polypeptide import is_aa
import numpy as np
import os
import tempfile
import urllib.parse
import time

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


def search_chembl_substructure(smiles, max_results=50):
    """Search ChEMBL for compounds containing the given substructure"""
    try:
        # URL encode the SMILES
        encoded_smiles = urllib.parse.quote(smiles)

        # ChEMBL API endpoint for substructure search
        url = f"https://www.ebi.ac.uk/chembl/api/data/substructure/{encoded_smiles}.json"

        response = requests.get(url, timeout=30)
        response.raise_for_status()

        data = response.json()
        molecules = data.get('molecules', [])

        # Limit results
        molecules = molecules[:max_results]

        # Format results
        results = []
        for mol in molecules:
            results.append({
                'chembl_id': mol.get('molecule_chembl_id', ''),
                'smiles': mol.get('molecule_structures', {}).get('canonical_smiles', ''),
                'molecular_formula': mol.get('molecule_properties', {}).get('full_molecular_formula', ''),
                'molecular_weight': mol.get('molecule_properties', {}).get('full_mwt', ''),
                'pref_name': mol.get('pref_name', 'N/A'),
                'max_phase': mol.get('max_phase', 0)
            })

        return results
    except Exception as e:
        raise Exception(f"ChEMBL substructure search failed: {str(e)}")


def search_chembl_similarity(smiles, similarity=70, max_results=50):
    """Search ChEMBL for compounds similar to the given structure"""
    try:
        # URL encode the SMILES
        encoded_smiles = urllib.parse.quote(smiles)

        # ChEMBL API endpoint for similarity search
        url = f"https://www.ebi.ac.uk/chembl/api/data/similarity/{encoded_smiles}/{similarity}.json"

        response = requests.get(url, timeout=30)
        response.raise_for_status()

        data = response.json()
        molecules = data.get('molecules', [])

        # Limit results
        molecules = molecules[:max_results]

        # Format results
        results = []
        for mol in molecules:
            results.append({
                'chembl_id': mol.get('molecule_chembl_id', ''),
                'smiles': mol.get('molecule_structures', {}).get('canonical_smiles', ''),
                'molecular_formula': mol.get('molecule_properties', {}).get('full_molecular_formula', ''),
                'molecular_weight': mol.get('molecule_properties', {}).get('full_mwt', ''),
                'pref_name': mol.get('pref_name', 'N/A'),
                'similarity': mol.get('similarity', 0),
                'max_phase': mol.get('max_phase', 0)
            })

        return results
    except Exception as e:
        raise Exception(f"ChEMBL similarity search failed: {str(e)}")


def search_chembl_text(query, max_results=50):
    """Search ChEMBL by text (compound name, ChEMBL ID, etc.)"""
    try:
        # ChEMBL API endpoint for molecule search
        url = "https://www.ebi.ac.uk/chembl/api/data/molecule.json"

        params = {
            'q': query,
            'limit': max_results
        }

        response = requests.get(url, params=params, timeout=30)
        response.raise_for_status()

        data = response.json()
        molecules = data.get('molecules', [])

        # Format results
        results = []
        for mol in molecules:
            results.append({
                'chembl_id': mol.get('molecule_chembl_id', ''),
                'smiles': mol.get('molecule_structures', {}).get('canonical_smiles', '') if mol.get('molecule_structures') else '',
                'molecular_formula': mol.get('molecule_properties', {}).get('full_molecular_formula', '') if mol.get('molecule_properties') else '',
                'molecular_weight': mol.get('molecule_properties', {}).get('full_mwt', '') if mol.get('molecule_properties') else '',
                'pref_name': mol.get('pref_name', 'N/A'),
                'max_phase': mol.get('max_phase', 0)
            })

        return results
    except Exception as e:
        raise Exception(f"ChEMBL text search failed: {str(e)}")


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


@app.route('/api/search/substructure', methods=['POST'])
def search_substructure():
    """Search ChEMBL for compounds containing a substructure"""
    try:
        data = request.json
        smiles = data.get('smiles', '').strip()
        max_results = data.get('max_results', 50)

        if not smiles:
            return jsonify({'error': 'SMILES string is required'}), 400

        results = search_chembl_substructure(smiles, max_results)

        return jsonify({
            'search_type': 'substructure',
            'query': smiles,
            'num_results': len(results),
            'results': results
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/search/similarity', methods=['POST'])
def search_similarity():
    """Search ChEMBL for compounds similar to a given structure"""
    try:
        data = request.json
        smiles = data.get('smiles', '').strip()
        similarity = data.get('similarity', 70)
        max_results = data.get('max_results', 50)

        if not smiles:
            return jsonify({'error': 'SMILES string is required'}), 400

        if not 0 <= similarity <= 100:
            return jsonify({'error': 'Similarity must be between 0 and 100'}), 400

        results = search_chembl_similarity(smiles, similarity, max_results)

        return jsonify({
            'search_type': 'similarity',
            'query': smiles,
            'similarity_threshold': similarity,
            'num_results': len(results),
            'results': results
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/search/text', methods=['POST'])
def search_text():
    """Search ChEMBL by text (compound name, ChEMBL ID, etc.)"""
    try:
        data = request.json
        query = data.get('query', '').strip()
        max_results = data.get('max_results', 50)

        if not query:
            return jsonify({'error': 'Search query is required'}), 400

        results = search_chembl_text(query, max_results)

        return jsonify({
            'search_type': 'text',
            'query': query,
            'num_results': len(results),
            'results': results
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


if __name__ == '__main__':
    app.run(debug=True, port=5000)
