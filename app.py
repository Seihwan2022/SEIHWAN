from flask import Flask, render_template, request, jsonify, send_file
from flask_cors import CORS
import requests
from Bio.PDB import PDBParser, PDBIO, Select, Superimposer
from Bio.PDB.Polypeptide import is_aa, PPBuilder
from Bio.Seq import Seq
from Bio.Align import PairwiseAligner
import numpy as np
import os
import tempfile
import json
import io
import zipfile
from datetime import datetime

app = Flask(__name__)
CORS(app)

# Create directories for storing files
PDB_DIR = "pdb_files"
ALIGNED_DIR = "aligned_structures"
os.makedirs(PDB_DIR, exist_ok=True)
os.makedirs(ALIGNED_DIR, exist_ok=True)


def search_pdb_by_target(target_name, max_results=50):
    """Search PDB database for co-crystal structures by target protein name"""
    # RCSB PDB Search API
    search_url = "https://search.rcsb.org/rcsbsearch/v2/query"

    # Query for structures with ligands (co-crystals)
    query = {
        "query": {
            "type": "group",
            "logical_operator": "and",
            "nodes": [
                {
                    "type": "terminal",
                    "service": "full_text",
                    "parameters": {
                        "value": target_name
                    }
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_entry_info.nonpolymer_entity_count",
                        "operator": "greater",
                        "value": 0
                    }
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "exptl.method",
                        "operator": "exact_match",
                        "value": "X-RAY DIFFRACTION"
                    }
                }
            ]
        },
        "return_type": "entry",
        "request_options": {
            "paginate": {
                "start": 0,
                "rows": max_results
            },
            "sort": [
                {
                    "sort_by": "rcsb_accession_info.deposit_date",
                    "direction": "desc"
                }
            ]
        }
    }

    try:
        response = requests.post(search_url, json=query)
        response.raise_for_status()
        data = response.json()

        pdb_ids = []
        if "result_set" in data:
            for result in data["result_set"]:
                pdb_ids.append(result["identifier"])

        return pdb_ids
    except Exception as e:
        print(f"Search error: {e}")
        return []


def get_pdb_info(pdb_id):
    """Get detailed information about a PDB entry"""
    info_url = f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}"

    try:
        response = requests.get(info_url)
        response.raise_for_status()
        data = response.json()

        # Get resolution
        resolution = None
        if "rcsb_entry_info" in data:
            resolution = data["rcsb_entry_info"].get("resolution_combined", [None])[0]

        # Get title
        title = data.get("struct", {}).get("title", "N/A")

        # Get deposition date
        deposit_date = data.get("rcsb_accession_info", {}).get("deposit_date", "N/A")

        return {
            "pdb_id": pdb_id,
            "title": title,
            "resolution": resolution,
            "deposit_date": deposit_date
        }
    except:
        return {
            "pdb_id": pdb_id,
            "title": "N/A",
            "resolution": None,
            "deposit_date": "N/A"
        }


def get_ligand_info(pdb_id):
    """Get ligand information for a PDB entry"""
    ligand_url = f"https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{pdb_id}"

    try:
        # Get all non-polymer entities for this entry
        response = requests.get(f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}")
        response.raise_for_status()
        entry_data = response.json()

        ligands = []
        nonpolymer_count = entry_data.get("rcsb_entry_info", {}).get("nonpolymer_entity_count", 0)

        for i in range(1, nonpolymer_count + 1):
            try:
                entity_url = f"https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{pdb_id}/{i}"
                entity_response = requests.get(entity_url)
                if entity_response.ok:
                    entity_data = entity_response.json()
                    comp_id = entity_data.get("pdbx_entity_nonpoly", {}).get("comp_id", "UNK")
                    name = entity_data.get("pdbx_entity_nonpoly", {}).get("name", "Unknown")

                    # Skip common solvents and ions
                    skip_list = ['HOH', 'WAT', 'NA', 'CL', 'MG', 'CA', 'ZN', 'K', 'SO4', 'PO4', 'GOL', 'EDO', 'ACT', 'DMS']
                    if comp_id not in skip_list:
                        ligands.append({
                            "comp_id": comp_id,
                            "name": name
                        })
            except:
                continue

        return ligands
    except:
        return []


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


def extract_sequence(structure):
    """Extract amino acid sequence from PDB structure"""
    ppb = PPBuilder()
    sequences = {}

    for model in structure:
        for chain in model:
            chain_id = chain.id
            seq_parts = []

            for pp in ppb.build_peptides(chain):
                seq_parts.append(str(pp.get_sequence()))

            if seq_parts:
                sequences[chain_id] = "".join(seq_parts)

    return sequences


def perform_sequence_alignment(seq1, seq2):
    """Perform pairwise sequence alignment"""
    aligner = PairwiseAligner()
    aligner.mode = 'global'
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5

    alignments = aligner.align(seq1, seq2)

    if alignments:
        best_alignment = alignments[0]
        identity = sum(a == b for a, b in zip(best_alignment[0], best_alignment[1]) if a != '-' and b != '-')
        alignment_length = len(best_alignment[0])
        identity_percent = (identity / alignment_length) * 100 if alignment_length > 0 else 0

        return {
            "aligned_seq1": str(best_alignment[0]),
            "aligned_seq2": str(best_alignment[1]),
            "score": best_alignment.score,
            "identity": identity,
            "identity_percent": round(identity_percent, 2),
            "alignment_length": alignment_length
        }

    return None


def get_ca_atoms(structure):
    """Get CA atoms from structure for alignment"""
    ca_atoms = []
    residue_info = []

    for model in structure:
        for chain in model:
            for residue in chain:
                if is_aa(residue, standard=True):
                    if 'CA' in residue:
                        ca_atoms.append(residue['CA'])
                        residue_info.append({
                            'chain': chain.id,
                            'resname': residue.resname,
                            'resnum': residue.id[1]
                        })
        break  # Only first model

    return ca_atoms, residue_info


def perform_structure_alignment(reference_structure, mobile_structure):
    """Perform 3D structure alignment using Superimposer"""
    # Get CA atoms
    ref_ca, ref_info = get_ca_atoms(reference_structure)
    mob_ca, mob_info = get_ca_atoms(mobile_structure)

    if len(ref_ca) == 0 or len(mob_ca) == 0:
        return None, None

    # Use the shorter length for alignment
    min_len = min(len(ref_ca), len(mob_ca))

    # Perform superposition
    super_imposer = Superimposer()
    super_imposer.set_atoms(ref_ca[:min_len], mob_ca[:min_len])

    # Apply transformation to all atoms in mobile structure
    for model in mobile_structure:
        for chain in model:
            for residue in chain:
                for atom in residue:
                    super_imposer.apply(atom)

    rmsd = super_imposer.rms

    return mobile_structure, rmsd


def save_aligned_structure(structure, pdb_id, session_id):
    """Save aligned structure to PDB file"""
    output_dir = os.path.join(ALIGNED_DIR, session_id)
    os.makedirs(output_dir, exist_ok=True)

    output_path = os.path.join(output_dir, f"{pdb_id}_aligned.pdb")

    io = PDBIO()
    io.set_structure(structure)
    io.save(output_path)

    return output_path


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


# Routes
@app.route('/')
def index():
    """Render main page"""
    return render_template('index.html')


@app.route('/alignment')
def alignment_page():
    """Render protein structure alignment page"""
    return render_template('alignment.html')


@app.route('/api/search_pdb', methods=['POST'])
def api_search_pdb():
    """Search PDB database for co-crystal structures"""
    try:
        data = request.json
        target_name = data.get('target_name', '').strip()
        max_results = data.get('max_results', 30)

        if not target_name:
            return jsonify({'error': 'Target name is required'}), 400

        # Search for PDB entries
        pdb_ids = search_pdb_by_target(target_name, max_results)

        if not pdb_ids:
            return jsonify({
                'message': f'No co-crystal structures found for "{target_name}"',
                'results': []
            })

        # Get detailed info for each PDB
        results = []
        for pdb_id in pdb_ids[:max_results]:
            info = get_pdb_info(pdb_id)
            ligands = get_ligand_info(pdb_id)

            if ligands:  # Only include entries with actual ligands
                info['ligands'] = ligands
                results.append(info)

        return jsonify({
            'target_name': target_name,
            'total_found': len(pdb_ids),
            'results': results
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/download_multiple', methods=['POST'])
def api_download_multiple():
    """Download multiple PDB files"""
    try:
        data = request.json
        pdb_ids = data.get('pdb_ids', [])

        if not pdb_ids:
            return jsonify({'error': 'PDB IDs are required'}), 400

        downloaded = []
        failed = []

        for pdb_id in pdb_ids:
            try:
                file_path, _ = download_pdb(pdb_id)
                downloaded.append({
                    'pdb_id': pdb_id.upper(),
                    'file_path': file_path
                })
            except Exception as e:
                failed.append({
                    'pdb_id': pdb_id.upper(),
                    'error': str(e)
                })

        return jsonify({
            'downloaded': downloaded,
            'failed': failed,
            'total_downloaded': len(downloaded),
            'total_failed': len(failed)
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/align_structures', methods=['POST'])
def api_align_structures():
    """Perform sequence and structure alignment on multiple PDB structures"""
    try:
        data = request.json
        pdb_ids = data.get('pdb_ids', [])
        reference_pdb = data.get('reference_pdb', pdb_ids[0] if pdb_ids else None)

        if len(pdb_ids) < 2:
            return jsonify({'error': 'At least 2 PDB structures are required for alignment'}), 400

        # Create session ID for this alignment
        session_id = datetime.now().strftime("%Y%m%d_%H%M%S")

        parser = PDBParser(QUIET=True)
        structures = {}
        sequences = {}

        # Load all structures and extract sequences
        for pdb_id in pdb_ids:
            pdb_id_lower = pdb_id.lower()
            file_path = os.path.join(PDB_DIR, f"{pdb_id_lower}.pdb")

            if not os.path.exists(file_path):
                try:
                    file_path, _ = download_pdb(pdb_id)
                except:
                    continue

            structure = parser.get_structure(pdb_id, file_path)
            structures[pdb_id] = structure
            sequences[pdb_id] = extract_sequence(structure)

        if len(structures) < 2:
            return jsonify({'error': 'Could not load enough structures for alignment'}), 400

        # Reference structure
        ref_pdb = reference_pdb.lower()
        if ref_pdb not in [p.lower() for p in structures.keys()]:
            ref_pdb = list(structures.keys())[0]
        else:
            ref_pdb = [k for k in structures.keys() if k.lower() == ref_pdb.lower()][0]

        ref_structure = structures[ref_pdb]
        ref_sequence = sequences[ref_pdb]

        # Get the main chain from reference
        ref_main_chain = list(ref_sequence.keys())[0] if ref_sequence else 'A'
        ref_seq = ref_sequence.get(ref_main_chain, '')

        alignment_results = []
        aligned_pdb_contents = {}

        # Add reference structure (no alignment needed)
        ref_file_path = os.path.join(PDB_DIR, f"{ref_pdb.lower()}.pdb")
        with open(ref_file_path, 'r') as f:
            aligned_pdb_contents[ref_pdb.upper()] = f.read()

        alignment_results.append({
            'pdb_id': ref_pdb.upper(),
            'is_reference': True,
            'sequence_length': len(ref_seq),
            'rmsd': 0.0,
            'sequence_identity': 100.0
        })

        # Align other structures to reference
        for pdb_id, structure in structures.items():
            if pdb_id == ref_pdb:
                continue

            # Get main chain sequence
            seq_dict = sequences[pdb_id]
            main_chain = list(seq_dict.keys())[0] if seq_dict else 'A'
            mob_seq = seq_dict.get(main_chain, '')

            # Sequence alignment
            seq_alignment = None
            if ref_seq and mob_seq:
                seq_alignment = perform_sequence_alignment(ref_seq, mob_seq)

            # Structure alignment
            aligned_structure, rmsd = perform_structure_alignment(ref_structure, structure)

            if aligned_structure:
                # Save aligned structure
                output_path = save_aligned_structure(aligned_structure, pdb_id, session_id)

                # Read aligned structure content
                with open(output_path, 'r') as f:
                    aligned_pdb_contents[pdb_id.upper()] = f.read()

                result = {
                    'pdb_id': pdb_id.upper(),
                    'is_reference': False,
                    'sequence_length': len(mob_seq),
                    'rmsd': round(rmsd, 3) if rmsd else None,
                    'aligned_file': output_path
                }

                if seq_alignment:
                    result['sequence_identity'] = seq_alignment['identity_percent']
                    result['alignment_score'] = seq_alignment['score']

                alignment_results.append(result)

        # Find ligands in all structures
        all_ligands = {}
        for pdb_id, structure in structures.items():
            ligands = find_ligands(structure)
            if ligands:
                all_ligands[pdb_id.upper()] = [
                    {
                        'chain': lig['chain'],
                        'resname': lig['resname'],
                        'resnum': lig['resnum']
                    }
                    for lig in ligands
                ]

        return jsonify({
            'session_id': session_id,
            'reference_pdb': ref_pdb.upper(),
            'alignment_results': alignment_results,
            'aligned_pdb_contents': aligned_pdb_contents,
            'ligands': all_ligands,
            'total_structures': len(alignment_results)
        })

    except Exception as e:
        import traceback
        traceback.print_exc()
        return jsonify({'error': str(e)}), 500


@app.route('/api/get_sequence_alignment', methods=['POST'])
def api_get_sequence_alignment():
    """Get detailed sequence alignment between structures"""
    try:
        data = request.json
        pdb_ids = data.get('pdb_ids', [])

        if len(pdb_ids) < 2:
            return jsonify({'error': 'At least 2 PDB IDs required'}), 400

        parser = PDBParser(QUIET=True)
        sequences = {}

        # Extract sequences from all structures
        for pdb_id in pdb_ids:
            pdb_id_lower = pdb_id.lower()
            file_path = os.path.join(PDB_DIR, f"{pdb_id_lower}.pdb")

            if not os.path.exists(file_path):
                try:
                    file_path, _ = download_pdb(pdb_id)
                except:
                    continue

            structure = parser.get_structure(pdb_id, file_path)
            seq_dict = extract_sequence(structure)

            # Get the longest chain sequence
            if seq_dict:
                main_chain = max(seq_dict.keys(), key=lambda k: len(seq_dict[k]))
                sequences[pdb_id.upper()] = {
                    'sequence': seq_dict[main_chain],
                    'chain': main_chain,
                    'length': len(seq_dict[main_chain])
                }

        if len(sequences) < 2:
            return jsonify({'error': 'Could not extract sequences from structures'}), 400

        # Perform pairwise alignments
        pdb_list = list(sequences.keys())
        reference = pdb_list[0]
        ref_seq = sequences[reference]['sequence']

        alignments = []
        for pdb_id in pdb_list[1:]:
            mob_seq = sequences[pdb_id]['sequence']
            alignment = perform_sequence_alignment(ref_seq, mob_seq)

            if alignment:
                alignments.append({
                    'pdb1': reference,
                    'pdb2': pdb_id,
                    'aligned_seq1': alignment['aligned_seq1'],
                    'aligned_seq2': alignment['aligned_seq2'],
                    'score': alignment['score'],
                    'identity': alignment['identity'],
                    'identity_percent': alignment['identity_percent'],
                    'alignment_length': alignment['alignment_length']
                })

        return jsonify({
            'sequences': sequences,
            'alignments': alignments,
            'reference': reference
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/download_aligned', methods=['POST'])
def api_download_aligned():
    """Download aligned structures as a zip file"""
    try:
        data = request.json
        session_id = data.get('session_id')

        if not session_id:
            return jsonify({'error': 'Session ID is required'}), 400

        aligned_dir = os.path.join(ALIGNED_DIR, session_id)

        if not os.path.exists(aligned_dir):
            return jsonify({'error': 'Aligned structures not found'}), 404

        # Create zip file in memory
        memory_file = io.BytesIO()
        with zipfile.ZipFile(memory_file, 'w', zipfile.ZIP_DEFLATED) as zf:
            for filename in os.listdir(aligned_dir):
                if filename.endswith('.pdb'):
                    file_path = os.path.join(aligned_dir, filename)
                    zf.write(file_path, filename)

        memory_file.seek(0)

        return send_file(
            memory_file,
            mimetype='application/zip',
            as_attachment=True,
            download_name=f'aligned_structures_{session_id}.zip'
        )

    except Exception as e:
        return jsonify({'error': str(e)}), 500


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
