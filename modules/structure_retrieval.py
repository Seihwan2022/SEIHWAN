"""
Structure Retrieval Module - PDB and AlphaFold Structure Search

This module retrieves protein structures from:
1. RCSB PDB - Experimentally determined structures
2. AlphaFold Database - AI-predicted structures
3. Structure quality assessment and selection
"""

import requests
import os
import json
from typing import List, Dict, Optional, Tuple
from dataclasses import dataclass, field
from enum import Enum
import logging
import tempfile
from datetime import datetime

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)


class StructureSource(Enum):
    """Source of protein structure"""
    PDB_XRAY = "X-ray crystallography"
    PDB_NMR = "NMR spectroscopy"
    PDB_CRYO_EM = "Cryo-EM"
    ALPHAFOLD = "AlphaFold prediction"
    UNKNOWN = "Unknown"


class StructureQuality(Enum):
    """Quality rating of structure"""
    EXCELLENT = "excellent"
    GOOD = "good"
    MODERATE = "moderate"
    LOW = "low"
    UNKNOWN = "unknown"


@dataclass
class BindingSiteInfo:
    """Information about a binding site"""
    site_id: str
    residues: List[Dict]
    ligand_id: Optional[str] = None
    ligand_name: Optional[str] = None
    volume: float = 0.0
    druggability_score: float = 0.0


@dataclass
class ProteinStructure:
    """Represents a protein structure with metadata"""
    structure_id: str
    uniprot_id: str
    source: StructureSource
    resolution: Optional[float] = None
    quality: StructureQuality = StructureQuality.UNKNOWN
    file_path: Optional[str] = None
    pdb_content: Optional[str] = None
    chains: List[str] = field(default_factory=list)
    ligands: List[Dict] = field(default_factory=list)
    binding_sites: List[BindingSiteInfo] = field(default_factory=list)
    sequence_coverage: float = 1.0
    confidence_score: float = 0.0  # For AlphaFold: pLDDT score
    release_date: Optional[str] = None
    title: str = ""
    organism: str = ""

    def to_dict(self) -> Dict:
        """Convert to dictionary"""
        return {
            'structure_id': self.structure_id,
            'uniprot_id': self.uniprot_id,
            'source': self.source.value,
            'resolution': self.resolution,
            'quality': self.quality.value,
            'file_path': self.file_path,
            'chains': self.chains,
            'ligands': self.ligands,
            'sequence_coverage': self.sequence_coverage,
            'confidence_score': self.confidence_score,
            'release_date': self.release_date,
            'title': self.title,
            'organism': self.organism,
            'binding_sites': [
                {
                    'site_id': bs.site_id,
                    'residues': bs.residues,
                    'ligand_id': bs.ligand_id,
                    'volume': bs.volume
                }
                for bs in self.binding_sites
            ]
        }


class StructureRetrieval:
    """
    Structure Retrieval Engine for drug discovery

    Searches and retrieves protein structures from:
    - RCSB PDB (experimental structures)
    - AlphaFold Database (predicted structures)

    Automatically selects the best available structure
    """

    def __init__(self, cache_dir: str = "structures"):
        self.pdb_api = "https://data.rcsb.org/rest/v1"
        self.pdb_search_api = "https://search.rcsb.org/rcsbsearch/v2/query"
        self.pdb_download_url = "https://files.rcsb.org/download"
        self.alphafold_api = "https://alphafold.ebi.ac.uk/api"

        self.cache_dir = cache_dir
        os.makedirs(cache_dir, exist_ok=True)

        # Quality thresholds
        self.resolution_thresholds = {
            StructureQuality.EXCELLENT: 2.0,
            StructureQuality.GOOD: 2.5,
            StructureQuality.MODERATE: 3.0,
        }

    def get_structure(self, uniprot_id: str,
                      prefer_experimental: bool = True,
                      min_coverage: float = 0.7) -> Optional[ProteinStructure]:
        """
        Get the best available structure for a protein

        Args:
            uniprot_id: UniProt accession ID
            prefer_experimental: Prefer PDB over AlphaFold if available
            min_coverage: Minimum sequence coverage required

        Returns:
            Best available ProteinStructure or None
        """
        logger.info(f"Searching structures for: {uniprot_id}")

        # Search PDB first
        pdb_structures = self.search_pdb_by_uniprot(uniprot_id)

        if pdb_structures and prefer_experimental:
            # Filter by coverage and select best
            valid_structures = [
                s for s in pdb_structures
                if s.sequence_coverage >= min_coverage
            ]

            if valid_structures:
                best_pdb = self._select_best_structure(valid_structures)
                if best_pdb:
                    # Download the structure
                    best_pdb = self.download_pdb_structure(best_pdb)
                    return best_pdb

        # Try AlphaFold if PDB not available or not preferred
        alphafold_structure = self.get_alphafold_structure(uniprot_id)

        if alphafold_structure:
            return alphafold_structure

        # Return best available PDB even with lower coverage
        if pdb_structures:
            best_pdb = self._select_best_structure(pdb_structures)
            if best_pdb:
                return self.download_pdb_structure(best_pdb)

        logger.warning(f"No structure found for {uniprot_id}")
        return None

    def search_pdb_by_uniprot(self, uniprot_id: str) -> List[ProteinStructure]:
        """
        Search PDB for structures mapping to a UniProt ID

        Args:
            uniprot_id: UniProt accession ID

        Returns:
            List of available PDB structures
        """
        logger.info(f"Searching PDB for UniProt: {uniprot_id}")

        structures = []

        # Use PDBe API for UniProt mapping
        try:
            response = requests.get(
                f"https://www.ebi.ac.uk/pdbe/api/mappings/uniprot/{uniprot_id}",
                timeout=30
            )

            if response.status_code == 200:
                data = response.json()

                if uniprot_id in data:
                    pdb_entries = data[uniprot_id].get('PDB', {})

                    for pdb_id, mappings in pdb_entries.items():
                        structure = self._create_structure_from_pdb_mapping(
                            pdb_id, uniprot_id, mappings
                        )
                        if structure:
                            structures.append(structure)

            logger.info(f"Found {len(structures)} PDB structures")

        except Exception as e:
            logger.warning(f"PDB search failed: {e}")

        return structures

    def search_pdb_advanced(self, query: Dict) -> List[ProteinStructure]:
        """
        Advanced PDB search with custom criteria

        Args:
            query: Search query dictionary

        Returns:
            List of matching structures
        """
        # Build RCSB search query
        search_query = {
            "query": {
                "type": "group",
                "logical_operator": "and",
                "nodes": []
            },
            "return_type": "entry",
            "request_options": {
                "results_content_type": ["experimental"],
                "sort": [{"sort_by": "score", "direction": "desc"}],
                "pager": {"start": 0, "rows": 50}
            }
        }

        # Add text search if provided
        if 'text' in query:
            search_query['query']['nodes'].append({
                "type": "terminal",
                "service": "full_text",
                "parameters": {"value": query['text']}
            })

        # Add resolution filter
        if 'max_resolution' in query:
            search_query['query']['nodes'].append({
                "type": "terminal",
                "service": "text",
                "parameters": {
                    "attribute": "rcsb_entry_info.resolution_combined",
                    "operator": "less_or_equal",
                    "value": query['max_resolution']
                }
            })

        try:
            response = requests.post(
                self.pdb_search_api,
                json=search_query,
                headers={'Content-Type': 'application/json'},
                timeout=30
            )

            if response.status_code == 200:
                results = response.json()
                pdb_ids = [hit['identifier'] for hit in results.get('result_set', [])]

                structures = []
                for pdb_id in pdb_ids[:20]:  # Limit to 20
                    structure = self.get_pdb_metadata(pdb_id)
                    if structure:
                        structures.append(structure)

                return structures

        except Exception as e:
            logger.warning(f"Advanced PDB search failed: {e}")

        return []

    def get_pdb_metadata(self, pdb_id: str) -> Optional[ProteinStructure]:
        """Get metadata for a PDB entry"""
        try:
            response = requests.get(
                f"{self.pdb_api}/core/entry/{pdb_id}",
                timeout=10
            )

            if response.status_code == 200:
                data = response.json()

                # Determine experimental method
                method = data.get('exptl', [{}])[0].get('method', '').upper()
                if 'X-RAY' in method:
                    source = StructureSource.PDB_XRAY
                elif 'NMR' in method:
                    source = StructureSource.PDB_NMR
                elif 'ELECTRON' in method or 'CRYO' in method:
                    source = StructureSource.PDB_CRYO_EM
                else:
                    source = StructureSource.UNKNOWN

                # Get resolution
                resolution = None
                if 'rcsb_entry_info' in data:
                    resolution = data['rcsb_entry_info'].get('resolution_combined', [None])[0]

                # Assess quality
                quality = self._assess_quality(resolution, source)

                return ProteinStructure(
                    structure_id=pdb_id.upper(),
                    uniprot_id='',  # Would need additional query
                    source=source,
                    resolution=resolution,
                    quality=quality,
                    title=data.get('struct', {}).get('title', ''),
                    release_date=data.get('rcsb_accession_info', {}).get('initial_release_date'),
                    organism=data.get('rcsb_entry_info', {}).get('organism_scientific', '')
                )

        except Exception as e:
            logger.warning(f"Failed to get PDB metadata for {pdb_id}: {e}")

        return None

    def get_alphafold_structure(self, uniprot_id: str) -> Optional[ProteinStructure]:
        """
        Get AlphaFold predicted structure

        Args:
            uniprot_id: UniProt accession ID

        Returns:
            ProteinStructure from AlphaFold or None
        """
        logger.info(f"Fetching AlphaFold structure for: {uniprot_id}")

        try:
            # Get prediction metadata
            response = requests.get(
                f"{self.alphafold_api}/prediction/{uniprot_id}",
                timeout=30
            )

            if response.status_code == 200:
                predictions = response.json()

                if predictions:
                    pred = predictions[0]  # Get first (usually only) prediction

                    # Download the structure
                    pdb_url = pred.get('pdbUrl')
                    if pdb_url:
                        pdb_response = requests.get(pdb_url, timeout=60)

                        if pdb_response.status_code == 200:
                            pdb_content = pdb_response.text

                            # Save to cache
                            file_path = os.path.join(
                                self.cache_dir,
                                f"AF-{uniprot_id}-F1-model_v4.pdb"
                            )
                            with open(file_path, 'w') as f:
                                f.write(pdb_content)

                            # Extract confidence (pLDDT) from B-factor column
                            avg_plddt = self._calculate_average_plddt(pdb_content)

                            return ProteinStructure(
                                structure_id=f"AF-{uniprot_id}",
                                uniprot_id=uniprot_id,
                                source=StructureSource.ALPHAFOLD,
                                quality=self._plddt_to_quality(avg_plddt),
                                file_path=file_path,
                                pdb_content=pdb_content,
                                confidence_score=avg_plddt,
                                sequence_coverage=1.0,
                                title=f"AlphaFold prediction for {uniprot_id}",
                                organism=pred.get('organismScientificName', '')
                            )

            logger.info(f"AlphaFold structure not found for {uniprot_id}")

        except Exception as e:
            logger.warning(f"AlphaFold retrieval failed: {e}")

        return None

    def download_pdb_structure(self, structure: ProteinStructure) -> ProteinStructure:
        """
        Download PDB file for a structure

        Args:
            structure: ProteinStructure object to download

        Returns:
            Updated ProteinStructure with file path and content
        """
        if structure.file_path and os.path.exists(structure.file_path):
            with open(structure.file_path, 'r') as f:
                structure.pdb_content = f.read()
            return structure

        pdb_id = structure.structure_id.lower()
        file_path = os.path.join(self.cache_dir, f"{pdb_id}.pdb")

        try:
            response = requests.get(
                f"{self.pdb_download_url}/{pdb_id}.pdb",
                timeout=60
            )

            if response.status_code == 200:
                pdb_content = response.text

                with open(file_path, 'w') as f:
                    f.write(pdb_content)

                structure.file_path = file_path
                structure.pdb_content = pdb_content

                # Extract ligand information
                structure.ligands = self._extract_ligands(pdb_content)
                structure.chains = self._extract_chains(pdb_content)

                logger.info(f"Downloaded PDB structure: {pdb_id}")

        except Exception as e:
            logger.warning(f"Failed to download PDB {pdb_id}: {e}")

        return structure

    def find_binding_sites(self, structure: ProteinStructure) -> List[BindingSiteInfo]:
        """
        Find potential binding sites in structure

        Args:
            structure: ProteinStructure to analyze

        Returns:
            List of identified binding sites
        """
        binding_sites = []

        # If structure has ligands, use ligand-based binding site detection
        if structure.ligands:
            for i, ligand in enumerate(structure.ligands):
                site = BindingSiteInfo(
                    site_id=f"site_{i+1}",
                    residues=[],  # Would be populated by binding site analysis
                    ligand_id=ligand.get('resname'),
                    ligand_name=ligand.get('resname')
                )
                binding_sites.append(site)

        # For structures without ligands, would use fpocket or similar
        # This is a simplified implementation
        if not binding_sites:
            # Add a predicted site (placeholder)
            binding_sites.append(BindingSiteInfo(
                site_id="predicted_site_1",
                residues=[],
                druggability_score=0.5
            ))

        structure.binding_sites = binding_sites
        return binding_sites

    def compare_structures(self, struct1: ProteinStructure,
                          struct2: ProteinStructure) -> Dict:
        """
        Compare two structures for the same protein

        Args:
            struct1: First structure
            struct2: Second structure

        Returns:
            Comparison results
        """
        comparison = {
            'structure_1': struct1.structure_id,
            'structure_2': struct2.structure_id,
            'source_1': struct1.source.value,
            'source_2': struct2.source.value,
            'quality_1': struct1.quality.value,
            'quality_2': struct2.quality.value,
            'recommendation': None
        }

        # Compare quality scores
        quality_order = [
            StructureQuality.EXCELLENT,
            StructureQuality.GOOD,
            StructureQuality.MODERATE,
            StructureQuality.LOW,
            StructureQuality.UNKNOWN
        ]

        idx1 = quality_order.index(struct1.quality)
        idx2 = quality_order.index(struct2.quality)

        if idx1 < idx2:
            comparison['recommendation'] = struct1.structure_id
        elif idx2 < idx1:
            comparison['recommendation'] = struct2.structure_id
        else:
            # Same quality - prefer experimental over predicted
            if struct1.source != StructureSource.ALPHAFOLD:
                comparison['recommendation'] = struct1.structure_id
            else:
                comparison['recommendation'] = struct2.structure_id

        return comparison

    def _create_structure_from_pdb_mapping(self, pdb_id: str,
                                           uniprot_id: str,
                                           mappings: Dict) -> Optional[ProteinStructure]:
        """Create ProteinStructure from PDBe mapping data"""
        try:
            # Get additional metadata
            metadata = self.get_pdb_metadata(pdb_id)

            if metadata:
                metadata.uniprot_id = uniprot_id

                # Calculate sequence coverage from mappings
                chains = []
                total_coverage = 0
                chain_count = 0

                for chain_data in mappings:
                    chain_id = chain_data.get('chain_id', '')
                    chains.append(chain_id)

                    # Coverage based on mapped ranges
                    unp_start = chain_data.get('unp_start', 0)
                    unp_end = chain_data.get('unp_end', 0)

                    if unp_end > unp_start:
                        # Approximate coverage (would need full sequence length)
                        coverage = (unp_end - unp_start) / 500  # Assuming avg protein ~500aa
                        total_coverage += min(1.0, coverage)
                        chain_count += 1

                if chain_count > 0:
                    metadata.sequence_coverage = total_coverage / chain_count

                metadata.chains = list(set(chains))
                return metadata

        except Exception as e:
            logger.warning(f"Failed to process PDB mapping for {pdb_id}: {e}")

        return None

    def _select_best_structure(self, structures: List[ProteinStructure]) -> Optional[ProteinStructure]:
        """Select the best structure from a list"""
        if not structures:
            return None

        # Sort by quality (resolution for X-ray, pLDDT for AlphaFold)
        def quality_score(s: ProteinStructure) -> Tuple[int, float, float]:
            quality_order = {
                StructureQuality.EXCELLENT: 0,
                StructureQuality.GOOD: 1,
                StructureQuality.MODERATE: 2,
                StructureQuality.LOW: 3,
                StructureQuality.UNKNOWN: 4
            }

            # Prefer X-ray with ligands
            source_order = {
                StructureSource.PDB_XRAY: 0,
                StructureSource.PDB_CRYO_EM: 1,
                StructureSource.PDB_NMR: 2,
                StructureSource.ALPHAFOLD: 3,
                StructureSource.UNKNOWN: 4
            }

            return (
                quality_order.get(s.quality, 4),
                source_order.get(s.source, 4),
                s.resolution or 10.0
            )

        sorted_structures = sorted(structures, key=quality_score)
        return sorted_structures[0]

    def _assess_quality(self, resolution: Optional[float],
                        source: StructureSource) -> StructureQuality:
        """Assess structure quality based on resolution and method"""
        if source == StructureSource.PDB_NMR:
            return StructureQuality.GOOD  # NMR doesn't have resolution

        if resolution is None:
            return StructureQuality.UNKNOWN

        if resolution <= self.resolution_thresholds[StructureQuality.EXCELLENT]:
            return StructureQuality.EXCELLENT
        elif resolution <= self.resolution_thresholds[StructureQuality.GOOD]:
            return StructureQuality.GOOD
        elif resolution <= self.resolution_thresholds[StructureQuality.MODERATE]:
            return StructureQuality.MODERATE
        else:
            return StructureQuality.LOW

    def _plddt_to_quality(self, plddt: float) -> StructureQuality:
        """Convert AlphaFold pLDDT score to quality rating"""
        if plddt >= 90:
            return StructureQuality.EXCELLENT
        elif plddt >= 70:
            return StructureQuality.GOOD
        elif plddt >= 50:
            return StructureQuality.MODERATE
        else:
            return StructureQuality.LOW

    def _calculate_average_plddt(self, pdb_content: str) -> float:
        """Calculate average pLDDT from AlphaFold PDB B-factors"""
        b_factors = []

        for line in pdb_content.split('\n'):
            if line.startswith('ATOM'):
                try:
                    # B-factor is in columns 61-66
                    b_factor = float(line[60:66].strip())
                    b_factors.append(b_factor)
                except (ValueError, IndexError):
                    continue

        if b_factors:
            return sum(b_factors) / len(b_factors)
        return 0.0

    def _extract_ligands(self, pdb_content: str) -> List[Dict]:
        """Extract ligand information from PDB content"""
        ligands = []
        seen_ligands = set()

        for line in pdb_content.split('\n'):
            if line.startswith('HETATM'):
                resname = line[17:20].strip()
                chain = line[21]
                resnum = line[22:26].strip()

                # Skip water
                if resname in ['HOH', 'WAT']:
                    continue

                key = (resname, chain, resnum)
                if key not in seen_ligands:
                    seen_ligands.add(key)
                    ligands.append({
                        'resname': resname,
                        'chain': chain,
                        'resnum': int(resnum) if resnum.isdigit() else resnum
                    })

        return ligands

    def _extract_chains(self, pdb_content: str) -> List[str]:
        """Extract chain IDs from PDB content"""
        chains = set()

        for line in pdb_content.split('\n'):
            if line.startswith('ATOM') or line.startswith('HETATM'):
                chain = line[21]
                if chain.strip():
                    chains.add(chain)

        return sorted(list(chains))


# Convenience functions
def get_structure_for_target(uniprot_id: str) -> Optional[ProteinStructure]:
    """
    Main entry point for structure retrieval

    Automatically selects best available structure from PDB or AlphaFold

    Args:
        uniprot_id: UniProt accession ID

    Returns:
        Best available ProteinStructure
    """
    retrieval = StructureRetrieval()
    return retrieval.get_structure(uniprot_id)


def search_pdb(query: str, max_resolution: float = 3.0) -> List[ProteinStructure]:
    """
    Search PDB with text query

    Args:
        query: Search text
        max_resolution: Maximum resolution filter

    Returns:
        List of matching structures
    """
    retrieval = StructureRetrieval()
    return retrieval.search_pdb_advanced({
        'text': query,
        'max_resolution': max_resolution
    })


if __name__ == "__main__":
    # Example usage
    print("\n=== Structure Retrieval Demo ===\n")

    # Test with EGFR (known to have many PDB structures)
    uniprot_id = "P00533"  # EGFR

    retrieval = StructureRetrieval()

    print(f"Searching structures for UniProt: {uniprot_id}")
    print("-" * 50)

    # Get best structure
    structure = retrieval.get_structure(uniprot_id)

    if structure:
        print(f"\nBest Structure Found:")
        print(f"  ID: {structure.structure_id}")
        print(f"  Source: {structure.source.value}")
        print(f"  Quality: {structure.quality.value}")
        print(f"  Resolution: {structure.resolution or 'N/A'} Å")
        print(f"  Chains: {', '.join(structure.chains)}")
        print(f"  Ligands: {len(structure.ligands)}")
        print(f"  Coverage: {structure.sequence_coverage:.1%}")

        if structure.file_path:
            print(f"  File: {structure.file_path}")
    else:
        print("No structure found")

    # Test AlphaFold
    print("\n" + "=" * 50)
    print("Testing AlphaFold retrieval...")

    af_structure = retrieval.get_alphafold_structure("P04637")  # p53

    if af_structure:
        print(f"\nAlphaFold Structure:")
        print(f"  ID: {af_structure.structure_id}")
        print(f"  Confidence (pLDDT): {af_structure.confidence_score:.1f}")
        print(f"  Quality: {af_structure.quality.value}")
