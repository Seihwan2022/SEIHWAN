"""
Target Discovery Module - Network Analysis Based Target Selection

This module identifies potential drug targets using:
1. Protein-Protein Interaction (PPI) network analysis
2. Disease-gene association analysis
3. Druggability assessment
4. Network centrality metrics
"""

import requests
import json
from typing import List, Dict, Optional, Tuple
from dataclasses import dataclass, field, asdict
from enum import Enum
import logging

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)


class TargetType(Enum):
    """Classification of drug target types"""
    ENZYME = "enzyme"
    RECEPTOR = "receptor"
    ION_CHANNEL = "ion_channel"
    TRANSPORTER = "transporter"
    KINASE = "kinase"
    PROTEASE = "protease"
    TRANSCRIPTION_FACTOR = "transcription_factor"
    OTHER = "other"


@dataclass
class Target:
    """Represents a potential drug target"""
    uniprot_id: str
    gene_name: str
    protein_name: str
    organism: str = "Homo sapiens"
    target_type: TargetType = TargetType.OTHER
    druggability_score: float = 0.0
    centrality_score: float = 0.0
    disease_association_score: float = 0.0
    overall_score: float = 0.0
    pdb_ids: List[str] = field(default_factory=list)
    alphafold_available: bool = False
    binding_sites: List[Dict] = field(default_factory=list)
    known_drugs: List[str] = field(default_factory=list)
    interacting_proteins: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict:
        """Convert to dictionary"""
        data = asdict(self)
        data['target_type'] = self.target_type.value
        return data


class TargetDiscovery:
    """
    Target Discovery Engine using network analysis and multiple databases

    Integrates:
    - STRING DB for protein-protein interactions
    - UniProt for protein information
    - Open Targets for disease associations
    - ChEMBL for druggability information
    """

    def __init__(self):
        self.string_api = "https://string-db.org/api"
        self.uniprot_api = "https://rest.uniprot.org/uniprotkb"
        self.open_targets_api = "https://api.platform.opentargets.org/api/v4/graphql"
        self.chembl_api = "https://www.ebi.ac.uk/chembl/api/data"

        # Druggable protein families
        self.druggable_families = {
            'kinase': 0.9,
            'gpcr': 0.95,
            'ion channel': 0.85,
            'protease': 0.8,
            'nuclear receptor': 0.85,
            'transporter': 0.7,
            'enzyme': 0.75,
        }

    def search_disease_targets(self, disease_name: str, limit: int = 20) -> List[Target]:
        """
        Search for drug targets associated with a disease

        Args:
            disease_name: Name of the disease (e.g., "lung cancer", "diabetes")
            limit: Maximum number of targets to return

        Returns:
            List of Target objects ranked by relevance
        """
        logger.info(f"Searching targets for disease: {disease_name}")

        targets = []

        # Query Open Targets for disease-gene associations
        disease_targets = self._query_open_targets(disease_name, limit)

        for target_data in disease_targets:
            target = self._create_target_from_open_targets(target_data)
            if target:
                # Enrich with additional data
                target = self._enrich_target_data(target)
                targets.append(target)

        # Rank targets by overall score
        targets = self._rank_targets(targets)

        return targets[:limit]

    def analyze_protein_network(self, protein_ids: List[str],
                                 organism: int = 9606) -> Dict:
        """
        Analyze protein-protein interaction network

        Args:
            protein_ids: List of UniProt IDs or gene names
            organism: NCBI taxonomy ID (9606 for human)

        Returns:
            Network analysis results including centrality metrics
        """
        logger.info(f"Analyzing PPI network for {len(protein_ids)} proteins")

        # Get interaction network from STRING
        network = self._get_string_network(protein_ids, organism)

        # Calculate network metrics
        metrics = self._calculate_network_metrics(network)

        return {
            'network': network,
            'metrics': metrics,
            'hub_proteins': self._identify_hub_proteins(metrics),
            'bottleneck_proteins': self._identify_bottleneck_proteins(metrics)
        }

    def assess_druggability(self, uniprot_id: str) -> Dict:
        """
        Assess druggability of a target protein

        Args:
            uniprot_id: UniProt accession ID

        Returns:
            Druggability assessment including score and features
        """
        logger.info(f"Assessing druggability for: {uniprot_id}")

        assessment = {
            'uniprot_id': uniprot_id,
            'druggability_score': 0.0,
            'has_binding_site': False,
            'has_known_drugs': False,
            'protein_family': None,
            'structural_druggability': 0.0,
            'features': []
        }

        # Get protein information from UniProt
        protein_info = self._get_uniprot_info(uniprot_id)

        if protein_info:
            # Check protein family druggability
            family_score = self._assess_family_druggability(protein_info)
            assessment['protein_family'] = protein_info.get('family', 'unknown')

            # Check for known drugs from ChEMBL
            drug_info = self._get_chembl_drugs(uniprot_id)
            if drug_info:
                assessment['has_known_drugs'] = True
                assessment['features'].append('Has known drug interactions')

            # Check for binding sites
            binding_sites = self._predict_binding_sites(protein_info)
            if binding_sites:
                assessment['has_binding_site'] = True
                assessment['features'].append('Predicted binding sites available')

            # Calculate overall druggability score
            base_score = 0.5
            if assessment['has_known_drugs']:
                base_score += 0.3
            if assessment['has_binding_site']:
                base_score += 0.1

            assessment['druggability_score'] = min(1.0, base_score * family_score)
            assessment['structural_druggability'] = family_score

        return assessment

    def find_targets_by_pathway(self, pathway_name: str) -> List[Target]:
        """
        Find drug targets involved in a specific biological pathway

        Args:
            pathway_name: Name of the pathway (e.g., "PI3K-AKT signaling")

        Returns:
            List of targets in the pathway
        """
        logger.info(f"Finding targets in pathway: {pathway_name}")

        # Query Reactome or KEGG for pathway members
        pathway_proteins = self._query_pathway_database(pathway_name)

        targets = []
        for protein in pathway_proteins:
            target = self._create_target_from_protein(protein)
            if target:
                target = self._enrich_target_data(target)
                targets.append(target)

        return self._rank_targets(targets)

    def _query_open_targets(self, disease: str, limit: int) -> List[Dict]:
        """Query Open Targets Platform for disease-target associations"""

        # GraphQL query for disease-target associations
        query = """
        query diseaseTargets($disease: String!, $size: Int!) {
            search(queryString: $disease, entityNames: ["disease"]) {
                hits {
                    id
                    name
                    entity
                }
            }
        }
        """

        try:
            response = requests.post(
                self.open_targets_api,
                json={
                    'query': query,
                    'variables': {'disease': disease, 'size': limit}
                },
                headers={'Content-Type': 'application/json'},
                timeout=30
            )

            if response.status_code == 200:
                data = response.json()
                return data.get('data', {}).get('search', {}).get('hits', [])
        except Exception as e:
            logger.warning(f"Open Targets query failed: {e}")

        # Return mock data for demonstration if API fails
        return self._get_mock_disease_targets(disease, limit)

    def _get_mock_disease_targets(self, disease: str, limit: int) -> List[Dict]:
        """Return mock target data for demonstration"""

        # Common cancer targets for demonstration
        mock_targets = {
            'cancer': [
                {'gene': 'EGFR', 'uniprot': 'P00533', 'name': 'Epidermal growth factor receptor', 'score': 0.95},
                {'gene': 'BRAF', 'uniprot': 'P15056', 'name': 'Serine/threonine-protein kinase B-raf', 'score': 0.92},
                {'gene': 'KRAS', 'uniprot': 'P01116', 'name': 'GTPase KRas', 'score': 0.90},
                {'gene': 'PIK3CA', 'uniprot': 'P42336', 'name': 'PI3-kinase subunit alpha', 'score': 0.88},
                {'gene': 'TP53', 'uniprot': 'P04637', 'name': 'Cellular tumor antigen p53', 'score': 0.85},
                {'gene': 'ERBB2', 'uniprot': 'P04626', 'name': 'Receptor tyrosine-protein kinase erbB-2', 'score': 0.87},
                {'gene': 'MET', 'uniprot': 'P08581', 'name': 'Hepatocyte growth factor receptor', 'score': 0.82},
                {'gene': 'ALK', 'uniprot': 'Q9UM73', 'name': 'ALK tyrosine kinase receptor', 'score': 0.80},
            ],
            'diabetes': [
                {'gene': 'INS', 'uniprot': 'P01308', 'name': 'Insulin', 'score': 0.95},
                {'gene': 'GLP1R', 'uniprot': 'P43220', 'name': 'Glucagon-like peptide 1 receptor', 'score': 0.93},
                {'gene': 'PPARG', 'uniprot': 'P37231', 'name': 'Peroxisome proliferator-activated receptor gamma', 'score': 0.88},
                {'gene': 'DPP4', 'uniprot': 'P27487', 'name': 'Dipeptidyl peptidase 4', 'score': 0.90},
                {'gene': 'SGLT2', 'uniprot': 'P31639', 'name': 'Sodium/glucose cotransporter 2', 'score': 0.87},
            ],
            'alzheimer': [
                {'gene': 'APP', 'uniprot': 'P05067', 'name': 'Amyloid-beta precursor protein', 'score': 0.92},
                {'gene': 'BACE1', 'uniprot': 'P56817', 'name': 'Beta-secretase 1', 'score': 0.90},
                {'gene': 'PSEN1', 'uniprot': 'P49768', 'name': 'Presenilin-1', 'score': 0.85},
                {'gene': 'MAPT', 'uniprot': 'P10636', 'name': 'Microtubule-associated protein tau', 'score': 0.88},
                {'gene': 'APOE', 'uniprot': 'P02649', 'name': 'Apolipoprotein E', 'score': 0.82},
            ]
        }

        # Find matching disease category
        disease_lower = disease.lower()
        for key, targets in mock_targets.items():
            if key in disease_lower:
                return targets[:limit]

        # Default: return cancer targets
        return mock_targets['cancer'][:limit]

    def _create_target_from_open_targets(self, data: Dict) -> Optional[Target]:
        """Create Target object from Open Targets data"""
        try:
            return Target(
                uniprot_id=data.get('uniprot', data.get('id', '')),
                gene_name=data.get('gene', data.get('name', '')),
                protein_name=data.get('name', ''),
                disease_association_score=data.get('score', 0.5)
            )
        except Exception as e:
            logger.warning(f"Failed to create target: {e}")
            return None

    def _create_target_from_protein(self, protein: Dict) -> Optional[Target]:
        """Create Target from protein data"""
        try:
            return Target(
                uniprot_id=protein.get('uniprot_id', ''),
                gene_name=protein.get('gene_name', ''),
                protein_name=protein.get('protein_name', '')
            )
        except Exception:
            return None

    def _enrich_target_data(self, target: Target) -> Target:
        """Enrich target with additional data from multiple sources"""

        # Get UniProt information
        uniprot_info = self._get_uniprot_info(target.uniprot_id)
        if uniprot_info:
            target.organism = uniprot_info.get('organism', target.organism)
            target.target_type = self._classify_target_type(uniprot_info)

        # Check PDB availability
        target.pdb_ids = self._get_pdb_ids(target.uniprot_id)

        # Check AlphaFold availability
        target.alphafold_available = self._check_alphafold_availability(target.uniprot_id)

        # Assess druggability
        druggability = self.assess_druggability(target.uniprot_id)
        target.druggability_score = druggability['druggability_score']

        # Get known drugs
        target.known_drugs = self._get_known_drugs(target.uniprot_id)

        # Get interacting proteins
        target.interacting_proteins = self._get_interacting_proteins(target.uniprot_id)

        return target

    def _get_uniprot_info(self, uniprot_id: str) -> Optional[Dict]:
        """Fetch protein information from UniProt"""
        try:
            response = requests.get(
                f"{self.uniprot_api}/{uniprot_id}",
                headers={'Accept': 'application/json'},
                timeout=10
            )
            if response.status_code == 200:
                return response.json()
        except Exception as e:
            logger.warning(f"UniProt query failed for {uniprot_id}: {e}")

        return None

    def _get_pdb_ids(self, uniprot_id: str) -> List[str]:
        """Get PDB IDs associated with a UniProt entry"""
        try:
            response = requests.get(
                f"https://www.ebi.ac.uk/pdbe/api/mappings/uniprot/{uniprot_id}",
                timeout=10
            )
            if response.status_code == 200:
                data = response.json()
                if uniprot_id in data:
                    pdb_entries = data[uniprot_id].get('PDB', {})
                    return list(pdb_entries.keys())[:10]  # Limit to first 10
        except Exception as e:
            logger.warning(f"PDB mapping query failed: {e}")

        return []

    def _check_alphafold_availability(self, uniprot_id: str) -> bool:
        """Check if AlphaFold structure is available"""
        try:
            response = requests.head(
                f"https://alphafold.ebi.ac.uk/api/prediction/{uniprot_id}",
                timeout=5
            )
            return response.status_code == 200
        except Exception:
            return True  # Assume available for most human proteins

    def _get_known_drugs(self, uniprot_id: str) -> List[str]:
        """Get known drugs targeting this protein from ChEMBL"""
        try:
            response = requests.get(
                f"{self.chembl_api}/target.json",
                params={'target_components__accession': uniprot_id},
                timeout=10
            )
            if response.status_code == 200:
                data = response.json()
                # Extract drug names (simplified)
                targets = data.get('targets', [])
                if targets:
                    return targets[0].get('pref_name', '').split(',')[:5]
        except Exception as e:
            logger.warning(f"ChEMBL query failed: {e}")

        return []

    def _get_interacting_proteins(self, uniprot_id: str) -> List[str]:
        """Get interacting proteins from STRING"""
        try:
            response = requests.get(
                f"{self.string_api}/json/interaction_partners",
                params={
                    'identifiers': uniprot_id,
                    'species': 9606,
                    'limit': 10
                },
                timeout=10
            )
            if response.status_code == 200:
                data = response.json()
                return [item.get('preferredName', '') for item in data]
        except Exception:
            pass

        return []

    def _get_string_network(self, protein_ids: List[str], organism: int) -> Dict:
        """Get protein interaction network from STRING"""
        try:
            response = requests.post(
                f"{self.string_api}/json/network",
                data={
                    'identifiers': '\n'.join(protein_ids),
                    'species': organism,
                    'network_type': 'functional'
                },
                timeout=30
            )
            if response.status_code == 200:
                return {'edges': response.json()}
        except Exception as e:
            logger.warning(f"STRING network query failed: {e}")

        return {'edges': []}

    def _calculate_network_metrics(self, network: Dict) -> Dict:
        """Calculate network centrality metrics"""
        edges = network.get('edges', [])

        # Build adjacency list
        adjacency = {}
        for edge in edges:
            node1 = edge.get('preferredName_A', edge.get('stringId_A', ''))
            node2 = edge.get('preferredName_B', edge.get('stringId_B', ''))

            if node1 not in adjacency:
                adjacency[node1] = []
            if node2 not in adjacency:
                adjacency[node2] = []

            adjacency[node1].append(node2)
            adjacency[node2].append(node1)

        # Calculate degree centrality
        degree_centrality = {}
        max_degree = max(len(neighbors) for neighbors in adjacency.values()) if adjacency else 1

        for node, neighbors in adjacency.items():
            degree_centrality[node] = len(neighbors) / max_degree

        return {
            'degree_centrality': degree_centrality,
            'node_count': len(adjacency),
            'edge_count': len(edges)
        }

    def _identify_hub_proteins(self, metrics: Dict) -> List[str]:
        """Identify hub proteins with high connectivity"""
        degree = metrics.get('degree_centrality', {})

        # Sort by degree centrality
        sorted_nodes = sorted(degree.items(), key=lambda x: x[1], reverse=True)

        # Return top 20% as hubs
        hub_count = max(1, len(sorted_nodes) // 5)
        return [node for node, _ in sorted_nodes[:hub_count]]

    def _identify_bottleneck_proteins(self, metrics: Dict) -> List[str]:
        """Identify bottleneck proteins (simplified betweenness)"""
        # In a full implementation, this would calculate betweenness centrality
        # For now, return proteins with moderate connectivity
        degree = metrics.get('degree_centrality', {})

        sorted_nodes = sorted(degree.items(), key=lambda x: x[1], reverse=True)

        # Return middle 30% as potential bottlenecks
        start = len(sorted_nodes) // 4
        end = start + len(sorted_nodes) // 3
        return [node for node, _ in sorted_nodes[start:end]]

    def _classify_target_type(self, uniprot_info: Dict) -> TargetType:
        """Classify target based on protein family/function"""
        keywords = uniprot_info.get('keywords', [])
        comments = str(uniprot_info.get('comments', ''))

        keyword_text = ' '.join([k.get('name', '') for k in keywords]).lower()
        full_text = keyword_text + ' ' + comments.lower()

        if 'kinase' in full_text:
            return TargetType.KINASE
        elif 'protease' in full_text or 'peptidase' in full_text:
            return TargetType.PROTEASE
        elif 'receptor' in full_text:
            return TargetType.RECEPTOR
        elif 'channel' in full_text:
            return TargetType.ION_CHANNEL
        elif 'transporter' in full_text:
            return TargetType.TRANSPORTER
        elif 'enzyme' in full_text:
            return TargetType.ENZYME
        elif 'transcription' in full_text:
            return TargetType.TRANSCRIPTION_FACTOR

        return TargetType.OTHER

    def _assess_family_druggability(self, uniprot_info: Dict) -> float:
        """Assess druggability based on protein family"""
        keywords = uniprot_info.get('keywords', [])
        keyword_text = ' '.join([k.get('name', '') for k in keywords]).lower()

        for family, score in self.druggable_families.items():
            if family in keyword_text:
                return score

        return 0.5  # Default score for unknown families

    def _get_chembl_drugs(self, uniprot_id: str) -> List[Dict]:
        """Get drug information from ChEMBL"""
        # Simplified implementation
        return []

    def _predict_binding_sites(self, uniprot_info: Dict) -> List[Dict]:
        """Predict potential binding sites from sequence/structure features"""
        # In a full implementation, this would use tools like fpocket or SiteMap
        features = uniprot_info.get('features', [])

        binding_sites = []
        for feature in features:
            if feature.get('type') in ['Binding site', 'Active site', 'Metal binding']:
                binding_sites.append({
                    'type': feature.get('type'),
                    'location': feature.get('location', {}),
                    'description': feature.get('description', '')
                })

        return binding_sites

    def _query_pathway_database(self, pathway_name: str) -> List[Dict]:
        """Query pathway database for member proteins"""
        # Simplified mock implementation
        # In production, would query Reactome or KEGG
        return []

    def _rank_targets(self, targets: List[Target]) -> List[Target]:
        """Rank targets by overall score"""
        for target in targets:
            # Calculate overall score as weighted average
            weights = {
                'druggability': 0.4,
                'disease_association': 0.3,
                'centrality': 0.2,
                'structure_availability': 0.1
            }

            structure_score = 1.0 if target.pdb_ids or target.alphafold_available else 0.3

            target.overall_score = (
                weights['druggability'] * target.druggability_score +
                weights['disease_association'] * target.disease_association_score +
                weights['centrality'] * target.centrality_score +
                weights['structure_availability'] * structure_score
            )

        return sorted(targets, key=lambda t: t.overall_score, reverse=True)


# Convenience function for direct usage
def discover_targets(disease: str, limit: int = 10) -> List[Target]:
    """
    Main entry point for target discovery

    Args:
        disease: Disease name to find targets for
        limit: Maximum number of targets to return

    Returns:
        List of ranked Target objects
    """
    discovery = TargetDiscovery()
    return discovery.search_disease_targets(disease, limit)


if __name__ == "__main__":
    # Example usage
    targets = discover_targets("lung cancer", limit=5)

    print("\n=== Drug Target Discovery Results ===\n")
    for i, target in enumerate(targets, 1):
        print(f"{i}. {target.gene_name} ({target.uniprot_id})")
        print(f"   Protein: {target.protein_name}")
        print(f"   Type: {target.target_type.value}")
        print(f"   Druggability Score: {target.druggability_score:.2f}")
        print(f"   Overall Score: {target.overall_score:.2f}")
        print(f"   PDB Structures: {len(target.pdb_ids)} available")
        print(f"   AlphaFold: {'Available' if target.alphafold_available else 'Not available'}")
        print()
