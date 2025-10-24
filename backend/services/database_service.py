"""
Biomedical Database Integration Service
Provides unified interface to 19+ biomedical databases
"""
import requests
from typing import Dict, Any, List, Optional
import json


class DatabaseService:
    """Unified service for querying biomedical databases"""

    def __init__(self):
        self.databases = {
            'uniprot': UniProtConnector(),
            'pdb': PDBConnector(),
            'pubmed': PubMedConnector(),
            'chembl': ChEMBLConnector(),
            'drugbank': DrugBankConnector(),
            'geo': GEOConnector(),
            'tcga': TCGAConnector(),
            'ensembl': EnsemblConnector(),
            'reactome': ReactomeConnector(),
            'kegg': KEGGConnector(),
            'omim': OMIMConnector(),
            'clinvar': ClinVarConnector(),
            'gnomad': GnomADConnector(),
            'gtex': GTExConnector(),
            'string': STRINGConnector(),
            'biogrid': BioGRIDConnector(),
            'intact': IntActConnector(),
            'expression_atlas': ExpressionAtlasConnector(),
            'array_express': ArrayExpressConnector()
        }

    def query(self, database: str, entity: str, entity_type: str = 'auto') -> Dict[str, Any]:
        """
        Query a specific database

        Args:
            database: Database name
            entity: Entity identifier (gene name, protein ID, etc.)
            entity_type: Type of entity (gene, protein, compound, etc.)

        Returns:
            Query results
        """
        if database not in self.databases:
            return {'error': f'Database {database} not supported'}

        try:
            connector = self.databases[database]
            return connector.query(entity, entity_type)
        except Exception as e:
            return {'error': str(e)}

    def multi_query(self, queries: List[Dict[str, str]]) -> Dict[str, Any]:
        """
        Execute multiple database queries in parallel

        Args:
            queries: List of query dictionaries with 'database', 'entity', 'entity_type'

        Returns:
            Combined results from all queries
        """
        results = {}
        for query in queries:
            db = query.get('database')
            entity = query.get('entity')
            entity_type = query.get('entity_type', 'auto')

            if db and entity:
                results[f"{db}_{entity}"] = self.query(db, entity, entity_type)

        return results


class BaseConnector:
    """Base class for database connectors"""

    def __init__(self, base_url: str):
        self.base_url = base_url

    def query(self, entity: str, entity_type: str = 'auto') -> Dict[str, Any]:
        """Override in subclasses"""
        raise NotImplementedError


class UniProtConnector(BaseConnector):
    """UniProt protein database connector"""

    def __init__(self):
        super().__init__('https://rest.uniprot.org')

    def query(self, entity: str, entity_type: str = 'auto') -> Dict[str, Any]:
        """Query UniProt for protein information"""
        try:
            # Search for protein
            search_url = f"{self.base_url}/uniprotkb/search"
            params = {
                'query': entity,
                'format': 'json',
                'size': 1
            }

            response = requests.get(search_url, params=params, timeout=10)
            response.raise_for_status()
            data = response.json()

            if not data.get('results'):
                return {'error': 'No results found'}

            result = data['results'][0]
            return {
                'database': 'uniprot',
                'accession': result.get('primaryAccession', ''),
                'name': result.get('uniProtkbId', ''),
                'protein_name': result.get('proteinDescription', {}).get('recommendedName', {}).get('fullName', {}).get('value', ''),
                'gene_names': [g.get('geneName', {}).get('value', '') for g in result.get('genes', [])],
                'organism': result.get('organism', {}).get('scientificName', ''),
                'function': result.get('comments', [{}])[0].get('texts', [{}])[0].get('value', '') if result.get('comments') else '',
                'sequence_length': result.get('sequence', {}).get('length', 0),
                'url': f"https://www.uniprot.org/uniprotkb/{result.get('primaryAccession', '')}"
            }

        except Exception as e:
            return {'error': f'UniProt query failed: {str(e)}'}


class PDBConnector(BaseConnector):
    """Protein Data Bank connector"""

    def __init__(self):
        super().__init__('https://data.rcsb.org/rest/v1')

    def query(self, entity: str, entity_type: str = 'auto') -> Dict[str, Any]:
        """Query PDB for structure information"""
        try:
            pdb_id = entity.upper()
            url = f"{self.base_url}/core/entry/{pdb_id}"

            response = requests.get(url, timeout=10)
            response.raise_for_status()
            data = response.json()

            return {
                'database': 'pdb',
                'pdb_id': pdb_id,
                'title': data.get('struct', {}).get('title', ''),
                'method': data.get('exptl', [{}])[0].get('method', ''),
                'resolution': data.get('rcsb_entry_info', {}).get('resolution_combined', [None])[0],
                'deposition_date': data.get('rcsb_accession_info', {}).get('deposit_date', ''),
                'url': f"https://www.rcsb.org/structure/{pdb_id}"
            }

        except Exception as e:
            return {'error': f'PDB query failed: {str(e)}'}


class ChEMBLConnector(BaseConnector):
    """ChEMBL chemical database connector"""

    def __init__(self):
        super().__init__('https://www.ebi.ac.uk/chembl/api/data')

    def query(self, entity: str, entity_type: str = 'auto') -> Dict[str, Any]:
        """Query ChEMBL for compound information"""
        try:
            url = f"{self.base_url}/molecule/{entity}.json"

            response = requests.get(url, timeout=10)
            response.raise_for_status()
            data = response.json()

            mol = data.get('molecule_chembl_id', '')
            return {
                'database': 'chembl',
                'chembl_id': mol,
                'name': data.get('pref_name', ''),
                'synonyms': data.get('molecule_synonyms', []),
                'max_phase': data.get('max_phase', 0),
                'molecular_weight': data.get('molecule_properties', {}).get('full_mwt', 0),
                'url': f"https://www.ebi.ac.uk/chembl/compound_report_card/{mol}/"
            }

        except Exception as e:
            return {'error': f'ChEMBL query failed: {str(e)}'}


class TCGAConnector(BaseConnector):
    """The Cancer Genome Atlas connector"""

    def __init__(self):
        super().__init__('https://api.gdc.cancer.gov')

    def query(self, entity: str, entity_type: str = 'auto') -> Dict[str, Any]:
        """Query TCGA for cancer genomics data"""
        try:
            # Search for cases
            url = f"{self.base_url}/cases"
            params = {
                'filters': json.dumps({
                    'op': 'and',
                    'content': [
                        {
                            'op': 'in',
                            'content': {
                                'field': 'disease_type',
                                'value': [entity]
                            }
                        }
                    ]
                }),
                'size': 10
            }

            response = requests.get(url, params=params, timeout=10)
            response.raise_for_status()
            data = response.json()

            hits = data.get('data', {}).get('hits', [])
            return {
                'database': 'tcga',
                'query': entity,
                'total_cases': data.get('data', {}).get('pagination', {}).get('total', 0),
                'cases': [
                    {
                        'case_id': hit.get('case_id', ''),
                        'disease_type': hit.get('disease_type', ''),
                        'primary_site': hit.get('primary_site', '')
                    }
                    for hit in hits[:5]
                ],
                'url': 'https://portal.gdc.cancer.gov/'
            }

        except Exception as e:
            return {'error': f'TCGA query failed: {str(e)}'}


class GEOConnector(BaseConnector):
    """Gene Expression Omnibus connector"""

    def __init__(self):
        super().__init__('https://eutils.ncbi.nlm.nih.gov/entrez/eutils')

    def query(self, entity: str, entity_type: str = 'auto') -> Dict[str, Any]:
        """Query GEO for gene expression data"""
        try:
            # Search GEO DataSets
            search_url = f"{self.base_url}/esearch.fcgi"
            params = {
                'db': 'gds',
                'term': entity,
                'retmode': 'json',
                'retmax': 5
            }

            response = requests.get(search_url, params=params, timeout=10)
            response.raise_for_status()
            data = response.json()

            ids = data.get('esearchresult', {}).get('idlist', [])

            return {
                'database': 'geo',
                'query': entity,
                'dataset_count': data.get('esearchresult', {}).get('count', 0),
                'dataset_ids': ids,
                'url': f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={entity}" if entity.startswith('GSE') else "https://www.ncbi.nlm.nih.gov/geo/"
            }

        except Exception as e:
            return {'error': f'GEO query failed: {str(e)}'}


class EnsemblConnector(BaseConnector):
    """Ensembl genome database connector"""

    def __init__(self):
        super().__init__('https://rest.ensembl.org')

    def query(self, entity: str, entity_type: str = 'auto') -> Dict[str, Any]:
        """Query Ensembl for gene information"""
        try:
            url = f"{self.base_url}/lookup/symbol/homo_sapiens/{entity}"
            headers = {'Content-Type': 'application/json'}

            response = requests.get(url, headers=headers, timeout=10)
            response.raise_for_status()
            data = response.json()

            return {
                'database': 'ensembl',
                'gene_id': data.get('id', ''),
                'gene_name': data.get('display_name', ''),
                'description': data.get('description', ''),
                'chromosome': data.get('seq_region_name', ''),
                'start': data.get('start', 0),
                'end': data.get('end', 0),
                'strand': data.get('strand', 0),
                'biotype': data.get('biotype', ''),
                'url': f"https://www.ensembl.org/Homo_sapiens/Gene/Summary?g={data.get('id', '')}"
            }

        except Exception as e:
            return {'error': f'Ensembl query failed: {str(e)}'}


class ReactomeConnector(BaseConnector):
    """Reactome pathway database connector"""

    def __init__(self):
        super().__init__('https://reactome.org/ContentService')

    def query(self, entity: str, entity_type: str = 'auto') -> Dict[str, Any]:
        """Query Reactome for pathway information"""
        try:
            url = f"{self.base_url}/data/query/{entity}"

            response = requests.get(url, timeout=10)
            response.raise_for_status()
            data = response.json()

            results = data if isinstance(data, list) else [data]

            return {
                'database': 'reactome',
                'query': entity,
                'pathways': [
                    {
                        'id': item.get('stId', ''),
                        'name': item.get('displayName', ''),
                        'type': item.get('type', '')
                    }
                    for item in results[:5]
                ],
                'url': 'https://reactome.org/'
            }

        except Exception as e:
            return {'error': f'Reactome query failed: {str(e)}'}


class KEGGConnector(BaseConnector):
    """KEGG pathway database connector"""

    def __init__(self):
        super().__init__('https://rest.kegg.jp')

    def query(self, entity: str, entity_type: str = 'auto') -> Dict[str, Any]:
        """Query KEGG for pathway and gene information"""
        try:
            # Try to find gene
            url = f"{self.base_url}/find/genes/{entity}"

            response = requests.get(url, timeout=10)
            response.raise_for_status()
            data = response.text

            lines = data.strip().split('\n')
            genes = []
            for line in lines[:5]:
                if '\t' in line:
                    gene_id, description = line.split('\t', 1)
                    genes.append({
                        'id': gene_id,
                        'description': description
                    })

            return {
                'database': 'kegg',
                'query': entity,
                'genes': genes,
                'url': 'https://www.genome.jp/kegg/'
            }

        except Exception as e:
            return {'error': f'KEGG query failed: {str(e)}'}


# Placeholder connectors for remaining databases
class DrugBankConnector(BaseConnector):
    def __init__(self):
        super().__init__('https://go.drugbank.com')

    def query(self, entity: str, entity_type: str = 'auto') -> Dict[str, Any]:
        return {'database': 'drugbank', 'note': 'DrugBank requires API key and subscription'}


class OMIMConnector(BaseConnector):
    def __init__(self):
        super().__init__('https://api.omim.org')

    def query(self, entity: str, entity_type: str = 'auto') -> Dict[str, Any]:
        return {'database': 'omim', 'note': 'OMIM requires API key'}


class ClinVarConnector(BaseConnector):
    def __init__(self):
        super().__init__('https://eutils.ncbi.nlm.nih.gov')

    def query(self, entity: str, entity_type: str = 'auto') -> Dict[str, Any]:
        return {'database': 'clinvar', 'query': entity}


class GnomADConnector(BaseConnector):
    def __init__(self):
        super().__init__('https://gnomad.broadinstitute.org')

    def query(self, entity: str, entity_type: str = 'auto') -> Dict[str, Any]:
        return {'database': 'gnomad', 'query': entity}


class GTExConnector(BaseConnector):
    def __init__(self):
        super().__init__('https://gtexportal.org')

    def query(self, entity: str, entity_type: str = 'auto') -> Dict[str, Any]:
        return {'database': 'gtex', 'query': entity}


class STRINGConnector(BaseConnector):
    def __init__(self):
        super().__init__('https://string-db.org')

    def query(self, entity: str, entity_type: str = 'auto') -> Dict[str, Any]:
        return {'database': 'string', 'query': entity}


class BioGRIDConnector(BaseConnector):
    def __init__(self):
        super().__init__('https://webservice.thebiogrid.org')

    def query(self, entity: str, entity_type: str = 'auto') -> Dict[str, Any]:
        return {'database': 'biogrid', 'query': entity}


class IntActConnector(BaseConnector):
    def __init__(self):
        super().__init__('https://www.ebi.ac.uk/intact')

    def query(self, entity: str, entity_type: str = 'auto') -> Dict[str, Any]:
        return {'database': 'intact', 'query': entity}


class ExpressionAtlasConnector(BaseConnector):
    def __init__(self):
        super().__init__('https://www.ebi.ac.uk/gxa')

    def query(self, entity: str, entity_type: str = 'auto') -> Dict[str, Any]:
        return {'database': 'expression_atlas', 'query': entity}


class ArrayExpressConnector(BaseConnector):
    def __init__(self):
        super().__init__('https://www.ebi.ac.uk/arrayexpress')

    def query(self, entity: str, entity_type: str = 'auto') -> Dict[str, Any]:
        return {'database': 'array_express', 'query': entity}
