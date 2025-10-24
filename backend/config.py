"""
Configuration settings for Biomedical No-Code Platform
"""
import os
from dotenv import load_dotenv

load_dotenv()


class Config:
    """Base configuration"""
    # Flask settings
    SECRET_KEY = os.getenv('SECRET_KEY', 'dev-secret-key-change-in-production')
    DEBUG = os.getenv('DEBUG', 'False').lower() == 'true'

    # Server settings
    HOST = os.getenv('HOST', '0.0.0.0')
    PORT = int(os.getenv('PORT', 5000))

    # LLM API settings (support multiple providers)
    OPENAI_API_KEY = os.getenv('OPENAI_API_KEY', '')
    ANTHROPIC_API_KEY = os.getenv('ANTHROPIC_API_KEY', '')
    LLM_PROVIDER = os.getenv('LLM_PROVIDER', 'openai')  # 'openai', 'anthropic'
    LLM_MODEL = os.getenv('LLM_MODEL', 'gpt-4')

    # External API keys
    PUBMED_API_KEY = os.getenv('PUBMED_API_KEY', '')
    SEMANTIC_SCHOLAR_API_KEY = os.getenv('SEMANTIC_SCHOLAR_API_KEY', '')

    # Database settings
    DATABASE_URL = os.getenv('DATABASE_URL', 'sqlite:///biomedical_platform.db')

    # Data directories
    BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    DATA_DIR = os.path.join(BASE_DIR, 'data')
    PDB_DIR = os.path.join(DATA_DIR, 'pdb_files')
    MOSAIC_DIR = os.path.join(DATA_DIR, 'mosaic_window')

    # Biomedical database endpoints
    BIOMEDICAL_DATABASES = {
        'uniprot': 'https://rest.uniprot.org',
        'pdb': 'https://data.rcsb.org/rest/v1',
        'pubmed': 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils',
        'chembl': 'https://www.ebi.ac.uk/chembl/api/data',
        'drugbank': 'https://go.drugbank.com/api/v1',
        'geo': 'https://www.ncbi.nlm.nih.gov/geo',
        'tcga': 'https://api.gdc.cancer.gov',
        'ensembl': 'https://rest.ensembl.org',
        'reactome': 'https://reactome.org/ContentService',
        'kegg': 'https://rest.kegg.jp',
        'omim': 'https://api.omim.org/api',
        'clinvar': 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils',
        'gnomad': 'https://gnomad.broadinstitute.org/api',
        'gtex': 'https://gtexportal.org/api/v2',
        'string': 'https://string-db.org/api',
        'biogrid': 'https://webservice.thebiogrid.org',
        'intact': 'https://www.ebi.ac.uk/intact/ws',
        'expression_atlas': 'https://www.ebi.ac.uk/gxa',
        'array_express': 'https://www.ebi.ac.uk/arrayexpress'
    }

    # Cache settings
    CACHE_TIMEOUT = int(os.getenv('CACHE_TIMEOUT', 3600))  # 1 hour

    # Rate limiting
    RATE_LIMIT_PER_MINUTE = int(os.getenv('RATE_LIMIT_PER_MINUTE', 60))

    # CORS settings
    CORS_ORIGINS = os.getenv('CORS_ORIGINS', '*').split(',')


class DevelopmentConfig(Config):
    """Development configuration"""
    DEBUG = True


class ProductionConfig(Config):
    """Production configuration"""
    DEBUG = False


config = {
    'development': DevelopmentConfig,
    'production': ProductionConfig,
    'default': DevelopmentConfig
}
