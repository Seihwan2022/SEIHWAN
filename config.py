"""
Configuration file for Medical Literature and Patent Analysis System
"""
import os
from dotenv import load_dotenv

load_dotenv()

# API Keys (set these in .env file)
OPENAI_API_KEY = os.getenv('OPENAI_API_KEY', '')
ANTHROPIC_API_KEY = os.getenv('ANTHROPIC_API_KEY', '')

# LLM Settings
DEFAULT_LLM_PROVIDER = os.getenv('LLM_PROVIDER', 'openai')  # 'openai', 'anthropic', or 'ollama'
DEFAULT_MODEL = os.getenv('DEFAULT_MODEL', 'gpt-4-turbo-preview')  # or 'claude-3-opus-20240229'
LLM_TEMPERATURE = float(os.getenv('LLM_TEMPERATURE', '0.3'))
MAX_TOKENS = int(os.getenv('MAX_TOKENS', '4000'))

# PubMed Settings
PUBMED_EMAIL = os.getenv('PUBMED_EMAIL', 'your.email@example.com')
PUBMED_API_KEY = os.getenv('PUBMED_API_KEY', '')  # Optional but recommended
PUBMED_MAX_RESULTS = int(os.getenv('PUBMED_MAX_RESULTS', '100'))

# Patent Settings
PATENT_MAX_RESULTS = int(os.getenv('PATENT_MAX_RESULTS', '50'))

# Vector Database Settings
VECTOR_DB_PATH = os.getenv('VECTOR_DB_PATH', './vector_db')
EMBEDDING_MODEL = os.getenv('EMBEDDING_MODEL', 'all-MiniLM-L6-v2')

# Analysis Settings
MIN_CONFIDENCE_SCORE = float(os.getenv('MIN_CONFIDENCE_SCORE', '0.7'))
CHUNK_SIZE = int(os.getenv('CHUNK_SIZE', '1000'))
CHUNK_OVERLAP = int(os.getenv('CHUNK_OVERLAP', '200'))

# Cache Settings
CACHE_DIR = os.getenv('CACHE_DIR', './cache')
CACHE_EXPIRY_DAYS = int(os.getenv('CACHE_EXPIRY_DAYS', '7'))

# Flask Settings
DEBUG = os.getenv('DEBUG', 'True').lower() == 'true'
PORT = int(os.getenv('PORT', '5000'))

# Drug Discovery Categories
DRUG_DISCOVERY_CATEGORIES = [
    'drug_targets',
    'mechanisms_of_action',
    'clinical_trials',
    'safety_efficacy',
    'biomarkers',
    'competitive_landscape',
    'patent_analysis',
    'combination_therapies',
    'drug_repurposing',
    'adverse_effects'
]

# Create necessary directories
os.makedirs(VECTOR_DB_PATH, exist_ok=True)
os.makedirs(CACHE_DIR, exist_ok=True)
