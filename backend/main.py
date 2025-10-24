"""
Main application file for Biomedical No-Code Platform
A platform for biologists and biomedical researchers to explore data,
visualize results, and test hypotheses without coding
"""
from flask import Flask, render_template, request, jsonify, send_from_directory
from flask_cors import CORS
import os
import sys

# Add backend directory to path
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from config import config
from services.llm_service import LLMService
from services.literature_service import LiteratureService
from services.database_service import DatabaseService
from services.spatial_omics_service import SpatialOmicsService

# Initialize Flask app
app = Flask(__name__,
            template_folder='../templates',
            static_folder='../static')

# Load configuration
env = os.getenv('FLASK_ENV', 'development')
app.config.from_object(config[env])

# Enable CORS
CORS(app, origins=app.config['CORS_ORIGINS'])

# Create data directories
os.makedirs(app.config['PDB_DIR'], exist_ok=True)
os.makedirs(app.config['MOSAIC_DIR'], exist_ok=True)

# Initialize services
llm_service = LLMService(
    provider=app.config['LLM_PROVIDER'],
    api_key=app.config.get('OPENAI_API_KEY') or app.config.get('ANTHROPIC_API_KEY'),
    model=app.config['LLM_MODEL']
)

literature_service = LiteratureService(
    pubmed_api_key=app.config['PUBMED_API_KEY'],
    semantic_scholar_api_key=app.config['SEMANTIC_SCHOLAR_API_KEY']
)

database_service = DatabaseService()

spatial_omics_service = SpatialOmicsService(
    data_dir=app.config['DATA_DIR']
)


@app.route('/')
def index():
    """Render main dashboard"""
    return render_template('dashboard.html')


@app.route('/api/health', methods=['GET'])
def health_check():
    """Health check endpoint"""
    return jsonify({
        'status': 'healthy',
        'version': '1.0.0',
        'services': {
            'llm': 'configured' if llm_service.api_key else 'not_configured',
            'literature': 'available',
            'databases': len(database_service.databases),
            'spatial_omics': 'available'
        }
    })


@app.route('/api/query', methods=['POST'])
def process_natural_language_query():
    """
    Main natural language query endpoint
    Processes user queries and routes to appropriate services
    """
    try:
        data = request.json
        query = data.get('query', '').strip()

        if not query:
            return jsonify({'error': 'Query is required'}), 400

        context = data.get('context', {})

        # Process query with LLM
        parsed_query = llm_service.process_query(query, context)

        # Execute actions based on intent
        results = execute_query(parsed_query)

        # Generate natural language explanation
        explanation = llm_service.generate_explanation(results)

        return jsonify({
            'query': query,
            'parsed': parsed_query,
            'results': results,
            'explanation': explanation
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


def execute_query(parsed_query: dict) -> dict:
    """Execute the parsed query using appropriate services"""
    intent = parsed_query.get('intent')
    parameters = parsed_query.get('parameters', {})
    entities = parsed_query.get('entities', {})
    steps = parsed_query.get('steps', [])

    results = {'intent': intent, 'data': {}}

    for step in steps:
        action = step.get('action')

        if action == 'search_papers':
            query_text = step.get('query', '')
            limit = step.get('limit', 10)
            papers = literature_service.search(query_text, limit)
            results['data']['papers'] = papers

        elif action == 'query_database':
            database = step.get('database', '')
            entity = step.get('entity', '')
            db_results = database_service.query(database, entity)
            results['data'][f'{database}_data'] = db_results

        elif action == 'spatial_query':
            patient_id = step.get('patient_id', '')
            genes = step.get('genes', [])
            spatial_data = spatial_omics_service.query_spatial_expression(
                patient_id, genes
            )
            results['data']['spatial_expression'] = spatial_data

    return results


@app.route('/api/literature/search', methods=['POST'])
def search_literature():
    """Search scientific literature"""
    try:
        data = request.json
        query = data.get('query', '')
        limit = data.get('limit', 10)
        sources = data.get('sources', ['pubmed', 'semantic_scholar'])

        results = literature_service.search(query, limit, sources)

        return jsonify(results)

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/literature/paper/<paper_id>', methods=['GET'])
def get_paper_details(paper_id):
    """Get detailed paper information"""
    try:
        source = request.args.get('source', 'pubmed')
        paper = literature_service.get_paper_details(paper_id, source)

        if paper:
            return jsonify(paper)
        else:
            return jsonify({'error': 'Paper not found'}), 404

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/database/<database_name>/query', methods=['POST'])
def query_database(database_name):
    """Query a specific biomedical database"""
    try:
        data = request.json
        entity = data.get('entity', '')
        entity_type = data.get('entity_type', 'auto')

        results = database_service.query(database_name, entity, entity_type)

        return jsonify(results)

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/databases', methods=['GET'])
def list_databases():
    """List all available databases"""
    return jsonify({
        'databases': list(database_service.databases.keys()),
        'count': len(database_service.databases)
    })


@app.route('/api/spatial/patients', methods=['GET'])
def get_patients():
    """Get list of patients in MOSAIC Window dataset"""
    try:
        cancer_type = request.args.get('cancer_type')
        patients = spatial_omics_service.get_patient_list(cancer_type)

        return jsonify({
            'count': len(patients),
            'patients': patients
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/spatial/patient/<patient_id>', methods=['GET'])
def get_patient_data(patient_id):
    """Get comprehensive patient data"""
    try:
        data = spatial_omics_service.get_patient_data(patient_id)
        return jsonify(data)

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/spatial/expression', methods=['POST'])
def query_spatial_expression():
    """Query spatial gene expression"""
    try:
        data = request.json
        patient_id = data.get('patient_id', '')
        genes = data.get('genes', [])
        region = data.get('region')

        results = spatial_omics_service.query_spatial_expression(
            patient_id, genes, region
        )

        return jsonify(results)

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/spatial/coexpression', methods=['POST'])
def analyze_coexpression():
    """Analyze spatial co-expression of genes"""
    try:
        data = request.json
        patient_id = data.get('patient_id', '')
        gene1 = data.get('gene1', '')
        gene2 = data.get('gene2', '')

        results = spatial_omics_service.analyze_spatial_coexpression(
            patient_id, gene1, gene2
        )

        return jsonify(results)

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/spatial/niches/<patient_id>', methods=['GET'])
def get_spatial_niches(patient_id):
    """Identify spatial niches in patient sample"""
    try:
        results = spatial_omics_service.identify_spatial_niches(patient_id)
        return jsonify(results)

    except Exception as e:
        return jsonify({'error': str(e)}), 500


# Legacy PDB viewer endpoints (keeping existing functionality)
@app.route('/api/load_pdb', methods=['POST'])
def load_pdb():
    """Load PDB structure (legacy endpoint)"""
    from app import load_pdb as legacy_load_pdb
    return legacy_load_pdb()


@app.errorhandler(404)
def not_found(error):
    """Handle 404 errors"""
    return jsonify({'error': 'Endpoint not found'}), 404


@app.errorhandler(500)
def internal_error(error):
    """Handle 500 errors"""
    return jsonify({'error': 'Internal server error'}), 500


if __name__ == '__main__':
    host = app.config['HOST']
    port = app.config['PORT']
    debug = app.config['DEBUG']

    print(f"""
╔══════════════════════════════════════════════════════════════╗
║                                                              ║
║   Biomedical No-Code Platform                                ║
║   For Biologists and Biomedical Researchers                  ║
║                                                              ║
║   Features:                                                  ║
║   • Natural language interface (LLM-powered)                 ║
║   • 26.5M+ scientific papers (PubMed + Semantic Scholar)    ║
║   • 19 biomedical databases                                  ║
║   • MOSAIC Window spatial omics (60 patients, 5 cancers)    ║
║   • Advanced visualizations                                  ║
║   • Hypothesis testing                                       ║
║                                                              ║
║   Server: http://{host}:{port}                           ║
║                                                              ║
╚══════════════════════════════════════════════════════════════╝
    """)

    app.run(host=host, port=port, debug=debug)
