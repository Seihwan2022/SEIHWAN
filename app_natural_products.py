"""
Natural Product Drug Scaffold Discovery AI - Flask Application

천연물 유래 약물 스캐폴드 발굴 AI 웹 애플리케이션
"""

from flask import Flask, render_template, request, jsonify, send_file
from flask_cors import CORS
import pandas as pd
import numpy as np
from rdkit import Chem
from rdkit.Chem import Draw
import io
import base64
import os
import json
from datetime import datetime

from natural_products.data_loader import NaturalProductLoader
from natural_products.druggability import DruggabilityAnalyzer
from natural_products.scaffold_analysis import ScaffoldAnalyzer
from natural_products.novelty_checker import NoveltyChecker

app = Flask(__name__)
CORS(app)

# Create necessary directories
os.makedirs("data", exist_ok=True)
os.makedirs("data/natural_products", exist_ok=True)
os.makedirs("data/results", exist_ok=True)
os.makedirs("models", exist_ok=True)

# Initialize analyzers
data_loader = NaturalProductLoader()
drug_analyzer = DruggabilityAnalyzer()
scaffold_analyzer = ScaffoldAnalyzer()


@app.route('/')
def index():
    """메인 페이지"""
    return render_template('natural_products.html')


@app.route('/api/load_natural_products', methods=['POST'])
def load_natural_products():
    """천연물 데이터 로드"""
    try:
        data = request.json
        source = data.get('source', 'coconut')
        limit = int(data.get('limit', 50))

        # Load natural products
        if source == 'coconut':
            df = data_loader.search_coconut(limit=limit)
        elif source == 'pubchem':
            df = data_loader.load_pubchem_natural_products(limit=limit)
        else:
            return jsonify({'error': f'Unknown source: {source}'}), 400

        # Generate fingerprints
        df = data_loader.generate_fingerprints(df, 'morgan')

        # Save to session cache
        cache_file = f"natural_products_{source}_{limit}.csv"
        data_loader.save_to_cache(df, cache_file)

        # Return summary
        return jsonify({
            'success': True,
            'count': len(df),
            'source': source,
            'cache_file': cache_file,
            'compounds': df[['name', 'smiles', 'id']].head(10).to_dict('records')
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/analyze_druggability', methods=['POST'])
def analyze_druggability():
    """약물성 분석"""
    try:
        data = request.json
        cache_file = data.get('cache_file')

        if not cache_file:
            return jsonify({'error': 'No cache file specified'}), 400

        # Load from cache
        df = data_loader.load_from_cache(cache_file)
        if df is None:
            return jsonify({'error': 'Cache file not found'}), 404

        # Analyze druggability
        df = drug_analyzer.analyze_dataframe(df)

        # Filter drug-like compounds
        min_qed = float(data.get('min_qed', 0.5))
        max_violations = int(data.get('max_violations', 1))

        drug_like_df = drug_analyzer.filter_drug_like(
            df,
            min_qed=min_qed,
            max_violations=max_violations,
            require_veber=True,
            exclude_pains=True
        )

        # Save results
        result_file = f"druggability_results_{datetime.now().strftime('%Y%m%d_%H%M%S')}.csv"
        data_loader.save_to_cache(drug_like_df, result_file)

        # Statistics
        stats = {
            'total_compounds': len(df),
            'drug_like_compounds': len(drug_like_df),
            'pass_rate': round(len(drug_like_df) / len(df) * 100, 2),
            'mean_qed': round(df['qed'].mean(), 3),
            'mean_druggability_score': round(df['druggability_score'].mean(), 3),
            'ro5_violations': {
                '0': sum(df['violations'] == 0),
                '1': sum(df['violations'] == 1),
                '2': sum(df['violations'] == 2),
                '>2': sum(df['violations'] > 2)
            },
            'druggability_classes': df['druggability_class'].value_counts().to_dict()
        }

        # Top drug-like compounds
        top_compounds = drug_like_df.nlargest(10, 'druggability_score')[
            ['name', 'smiles', 'qed', 'druggability_score', 'violations', 'druggability_class']
        ].to_dict('records')

        return jsonify({
            'success': True,
            'result_file': result_file,
            'statistics': stats,
            'top_compounds': top_compounds
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/analyze_scaffolds', methods=['POST'])
def analyze_scaffolds():
    """스캐폴드 분석"""
    try:
        data = request.json
        cache_file = data.get('cache_file')
        scaffold_type = data.get('scaffold_type', 'bemis_murcko')

        if not cache_file:
            return jsonify({'error': 'No cache file specified'}), 400

        # Load from cache
        df = data_loader.load_from_cache(cache_file)
        if df is None:
            return jsonify({'error': 'Cache file not found'}), 404

        # Extract scaffolds
        df = scaffold_analyzer.extract_scaffolds_from_dataframe(df, scaffold_type)

        # Count scaffolds
        scaffold_counts = scaffold_analyzer.count_scaffolds(df, scaffold_type)

        # Get diversity metrics
        diversity = scaffold_analyzer.get_scaffold_diversity(df, scaffold_type)

        # Save results
        result_file = f"scaffold_analysis_{datetime.now().strftime('%Y%m%d_%H%M%S')}.csv"
        data_loader.save_to_cache(df, result_file)

        # Top scaffolds
        top_scaffolds = scaffold_counts.head(20)[
            ['scaffold_smiles', 'count', 'frequency']
        ].to_dict('records')

        return jsonify({
            'success': True,
            'result_file': result_file,
            'diversity_metrics': diversity,
            'top_scaffolds': top_scaffolds,
            'total_scaffolds': len(scaffold_counts)
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/find_novel_scaffolds', methods=['POST'])
def find_novel_scaffolds():
    """신규 스캐폴드 발굴"""
    try:
        data = request.json
        cache_file = data.get('cache_file')
        scaffold_type = data.get('scaffold_type', 'bemis_murcko')
        min_frequency = int(data.get('min_frequency', 1))

        if not cache_file:
            return jsonify({'error': 'No cache file specified'}), 400

        # Load from cache
        df = data_loader.load_from_cache(cache_file)
        if df is None:
            return jsonify({'error': 'Cache file not found'}), 404

        # Load reference dataset (known drugs - using sample for demo)
        reference_df = data_loader.search_coconut(limit=20)

        # Extract scaffolds
        df = scaffold_analyzer.extract_scaffolds_from_dataframe(df, scaffold_type)

        # Find novel scaffolds
        novel_scaffolds = scaffold_analyzer.find_novel_scaffolds(
            df, reference_df, scaffold_type, min_frequency
        )

        # Save results
        result_file = f"novel_scaffolds_{datetime.now().strftime('%Y%m%d_%H%M%S')}.csv"
        novel_scaffolds.to_csv(
            os.path.join(data_loader.cache_dir, result_file),
            index=False
        )

        # Statistics
        stats = {
            'total_scaffolds': df[f'{scaffold_type}_scaffold'].nunique(),
            'novel_scaffolds': len(novel_scaffolds),
            'novelty_rate': round(len(novel_scaffolds) / df[f'{scaffold_type}_scaffold'].nunique() * 100, 2)
        }

        # Top novel scaffolds
        top_novel = novel_scaffolds.head(20)[
            ['scaffold_smiles', 'count', 'frequency']
        ].to_dict('records')

        return jsonify({
            'success': True,
            'result_file': result_file,
            'statistics': stats,
            'novel_scaffolds': top_novel
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/visualize_molecule', methods=['POST'])
def visualize_molecule():
    """분자 구조 시각화"""
    try:
        data = request.json
        smiles = data.get('smiles')

        if not smiles:
            return jsonify({'error': 'No SMILES provided'}), 400

        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return jsonify({'error': 'Invalid SMILES'}), 400

        # Generate image
        img = Draw.MolToImage(mol, size=(400, 400))

        # Convert to base64
        buffer = io.BytesIO()
        img.save(buffer, format='PNG')
        buffer.seek(0)
        img_base64 = base64.b64encode(buffer.getvalue()).decode()

        return jsonify({
            'success': True,
            'image': f'data:image/png;base64,{img_base64}'
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/visualize_scaffolds', methods=['POST'])
def visualize_scaffolds():
    """스캐폴드 시각화"""
    try:
        data = request.json
        scaffold_smiles_list = data.get('scaffolds', [])

        if not scaffold_smiles_list:
            return jsonify({'error': 'No scaffolds provided'}), 400

        # Limit to 20 scaffolds
        scaffold_smiles_list = scaffold_smiles_list[:20]

        # Convert to molecules
        mols = []
        legends = []
        for idx, item in enumerate(scaffold_smiles_list):
            if isinstance(item, dict):
                smiles = item.get('scaffold_smiles')
                count = item.get('count', 0)
                legends.append(f"Count: {count}")
            else:
                smiles = item
                legends.append(f"Scaffold {idx+1}")

            mol = Chem.MolFromSmiles(smiles)
            if mol:
                mols.append(mol)

        if not mols:
            return jsonify({'error': 'No valid scaffolds'}), 400

        # Generate grid image
        img = Draw.MolsToGridImage(
            mols,
            molsPerRow=5,
            subImgSize=(250, 250),
            legends=legends
        )

        # Convert to base64
        buffer = io.BytesIO()
        img.save(buffer, format='PNG')
        buffer.seek(0)
        img_base64 = base64.b64encode(buffer.getvalue()).decode()

        return jsonify({
            'success': True,
            'image': f'data:image/png;base64,{img_base64}'
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/analyze_single_molecule', methods=['POST'])
def analyze_single_molecule():
    """단일 분자 분석"""
    try:
        data = request.json
        smiles = data.get('smiles')

        if not smiles:
            return jsonify({'error': 'No SMILES provided'}), 400

        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return jsonify({'error': 'Invalid SMILES'}), 400

        # Druggability analysis
        drug_analysis = drug_analyzer.analyze_molecule(mol)

        # Scaffold analysis
        bm_scaffold = scaffold_analyzer.get_bemis_murcko_scaffold(mol)
        scaffold_smiles = Chem.MolToSmiles(bm_scaffold) if bm_scaffold else None
        scaffold_analysis = scaffold_analyzer.analyze_scaffold(bm_scaffold) if bm_scaffold else None

        # Generate molecule image
        mol_img = Draw.MolToImage(mol, size=(400, 400))
        buffer = io.BytesIO()
        mol_img.save(buffer, format='PNG')
        buffer.seek(0)
        mol_img_base64 = base64.b64encode(buffer.getvalue()).decode()

        # Generate scaffold image if available
        scaffold_img_base64 = None
        if bm_scaffold:
            scaffold_img = Draw.MolToImage(bm_scaffold, size=(400, 400))
            buffer2 = io.BytesIO()
            scaffold_img.save(buffer2, format='PNG')
            buffer2.seek(0)
            scaffold_img_base64 = base64.b64encode(buffer2.getvalue()).decode()

        return jsonify({
            'success': True,
            'smiles': smiles,
            'druggability': drug_analysis,
            'scaffold_smiles': scaffold_smiles,
            'scaffold_analysis': scaffold_analysis,
            'molecule_image': f'data:image/png;base64,{mol_img_base64}',
            'scaffold_image': f'data:image/png;base64,{scaffold_img_base64}' if scaffold_img_base64 else None
        })

    except Exception as e:
        return jsonify({'error': str(e)}), 500


@app.route('/api/health', methods=['GET'])
def health_check():
    """Health check endpoint"""
    return jsonify({
        'status': 'ok',
        'service': 'Natural Product Drug Scaffold Discovery AI',
        'version': '1.0.0'
    })


if __name__ == '__main__':
    print("=" * 60)
    print("Natural Product Drug Scaffold Discovery AI")
    print("=" * 60)
    print("\nServer starting at http://localhost:5000")
    print("\nAvailable endpoints:")
    print("  - GET  /              : Main web interface")
    print("  - POST /api/load_natural_products")
    print("  - POST /api/analyze_druggability")
    print("  - POST /api/analyze_scaffolds")
    print("  - POST /api/find_novel_scaffolds")
    print("  - POST /api/analyze_single_molecule")
    print("  - GET  /api/health    : Health check")
    print("\n" + "=" * 60)

    app.run(debug=True, port=5000, host='0.0.0.0')
