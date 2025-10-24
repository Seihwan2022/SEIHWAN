"""
Train Target Validation Priority Prediction Model

This script trains the machine learning model on the generated data.
"""

import sys
import os

# Add project root to path
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from models.target_predictor import train_model_from_data

if __name__ == '__main__':
    print("Training Target Validation Priority Prediction Model...")
    print("=" * 60)

    # Paths
    data_path = 'data/training_data.json'
    model_path = 'data/trained_model.pkl'

    # Train model
    predictor = train_model_from_data(data_path, model_path)

    # Display model info
    print("\n" + "=" * 60)
    print("Model Training Complete!")
    print("=" * 60)

    model_info = predictor.get_model_info()
    print(f"\nModel Performance:")
    for metric, value in model_info['performance'].items():
        print(f"  {metric}: {value:.4f}")

    print(f"\nTop 5 Important Features:")
    feature_importance = sorted(
        model_info['feature_importance'].items(),
        key=lambda x: x[1],
        reverse=True
    )
    for i, (feature, importance) in enumerate(feature_importance[:5], 1):
        print(f"  {i}. {feature}: {importance:.4f}")

    print(f"\nModel saved to: {model_path}")
