"""
Example Usage of Multi-Omics Integration System
Demonstrates how to use the system for drug target prediction
"""

import numpy as np
import torch
import pickle
from multiomics.data_preprocessing import MultiOmicsPreprocessor, DataLoader
from multiomics.models import MultiOmicsIntegrationModel, MultiOmicsTrainer
from multiomics.drug_target_predictor import DrugTargetPredictor, TargetDatabase
from torch.utils.data import Dataset, DataLoader as TorchDataLoader

print("=" * 60)
print("Multi-Omics Integration System - Example Usage")
print("=" * 60)


# ============================================================================
# Example 1: Generate and preprocess sample data
# ============================================================================
print("\n[Example 1] Generating sample multi-omics data...")

data = DataLoader.generate_sample_data(
    n_samples=100,
    n_genomic_features=500,
    n_transcriptomic_features=300,
    n_proteomic_features=200,
    n_targets=20
)

print(f"Generated data:")
print(f"  - Genomics: {data['genomics'].shape}")
print(f"  - Transcriptomics: {data['transcriptomics'].shape}")
print(f"  - Proteomics: {data['proteomics'].shape}")
print(f"  - Targets: {data['target'].shape}")


# ============================================================================
# Example 2: Preprocess the data
# ============================================================================
print("\n[Example 2] Preprocessing multi-omics data...")

preprocessor = MultiOmicsPreprocessor(
    normalization='standard',
    imputation_strategy='mean',
    pca_components=None  # Set to e.g., 50 to use PCA
)

# Split data (simple split for demonstration)
train_idx = slice(0, 70)
test_idx = slice(70, 100)

# Fit and transform
genomics_train, transcriptomics_train, proteomics_train = preprocessor.fit_transform(
    data['genomics'][train_idx],
    data['transcriptomics'][train_idx],
    data['proteomics'][train_idx]
)

genomics_test, transcriptomics_test, proteomics_test = preprocessor.transform(
    data['genomics'][test_idx],
    data['transcriptomics'][test_idx],
    data['proteomics'][test_idx]
)

print(f"Preprocessed training data:")
print(f"  - Genomics: {genomics_train.shape}")
print(f"  - Transcriptomics: {transcriptomics_train.shape}")
print(f"  - Proteomics: {proteomics_train.shape}")


# ============================================================================
# Example 3: Create and train a model
# ============================================================================
print("\n[Example 3] Creating and training multi-omics integration model...")

model = MultiOmicsIntegrationModel(
    genomics_dim=genomics_train.shape[1],
    transcriptomics_dim=transcriptomics_train.shape[1],
    proteomics_dim=proteomics_train.shape[1],
    n_targets=data['target'].shape[1],
    encoder_hidden_dims=[256, 128, 64],
    fusion_dim=64,
    predictor_hidden_dims=[128, 64],
    dropout=0.3
)

print(f"Model created with {model.count_parameters():,} parameters")

# Create simple dataset for demonstration
class SimpleDataset(Dataset):
    def __init__(self, genomics, transcriptomics, proteomics, targets):
        self.genomics = torch.FloatTensor(genomics)
        self.transcriptomics = torch.FloatTensor(transcriptomics)
        self.proteomics = torch.FloatTensor(proteomics)
        self.targets = torch.FloatTensor(targets)

    def __len__(self):
        return len(self.genomics)

    def __getitem__(self, idx):
        return {
            'genomics': self.genomics[idx],
            'transcriptomics': self.transcriptomics[idx],
            'proteomics': self.proteomics[idx],
            'target': self.targets[idx]
        }

train_dataset = SimpleDataset(
    genomics_train,
    transcriptomics_train,
    proteomics_train,
    data['target'][train_idx]
)

# Use test set as validation for demo
val_dataset = SimpleDataset(
    genomics_test,
    transcriptomics_test,
    proteomics_test,
    data['target'][test_idx]
)

train_loader = TorchDataLoader(train_dataset, batch_size=16, shuffle=True)
val_loader = TorchDataLoader(val_dataset, batch_size=16, shuffle=False)

# Train model (just a few epochs for demo)
trainer = MultiOmicsTrainer(model, device='cpu')
print("\nTraining model (5 epochs for demo)...")
history = trainer.fit(
    train_loader,
    val_loader,
    n_epochs=5,
    lr=0.001,
    patience=10
)

print(f"\nTraining complete!")
print(f"Final train loss: {history['train_loss'][-1]:.4f}")
print(f"Final val loss: {history['val_loss'][-1]:.4f}")


# ============================================================================
# Example 4: Make predictions
# ============================================================================
print("\n[Example 4] Making drug target predictions...")

# Create target database
target_db = TargetDatabase()
for i in range(data['target'].shape[1]):
    target_db.add_target(
        target_id=i,
        name=f"Target Gene {i}",
        description=f"Description for target {i}",
        gene_symbol=f"GENE{i}",
        pathway=f"Pathway {i % 5}"
    )

# Create predictor
target_names = [f"Target_{i}" for i in range(data['target'].shape[1])]
predictor = DrugTargetPredictor(
    model=model,
    preprocessor=preprocessor,
    target_names=target_names,
    device='cpu'
)

# Make predictions on test samples
test_sample_genomics = data['genomics'][test_idx][:3]  # First 3 test samples
test_sample_transcriptomics = data['transcriptomics'][test_idx][:3]
test_sample_proteomics = data['proteomics'][test_idx][:3]

predictions = predictor.predict(
    test_sample_genomics,
    test_sample_transcriptomics,
    test_sample_proteomics,
    threshold=0.5,
    top_k=5
)

print("\nPredictions for 3 test samples:")
for i, pred in enumerate(predictions):
    print(f"\nSample {i}:")
    print(f"  Attention weights:")
    print(f"    - Genomics: {pred['attention_weights']['genomics']:.3f}")
    print(f"    - Transcriptomics: {pred['attention_weights']['transcriptomics']:.3f}")
    print(f"    - Proteomics: {pred['attention_weights']['proteomics']:.3f}")
    print(f"  Top predicted targets:")
    for target in pred['targets'][:3]:
        print(f"    - {target['target_name']}: {target['probability']:.3f}")


# ============================================================================
# Example 5: Uncertainty estimation
# ============================================================================
print("\n[Example 5] Prediction with uncertainty estimation...")

predictions_with_uncertainty = predictor.predict_with_confidence(
    test_sample_genomics[:1],  # Single sample
    test_sample_transcriptomics[:1],
    test_sample_proteomics[:1],
    n_iterations=10
)

print("\nPrediction with confidence intervals:")
sample_pred = predictions_with_uncertainty[0]
print(f"Top 5 targets with uncertainty:")
for target in sample_pred['targets'][:5]:
    print(f"  - {target['target_name']}:")
    print(f"      Mean probability: {target['mean_probability']:.3f}")
    print(f"      Std deviation: {target['std_probability']:.3f}")
    print(f"      Confidence: {target['confidence']:.3f}")


# ============================================================================
# Example 6: Save and load model
# ============================================================================
print("\n[Example 6] Saving model and preprocessor...")

import os
os.makedirs('data/models', exist_ok=True)

# Save model
trainer.save_model('data/models/example_model.pth')

# Save preprocessor
with open('data/models/example_preprocessor.pkl', 'wb') as f:
    pickle.dump(preprocessor, f)

print("Model and preprocessor saved!")

# Load them back
print("\nLoading model and preprocessor...")
trainer.load_model('data/models/example_model.pth')
with open('data/models/example_preprocessor.pkl', 'rb') as f:
    loaded_preprocessor = pickle.load(f)

print("Model and preprocessor loaded successfully!")


# ============================================================================
# Example 7: API Usage Example
# ============================================================================
print("\n[Example 7] Example API usage...")

example_api_request = {
    "genomics": genomics_test[0].tolist(),
    "transcriptomics": transcriptomics_test[0].tolist(),
    "proteomics": proteomics_test[0].tolist(),
    "threshold": 0.5,
    "top_k": 5
}

print("\nExample API request body:")
print(f"  genomics: array of shape {genomics_test[0].shape}")
print(f"  transcriptomics: array of shape {transcriptomics_test[0].shape}")
print(f"  proteomics: array of shape {proteomics_test[0].shape}")
print(f"  threshold: 0.5")
print(f"  top_k: 5")

print("\nTo use the API:")
print("1. Start the Flask server: python app.py")
print("2. Send POST request to: http://localhost:5000/api/predict_drug_targets")
print("3. Include the multi-omics data in the request body")


print("\n" + "=" * 60)
print("Example usage complete!")
print("=" * 60)
print("\nNext steps:")
print("1. Train a full model: python multiomics/train.py --use_sample_data")
print("2. Start the web server: python app.py")
print("3. Use the API to make predictions")
print("=" * 60)
