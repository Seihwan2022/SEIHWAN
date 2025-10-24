"""
Drug Target Prediction Module
Uses the trained multi-omics integration model to predict potential drug targets
"""

import torch
import numpy as np
import pandas as pd
from typing import List, Dict, Tuple
import logging

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)


class DrugTargetPredictor:
    """
    Predicts drug targets using multi-omics integration model
    """

    def __init__(self, model, preprocessor, target_names=None, device='cpu'):
        """
        Args:
            model: Trained MultiOmicsIntegrationModel
            preprocessor: Fitted MultiOmicsPreprocessor
            target_names: List of target gene/protein names (optional)
            device: Device to run inference on
        """
        self.model = model.to(device)
        self.model.eval()
        self.preprocessor = preprocessor
        self.device = device
        self.target_names = target_names

        logger.info("Drug Target Predictor initialized")

    def predict(self, genomics_data, transcriptomics_data, proteomics_data,
                threshold=0.5, top_k=None):
        """
        Predict drug targets for given multi-omics data

        Args:
            genomics_data: Genomics data (n_samples, n_features)
            transcriptomics_data: Transcriptomics data (n_samples, n_features)
            proteomics_data: Proteomics data (n_samples, n_features)
            threshold: Probability threshold for positive prediction
            top_k: Return top-k targets by probability (None for all above threshold)

        Returns:
            Dictionary with predictions and probabilities
        """
        logger.info("Making drug target predictions...")

        # Preprocess data
        genomics_processed, transcriptomics_processed, proteomics_processed = \
            self.preprocessor.transform(genomics_data, transcriptomics_data, proteomics_data)

        # Convert to tensors
        genomics_tensor = torch.FloatTensor(genomics_processed).to(self.device)
        transcriptomics_tensor = torch.FloatTensor(transcriptomics_processed).to(self.device)
        proteomics_tensor = torch.FloatTensor(proteomics_processed).to(self.device)

        # Make predictions
        with torch.no_grad():
            predictions, attention_weights = self.model(
                genomics_tensor,
                transcriptomics_tensor,
                proteomics_tensor,
                return_attention=True
            )

        # Convert to numpy
        predictions = predictions.cpu().numpy()
        attention_weights = attention_weights.cpu().numpy()

        # Process predictions for each sample
        results = []
        for i in range(predictions.shape[0]):
            sample_pred = predictions[i]
            sample_attention = attention_weights[i]

            # Get predicted targets
            if top_k:
                top_indices = np.argsort(sample_pred)[-top_k:][::-1]
                target_predictions = [
                    {
                        'target_id': idx,
                        'target_name': self.target_names[idx] if self.target_names else f"Target_{idx}",
                        'probability': float(sample_pred[idx]),
                        'predicted': bool(sample_pred[idx] > threshold)
                    }
                    for idx in top_indices
                ]
            else:
                target_predictions = [
                    {
                        'target_id': idx,
                        'target_name': self.target_names[idx] if self.target_names else f"Target_{idx}",
                        'probability': float(sample_pred[idx]),
                        'predicted': True
                    }
                    for idx in range(len(sample_pred))
                    if sample_pred[idx] > threshold
                ]

            results.append({
                'sample_id': i,
                'targets': target_predictions,
                'attention_weights': {
                    'genomics': float(sample_attention[0, 0]),
                    'transcriptomics': float(sample_attention[1, 1]),
                    'proteomics': float(sample_attention[2, 2])
                }
            })

        logger.info(f"Predictions complete for {len(results)} samples")

        return results

    def get_target_importance(self, genomics_data, transcriptomics_data, proteomics_data):
        """
        Analyze which omics types are most important for each target

        Args:
            genomics_data: Genomics data
            transcriptomics_data: Transcriptomics data
            proteomics_data: Proteomics data

        Returns:
            Dictionary with importance scores for each target
        """
        logger.info("Analyzing target-specific omics importance...")

        # Preprocess data
        genomics_processed, transcriptomics_processed, proteomics_processed = \
            self.preprocessor.transform(genomics_data, transcriptomics_data, proteomics_data)

        # Convert to tensors
        genomics_tensor = torch.FloatTensor(genomics_processed).to(self.device)
        transcriptomics_tensor = torch.FloatTensor(transcriptomics_processed).to(self.device)
        proteomics_tensor = torch.FloatTensor(proteomics_processed).to(self.device)

        # Enable gradients for input tensors
        genomics_tensor.requires_grad = True
        transcriptomics_tensor.requires_grad = True
        proteomics_tensor.requires_grad = True

        # Forward pass
        predictions = self.model(genomics_tensor, transcriptomics_tensor, proteomics_tensor)

        importance_scores = []

        # For each target, compute gradient-based importance
        for target_idx in range(predictions.shape[1]):
            # Zero gradients
            if genomics_tensor.grad is not None:
                genomics_tensor.grad.zero_()
            if transcriptomics_tensor.grad is not None:
                transcriptomics_tensor.grad.zero_()
            if proteomics_tensor.grad is not None:
                proteomics_tensor.grad.zero_()

            # Backward pass for this target
            target_output = predictions[:, target_idx].sum()
            target_output.backward(retain_graph=True)

            # Compute importance as gradient magnitude
            genomics_importance = torch.abs(genomics_tensor.grad).mean().item()
            transcriptomics_importance = torch.abs(transcriptomics_tensor.grad).mean().item()
            proteomics_importance = torch.abs(proteomics_tensor.grad).mean().item()

            total = genomics_importance + transcriptomics_importance + proteomics_importance
            if total > 0:
                genomics_importance /= total
                transcriptomics_importance /= total
                proteomics_importance /= total

            importance_scores.append({
                'target_id': target_idx,
                'target_name': self.target_names[target_idx] if self.target_names else f"Target_{target_idx}",
                'genomics_importance': genomics_importance,
                'transcriptomics_importance': transcriptomics_importance,
                'proteomics_importance': proteomics_importance
            })

        return importance_scores

    def predict_with_confidence(self, genomics_data, transcriptomics_data, proteomics_data,
                               n_iterations=10, dropout_rate=0.1):
        """
        Predict with Monte Carlo dropout for uncertainty estimation

        Args:
            genomics_data: Genomics data
            transcriptomics_data: Transcriptomics data
            proteomics_data: Proteomics data
            n_iterations: Number of MC dropout iterations
            dropout_rate: Dropout rate for uncertainty estimation

        Returns:
            Dictionary with predictions and confidence intervals
        """
        logger.info(f"Making predictions with uncertainty estimation ({n_iterations} iterations)...")

        # Preprocess data
        genomics_processed, transcriptomics_processed, proteomics_processed = \
            self.preprocessor.transform(genomics_data, transcriptomics_data, proteomics_data)

        # Convert to tensors
        genomics_tensor = torch.FloatTensor(genomics_processed).to(self.device)
        transcriptomics_tensor = torch.FloatTensor(transcriptomics_processed).to(self.device)
        proteomics_tensor = torch.FloatTensor(proteomics_processed).to(self.device)

        # Enable dropout during inference
        self.model.train()

        predictions_list = []
        for _ in range(n_iterations):
            with torch.no_grad():
                predictions = self.model(genomics_tensor, transcriptomics_tensor, proteomics_tensor)
                predictions_list.append(predictions.cpu().numpy())

        # Switch back to eval mode
        self.model.eval()

        # Compute statistics
        predictions_array = np.array(predictions_list)  # (n_iterations, n_samples, n_targets)
        mean_predictions = predictions_array.mean(axis=0)
        std_predictions = predictions_array.std(axis=0)

        # Process results
        results = []
        for i in range(mean_predictions.shape[0]):
            sample_mean = mean_predictions[i]
            sample_std = std_predictions[i]

            target_predictions = []
            for idx in range(len(sample_mean)):
                target_predictions.append({
                    'target_id': idx,
                    'target_name': self.target_names[idx] if self.target_names else f"Target_{idx}",
                    'mean_probability': float(sample_mean[idx]),
                    'std_probability': float(sample_std[idx]),
                    'confidence': float(1 - sample_std[idx])  # Higher confidence = lower variance
                })

            # Sort by mean probability
            target_predictions.sort(key=lambda x: x['mean_probability'], reverse=True)

            results.append({
                'sample_id': i,
                'targets': target_predictions
            })

        return results

    def export_predictions(self, predictions, output_path):
        """
        Export predictions to CSV file

        Args:
            predictions: Prediction results from predict()
            output_path: Path to save CSV file
        """
        logger.info(f"Exporting predictions to {output_path}...")

        rows = []
        for sample_result in predictions:
            sample_id = sample_result['sample_id']
            for target in sample_result['targets']:
                rows.append({
                    'sample_id': sample_id,
                    'target_id': target['target_id'],
                    'target_name': target['target_name'],
                    'probability': target['probability'],
                    'predicted': target['predicted']
                })

        df = pd.DataFrame(rows)
        df.to_csv(output_path, index=False)

        logger.info(f"Predictions exported successfully")

    def get_model_interpretation(self, genomics_data, transcriptomics_data, proteomics_data):
        """
        Get comprehensive model interpretation including embeddings and attention

        Args:
            genomics_data: Genomics data
            transcriptomics_data: Transcriptomics data
            proteomics_data: Proteomics data

        Returns:
            Dictionary with embeddings and attention information
        """
        # Preprocess data
        genomics_processed, transcriptomics_processed, proteomics_processed = \
            self.preprocessor.transform(genomics_data, transcriptomics_data, proteomics_data)

        # Convert to tensors
        genomics_tensor = torch.FloatTensor(genomics_processed).to(self.device)
        transcriptomics_tensor = torch.FloatTensor(transcriptomics_processed).to(self.device)
        proteomics_tensor = torch.FloatTensor(proteomics_processed).to(self.device)

        # Get embeddings
        with torch.no_grad():
            embeddings = self.model.get_embeddings(
                genomics_tensor,
                transcriptomics_tensor,
                proteomics_tensor
            )

            # Get predictions with attention
            predictions, attention_weights = self.model(
                genomics_tensor,
                transcriptomics_tensor,
                proteomics_tensor,
                return_attention=True
            )

        return {
            'embeddings': embeddings.cpu().numpy(),
            'attention_weights': attention_weights.cpu().numpy(),
            'predictions': predictions.cpu().numpy()
        }


class TargetDatabase:
    """
    Simple database for drug target information
    """

    def __init__(self):
        self.targets = {}

    def add_target(self, target_id, name, description, gene_symbol, pathway=None):
        """Add a drug target to the database"""
        self.targets[target_id] = {
            'name': name,
            'description': description,
            'gene_symbol': gene_symbol,
            'pathway': pathway
        }

    def get_target_info(self, target_id):
        """Get information about a specific target"""
        return self.targets.get(target_id)

    def search_targets(self, query):
        """Search targets by name or gene symbol"""
        results = []
        query_lower = query.lower()
        for target_id, info in self.targets.items():
            if (query_lower in info['name'].lower() or
                query_lower in info['gene_symbol'].lower()):
                results.append({
                    'target_id': target_id,
                    **info
                })
        return results

    def load_from_file(self, file_path):
        """Load target database from CSV file"""
        df = pd.read_csv(file_path)
        for _, row in df.iterrows():
            self.add_target(
                target_id=row['target_id'],
                name=row['name'],
                description=row.get('description', ''),
                gene_symbol=row['gene_symbol'],
                pathway=row.get('pathway')
            )
        logger.info(f"Loaded {len(self.targets)} targets from {file_path}")

    def save_to_file(self, file_path):
        """Save target database to CSV file"""
        rows = [
            {
                'target_id': target_id,
                **info
            }
            for target_id, info in self.targets.items()
        ]
        df = pd.DataFrame(rows)
        df.to_csv(file_path, index=False)
        logger.info(f"Saved {len(self.targets)} targets to {file_path}")
