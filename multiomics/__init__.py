"""
Multi-Omics Data Integration AI System
Integrates genomics, transcriptomics, and proteomics data for drug target prediction
"""

from .data_preprocessing import MultiOmicsPreprocessor
from .models import MultiOmicsIntegrationModel
from .drug_target_predictor import DrugTargetPredictor

__version__ = "1.0.0"
__all__ = ['MultiOmicsPreprocessor', 'MultiOmicsIntegrationModel', 'DrugTargetPredictor']
