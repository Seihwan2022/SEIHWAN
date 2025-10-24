"""
Cell-Penetrating Peptide (CPP) Optimization Platform
"""

__version__ = "1.0.0"
__author__ = "Claude Code"

from .feature_extractor import CPPFeatureExtractor
from .prediction_model import CPPPredictionModel
from .rl_environment import CPPEnvironment
from .rl_agent import CPPAgent

__all__ = [
    'CPPFeatureExtractor',
    'CPPPredictionModel',
    'CPPEnvironment',
    'CPPAgent'
]
