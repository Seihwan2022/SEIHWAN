"""
Kinase Selectivity Prediction and Optimization AI System

This package provides tools for predicting kinase selectivity and optimizing
molecules to achieve high selectivity for target kinases while minimizing off-target effects.
"""

__version__ = "1.0.0"
__author__ = "Claude Code"

from .kinase_data import KINASE_DATABASE, get_kinase_info
from .descriptors import MolecularDescriptors
from .models import KinaseSelectivityPredictor
from .optimizer import SelectivityOptimizer
from .design import MolecularDesigner

__all__ = [
    'KINASE_DATABASE',
    'get_kinase_info',
    'MolecularDescriptors',
    'KinaseSelectivityPredictor',
    'SelectivityOptimizer',
    'MolecularDesigner'
]
