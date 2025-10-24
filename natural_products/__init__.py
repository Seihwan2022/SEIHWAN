"""
Natural Product Drug Scaffold Discovery AI

천연물 유래 약물 스캐폴드 발굴을 위한 AI 시스템
"""

__version__ = "1.0.0"
__author__ = "Claude Code"

from .data_loader import NaturalProductLoader
from .druggability import DruggabilityAnalyzer
from .scaffold_analysis import ScaffoldAnalyzer
from .novelty_checker import NoveltyChecker

__all__ = [
    'NaturalProductLoader',
    'DruggabilityAnalyzer',
    'ScaffoldAnalyzer',
    'NoveltyChecker'
]
