"""API Routes Module."""

from .molecule import router as molecule_router
from .prediction import router as prediction_router
from .peptide import router as peptide_router
from .database import router as database_router
from .llm import router as llm_router
from .batch import router as batch_router

__all__ = [
    "molecule_router",
    "prediction_router",
    "peptide_router",
    "database_router",
    "llm_router",
    "batch_router",
]
