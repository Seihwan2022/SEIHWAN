"""
MolTBot Backend - FastAPI Application
AI-powered molecular analysis and drug discovery assistant
"""

from fastapi import FastAPI, HTTPException
from fastapi.middleware.cors import CORSMiddleware
from contextlib import asynccontextmanager
import logging

from app.api.routes import (
    molecule_router,
    prediction_router,
    peptide_router,
    database_router,
    llm_router,
    batch_router,
)
from app.services.ml_service import MLService

# Configure logging
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(name)s - %(levelname)s - %(message)s'
)
logger = logging.getLogger(__name__)

# Global ML service instance
ml_service: MLService | None = None


@asynccontextmanager
async def lifespan(app: FastAPI):
    """Application lifespan handler for startup and shutdown."""
    global ml_service

    # Startup
    logger.info("Starting MolTBot Backend...")
    ml_service = MLService()
    await ml_service.initialize()
    logger.info("ML Service initialized")

    yield

    # Shutdown
    logger.info("Shutting down MolTBot Backend...")
    if ml_service:
        await ml_service.cleanup()


# Create FastAPI application
app = FastAPI(
    title="MolTBot API",
    description="AI-powered molecular analysis and drug discovery assistant API",
    version="1.0.0",
    lifespan=lifespan,
)

# Configure CORS
app.add_middleware(
    CORSMiddleware,
    allow_origins=["http://localhost:5173", "http://127.0.0.1:5173"],
    allow_credentials=True,
    allow_methods=["*"],
    allow_headers=["*"],
)

# Include routers
app.include_router(molecule_router, prefix="/api/molecule", tags=["Molecule"])
app.include_router(prediction_router, prefix="/api/predict", tags=["Prediction"])
app.include_router(peptide_router, prefix="/api/peptide", tags=["Peptide"])
app.include_router(database_router, prefix="/api/database", tags=["Database"])
app.include_router(llm_router, prefix="/api/llm", tags=["LLM"])
app.include_router(batch_router, prefix="/api/batch", tags=["Batch"])


@app.get("/health")
async def health_check():
    """Health check endpoint."""
    return {
        "status": "healthy",
        "service": "MolTBot Backend",
        "version": "1.0.0"
    }


@app.get("/")
async def root():
    """Root endpoint with API information."""
    return {
        "name": "MolTBot API",
        "version": "1.0.0",
        "description": "AI-powered molecular analysis and drug discovery assistant",
        "documentation": "/docs",
    }


def get_ml_service() -> MLService:
    """Get the global ML service instance."""
    if ml_service is None:
        raise HTTPException(status_code=503, detail="ML Service not initialized")
    return ml_service


if __name__ == "__main__":
    import uvicorn
    uvicorn.run(app, host="127.0.0.1", port=8000)
