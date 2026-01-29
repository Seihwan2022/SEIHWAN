"""Batch processing API routes."""

from fastapi import APIRouter, HTTPException, BackgroundTasks
from pydantic import BaseModel
from typing import Optional
import asyncio
import uuid
from datetime import datetime

router = APIRouter()

# In-memory job storage (in production, use Redis or database)
jobs: dict = {}


class BatchSubmitRequest(BaseModel):
    molecules: list[dict]  # List of {"smiles": str, "name": Optional[str]}
    prediction_types: list[str]  # e.g., ["properties", "admet", "druglikeness"]


class BatchJob:
    def __init__(self, job_id: str, total: int, prediction_types: list[str]):
        self.job_id = job_id
        self.status = "pending"
        self.progress = 0
        self.total = total
        self.prediction_types = prediction_types
        self.results = []
        self.errors = []
        self.created_at = datetime.utcnow().isoformat()
        self.completed_at = None

    def to_dict(self):
        return {
            "job_id": self.job_id,
            "status": self.status,
            "progress": self.progress / self.total if self.total > 0 else 0,
            "total": self.total,
            "completed": len(self.results) + len(self.errors),
            "created_at": self.created_at,
            "completed_at": self.completed_at,
            "results": self.results if self.status == "completed" else None,
            "errors": self.errors if self.errors else None
        }


async def process_batch(job_id: str, molecules: list[dict], prediction_types: list[str]):
    """Background task to process batch predictions."""
    job = jobs.get(job_id)
    if not job:
        return

    job.status = "processing"

    try:
        from rdkit import Chem
        from rdkit.Chem import Descriptors, QED
        RDKIT_AVAILABLE = True
    except ImportError:
        RDKIT_AVAILABLE = False
        job.status = "failed"
        job.errors.append({"error": "RDKit not available"})
        return

    for i, mol_data in enumerate(molecules):
        smiles = mol_data.get("smiles", "")
        name = mol_data.get("name", f"Molecule_{i+1}")

        try:
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                job.errors.append({
                    "index": i,
                    "smiles": smiles,
                    "name": name,
                    "error": "Invalid SMILES"
                })
                job.progress = i + 1
                continue

            result = {
                "index": i,
                "smiles": smiles,
                "name": name,
                "predictions": {}
            }

            # Calculate requested predictions
            if "properties" in prediction_types:
                result["predictions"]["properties"] = {
                    "mw": round(Descriptors.MolWt(mol), 2),
                    "logP": round(Descriptors.MolLogP(mol), 2),
                    "tpsa": round(Descriptors.TPSA(mol), 2),
                    "hbd": Descriptors.NumHDonors(mol),
                    "hba": Descriptors.NumHAcceptors(mol),
                    "rotatable_bonds": Descriptors.NumRotatableBonds(mol),
                }

            if "druglikeness" in prediction_types:
                mw = Descriptors.MolWt(mol)
                logp = Descriptors.MolLogP(mol)
                hbd = Descriptors.NumHDonors(mol)
                hba = Descriptors.NumHAcceptors(mol)

                lipinski_violations = sum([
                    mw > 500,
                    logp > 5,
                    hbd > 5,
                    hba > 10
                ])

                result["predictions"]["druglikeness"] = {
                    "lipinski_passed": lipinski_violations <= 1,
                    "lipinski_violations": lipinski_violations,
                    "qed": round(QED.qed(mol), 3),
                }

            if "admet" in prediction_types:
                # Simplified ADMET predictions
                tpsa = Descriptors.TPSA(mol)
                result["predictions"]["admet"] = {
                    "hia_probability": round(max(0, min(1, 0.8 - tpsa/500)), 2),
                    "bbb_probability": round(max(0, min(1, 0.5 + logp/10 - tpsa/200)), 2),
                    "herg_risk": "Low" if logp < 3 else "Medium" if logp < 5 else "High",
                }

            job.results.append(result)
            job.progress = i + 1

            # Small delay to prevent CPU overload
            await asyncio.sleep(0.01)

        except Exception as e:
            job.errors.append({
                "index": i,
                "smiles": smiles,
                "name": name,
                "error": str(e)
            })
            job.progress = i + 1

    job.status = "completed"
    job.completed_at = datetime.utcnow().isoformat()


@router.post("/submit")
async def submit_batch(request: BatchSubmitRequest, background_tasks: BackgroundTasks):
    """Submit a batch prediction job."""
    if not request.molecules:
        raise HTTPException(status_code=400, detail="No molecules provided")

    if len(request.molecules) > 1000:
        raise HTTPException(status_code=400, detail="Maximum 1000 molecules per batch")

    if not request.prediction_types:
        raise HTTPException(status_code=400, detail="No prediction types specified")

    valid_types = {"properties", "druglikeness", "admet", "targets"}
    invalid_types = set(request.prediction_types) - valid_types
    if invalid_types:
        raise HTTPException(
            status_code=400,
            detail=f"Invalid prediction types: {invalid_types}"
        )

    # Create job
    job_id = str(uuid.uuid4())
    job = BatchJob(job_id, len(request.molecules), request.prediction_types)
    jobs[job_id] = job

    # Start background processing
    background_tasks.add_task(
        process_batch,
        job_id,
        request.molecules,
        request.prediction_types
    )

    return {
        "success": True,
        "data": {"job_id": job_id}
    }


@router.get("/status/{job_id}")
async def get_batch_status(job_id: str):
    """Get the status of a batch job."""
    job = jobs.get(job_id)
    if not job:
        raise HTTPException(status_code=404, detail="Job not found")

    return {
        "success": True,
        "data": job.to_dict()
    }


@router.get("/results/{job_id}")
async def get_batch_results(job_id: str):
    """Get the results of a completed batch job."""
    job = jobs.get(job_id)
    if not job:
        raise HTTPException(status_code=404, detail="Job not found")

    if job.status != "completed":
        return {
            "success": True,
            "data": {
                "job_id": job_id,
                "status": job.status,
                "message": "Job not yet completed"
            }
        }

    return {
        "success": True,
        "data": job.to_dict()
    }


@router.delete("/cancel/{job_id}")
async def cancel_batch(job_id: str):
    """Cancel a batch job (only works for pending jobs)."""
    job = jobs.get(job_id)
    if not job:
        raise HTTPException(status_code=404, detail="Job not found")

    if job.status == "pending":
        job.status = "cancelled"
        return {"success": True, "message": "Job cancelled"}
    elif job.status == "processing":
        return {"success": False, "message": "Cannot cancel job in progress"}
    else:
        return {"success": False, "message": f"Job already {job.status}"}
