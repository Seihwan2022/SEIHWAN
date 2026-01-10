"""
AI Drug Discovery Researcher - Fully Automated Pipeline Orchestration

This module orchestrates the complete drug discovery pipeline:
1. Target Discovery (Network Analysis)
2. Structure Retrieval (PDB/AlphaFold)
3. Structure-Based Drug Design (Binding Analysis, DiffDock)
4. Virtual Screening (Compound Selection)

The AI Researcher automatically executes each step and generates
comprehensive reports for drug discovery projects.
"""

import json
import os
from datetime import datetime
from typing import List, Dict, Optional, Any
from dataclasses import dataclass, field, asdict
from enum import Enum
import logging
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

# Import all modules
from .target_discovery import TargetDiscovery, Target, discover_targets
from .structure_retrieval import StructureRetrieval, ProteinStructure, get_structure_for_target
from .structure_based_design import StructureBasedDesign, DockingResult, BindingSite, DockingMethod
from .virtual_screening import VirtualScreening, ScreeningResult, Compound, CompoundSource

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)


class PipelineStage(Enum):
    """Stages of the drug discovery pipeline"""
    TARGET_DISCOVERY = "target_discovery"
    STRUCTURE_RETRIEVAL = "structure_retrieval"
    BINDING_ANALYSIS = "binding_analysis"
    MOLECULAR_DOCKING = "molecular_docking"
    VIRTUAL_SCREENING = "virtual_screening"
    COMPOUND_OPTIMIZATION = "compound_optimization"
    REPORT_GENERATION = "report_generation"


class ResearchStatus(Enum):
    """Status of research project"""
    INITIALIZED = "initialized"
    RUNNING = "running"
    COMPLETED = "completed"
    FAILED = "failed"
    PAUSED = "paused"


@dataclass
class TargetResult:
    """Results from target discovery stage"""
    targets: List[Target]
    selected_target: Optional[Target] = None
    network_analysis: Optional[Dict] = None
    runtime_seconds: float = 0.0

    def to_dict(self) -> Dict:
        return {
            'num_targets_found': len(self.targets),
            'targets': [t.to_dict() for t in self.targets[:10]],
            'selected_target': self.selected_target.to_dict() if self.selected_target else None,
            'runtime_seconds': self.runtime_seconds
        }


@dataclass
class StructureResult:
    """Results from structure retrieval stage"""
    structure: Optional[ProteinStructure] = None
    alternative_structures: List[ProteinStructure] = field(default_factory=list)
    source: str = ""  # PDB or AlphaFold
    runtime_seconds: float = 0.0

    def to_dict(self) -> Dict:
        return {
            'structure_found': self.structure is not None,
            'structure': self.structure.to_dict() if self.structure else None,
            'source': self.source,
            'alternatives_count': len(self.alternative_structures),
            'runtime_seconds': self.runtime_seconds
        }


@dataclass
class DesignResult:
    """Results from structure-based design stage"""
    binding_site: Optional[BindingSite] = None
    docking_results: List[DockingResult] = field(default_factory=list)
    pharmacophore: Optional[Dict] = None
    top_compounds: List[Dict] = field(default_factory=list)
    runtime_seconds: float = 0.0

    def to_dict(self) -> Dict:
        return {
            'binding_site_analyzed': self.binding_site is not None,
            'binding_site': {
                'residue_count': len(self.binding_site.residues) if self.binding_site else 0,
                'druggability': self.binding_site.druggability_score if self.binding_site else 0
            } if self.binding_site else None,
            'docking_runs': len(self.docking_results),
            'top_compounds': self.top_compounds[:10],
            'runtime_seconds': self.runtime_seconds
        }


@dataclass
class ScreeningResult2:
    """Results from virtual screening stage"""
    total_screened: int = 0
    hits: int = 0
    top_compounds: List[Compound] = field(default_factory=list)
    filters_applied: List[str] = field(default_factory=list)
    runtime_seconds: float = 0.0

    def to_dict(self) -> Dict:
        return {
            'total_screened': self.total_screened,
            'hits': self.hits,
            'hit_rate': self.hits / max(1, self.total_screened),
            'filters_applied': self.filters_applied,
            'top_compounds': [c.to_dict() for c in self.top_compounds[:20]],
            'runtime_seconds': self.runtime_seconds
        }


@dataclass
class ResearchProject:
    """Complete drug discovery research project"""
    project_id: str
    disease: str
    created_at: str = field(default_factory=lambda: datetime.now().isoformat())
    status: ResearchStatus = ResearchStatus.INITIALIZED
    current_stage: PipelineStage = PipelineStage.TARGET_DISCOVERY

    # Results from each stage
    target_result: Optional[TargetResult] = None
    structure_result: Optional[StructureResult] = None
    design_result: Optional[DesignResult] = None
    screening_result: Optional[ScreeningResult2] = None

    # Final outputs
    candidate_compounds: List[Dict] = field(default_factory=list)
    report: Optional[Dict] = None

    # Configuration
    config: Dict = field(default_factory=dict)

    # Logs
    logs: List[Dict] = field(default_factory=list)

    def to_dict(self) -> Dict:
        return {
            'project_id': self.project_id,
            'disease': self.disease,
            'created_at': self.created_at,
            'status': self.status.value,
            'current_stage': self.current_stage.value,
            'target_result': self.target_result.to_dict() if self.target_result else None,
            'structure_result': self.structure_result.to_dict() if self.structure_result else None,
            'design_result': self.design_result.to_dict() if self.design_result else None,
            'screening_result': self.screening_result.to_dict() if self.screening_result else None,
            'candidate_compounds': self.candidate_compounds[:20],
            'config': self.config,
            'logs': self.logs[-50:]  # Last 50 logs
        }


class AIDrugDiscoveryResearcher:
    """
    Fully Automated AI Drug Discovery Researcher

    Orchestrates the complete drug discovery pipeline from
    disease input to candidate compound selection.

    Pipeline:
    1. Target Discovery - Network analysis based target selection
    2. Structure Retrieval - PDB/AlphaFold structure search
    3. Structure-Based Design - Binding analysis and docking
    4. Virtual Screening - Compound library screening
    5. Report Generation - Comprehensive results report
    """

    def __init__(self, work_dir: str = "research_projects"):
        self.work_dir = work_dir
        os.makedirs(work_dir, exist_ok=True)

        # Initialize all modules
        self.target_discovery = TargetDiscovery()
        self.structure_retrieval = StructureRetrieval()
        self.structure_design = StructureBasedDesign()
        self.virtual_screening = VirtualScreening()

        # Active projects
        self.projects: Dict[str, ResearchProject] = {}

    def create_project(self, disease: str, config: Optional[Dict] = None) -> ResearchProject:
        """
        Create a new drug discovery research project

        Args:
            disease: Target disease (e.g., "lung cancer", "diabetes")
            config: Optional configuration parameters

        Returns:
            ResearchProject instance
        """
        project_id = f"PROJ_{datetime.now().strftime('%Y%m%d_%H%M%S')}_{disease.replace(' ', '_')[:20]}"

        default_config = {
            'max_targets': 10,
            'prefer_experimental_structures': True,
            'min_structure_coverage': 0.7,
            'docking_method': 'diffdock',
            'num_docking_poses': 10,
            'screening_library': 'zinc',
            'max_screening_compounds': 1000,
            'apply_lipinski': True,
            'apply_veber': True
        }

        if config:
            default_config.update(config)

        project = ResearchProject(
            project_id=project_id,
            disease=disease,
            config=default_config
        )

        self.projects[project_id] = project
        self._log(project, "Project created", {"disease": disease})

        return project

    def run_full_pipeline(self, project: ResearchProject) -> ResearchProject:
        """
        Run the complete drug discovery pipeline

        Args:
            project: Research project to execute

        Returns:
            Updated project with all results
        """
        logger.info(f"Starting full pipeline for project: {project.project_id}")
        project.status = ResearchStatus.RUNNING
        self._log(project, "Pipeline started")

        try:
            # Stage 1: Target Discovery
            project = self._run_target_discovery(project)

            if not project.target_result or not project.target_result.selected_target:
                raise Exception("No suitable target found")

            # Stage 2: Structure Retrieval
            project = self._run_structure_retrieval(project)

            if not project.structure_result or not project.structure_result.structure:
                raise Exception("No structure available for target")

            # Stage 3: Structure-Based Design
            project = self._run_structure_based_design(project)

            # Stage 4: Virtual Screening
            project = self._run_virtual_screening(project)

            # Stage 5: Generate Report
            project = self._generate_report(project)

            project.status = ResearchStatus.COMPLETED
            project.current_stage = PipelineStage.REPORT_GENERATION
            self._log(project, "Pipeline completed successfully")

        except Exception as e:
            project.status = ResearchStatus.FAILED
            self._log(project, f"Pipeline failed: {str(e)}", level="error")
            logger.error(f"Pipeline failed: {e}")

        # Save project
        self._save_project(project)

        return project

    def _run_target_discovery(self, project: ResearchProject) -> ResearchProject:
        """Execute target discovery stage"""
        project.current_stage = PipelineStage.TARGET_DISCOVERY
        self._log(project, "Starting target discovery")
        start_time = time.time()

        # Search for targets
        targets = self.target_discovery.search_disease_targets(
            disease_name=project.disease,
            limit=project.config.get('max_targets', 10)
        )

        # Select best target
        selected_target = targets[0] if targets else None

        # Perform network analysis on top targets
        network_analysis = None
        if len(targets) >= 3:
            protein_ids = [t.uniprot_id for t in targets[:10]]
            network_analysis = self.target_discovery.analyze_protein_network(protein_ids)

        runtime = time.time() - start_time

        project.target_result = TargetResult(
            targets=targets,
            selected_target=selected_target,
            network_analysis=network_analysis,
            runtime_seconds=runtime
        )

        self._log(project, f"Target discovery completed", {
            "targets_found": len(targets),
            "selected_target": selected_target.gene_name if selected_target else None
        })

        return project

    def _run_structure_retrieval(self, project: ResearchProject) -> ResearchProject:
        """Execute structure retrieval stage"""
        project.current_stage = PipelineStage.STRUCTURE_RETRIEVAL
        self._log(project, "Starting structure retrieval")
        start_time = time.time()

        target = project.target_result.selected_target
        uniprot_id = target.uniprot_id

        # Get best available structure
        structure = self.structure_retrieval.get_structure(
            uniprot_id=uniprot_id,
            prefer_experimental=project.config.get('prefer_experimental_structures', True),
            min_coverage=project.config.get('min_structure_coverage', 0.7)
        )

        # Get alternative structures
        alternatives = []
        if structure:
            pdb_structures = self.structure_retrieval.search_pdb_by_uniprot(uniprot_id)
            alternatives = [s for s in pdb_structures if s.structure_id != structure.structure_id][:5]

        runtime = time.time() - start_time

        source = "PDB" if structure and "AF-" not in structure.structure_id else "AlphaFold"

        project.structure_result = StructureResult(
            structure=structure,
            alternative_structures=alternatives,
            source=source,
            runtime_seconds=runtime
        )

        self._log(project, f"Structure retrieval completed", {
            "structure_found": structure is not None,
            "structure_id": structure.structure_id if structure else None,
            "source": source
        })

        return project

    def _run_structure_based_design(self, project: ResearchProject) -> ResearchProject:
        """Execute structure-based design stage"""
        project.current_stage = PipelineStage.BINDING_ANALYSIS
        self._log(project, "Starting structure-based design")
        start_time = time.time()

        structure = project.structure_result.structure
        pdb_content = structure.pdb_content

        # Analyze binding site
        binding_site = None
        if structure.ligands:
            # Use existing ligand to define binding site
            ligand = structure.ligands[0]
            binding_site = self.structure_design.analyze_binding_site(
                pdb_content=pdb_content,
                ligand_resname=ligand['resname']
            )
            self._log(project, f"Binding site analyzed around ligand: {ligand['resname']}")

        # Get known active compounds for docking validation
        target = project.target_result.selected_target
        known_actives = self.virtual_screening.search_known_actives(target.uniprot_id)

        # Perform docking on known actives (validation)
        docking_results = []
        project.current_stage = PipelineStage.MOLECULAR_DOCKING

        for compound in known_actives[:5]:  # Dock top 5 known actives
            self._log(project, f"Docking compound: {compound.name}")

            result = self.structure_design.dock_ligand(
                protein_pdb=pdb_content,
                ligand_smiles=compound.smiles,
                ligand_name=compound.name,
                method=DockingMethod.DIFFDOCK,
                num_poses=project.config.get('num_docking_poses', 10)
            )
            docking_results.append(result)

        # Generate pharmacophore model
        pharmacophore = None
        if binding_site:
            pharmacophore = self.structure_design.generate_pharmacophore(binding_site)

        # Extract top compounds from docking
        top_compounds = []
        for result in docking_results:
            if result.success and result.poses:
                top_compounds.append({
                    'name': result.ligand_name,
                    'smiles': result.ligand_smiles,
                    'docking_score': result.best_score,
                    'num_poses': len(result.poses)
                })

        top_compounds.sort(key=lambda x: x['docking_score'])

        runtime = time.time() - start_time

        project.design_result = DesignResult(
            binding_site=binding_site,
            docking_results=docking_results,
            pharmacophore=pharmacophore,
            top_compounds=top_compounds,
            runtime_seconds=runtime
        )

        self._log(project, "Structure-based design completed", {
            "binding_site_residues": len(binding_site.residues) if binding_site else 0,
            "compounds_docked": len(docking_results)
        })

        return project

    def _run_virtual_screening(self, project: ResearchProject) -> ResearchProject:
        """Execute virtual screening stage"""
        project.current_stage = PipelineStage.VIRTUAL_SCREENING
        self._log(project, "Starting virtual screening")
        start_time = time.time()

        target = project.target_result.selected_target

        # Screen compound library
        library_source = CompoundSource.ZINC
        lib_name = project.config.get('screening_library', 'zinc').lower()
        if lib_name == 'chembl':
            library_source = CompoundSource.CHEMBL
        elif lib_name == 'pubchem':
            library_source = CompoundSource.PUBCHEM

        from .virtual_screening import DrugLikenessRule
        filters = []
        if project.config.get('apply_lipinski', True):
            filters.append(DrugLikenessRule.LIPINSKI)
        if project.config.get('apply_veber', True):
            filters.append(DrugLikenessRule.VEBER)

        screening_result = self.virtual_screening.screen_library(
            target_id=target.uniprot_id,
            library_source=library_source,
            filters=filters,
            max_compounds=project.config.get('max_screening_compounds', 1000)
        )

        # Re-dock top screening hits
        structure = project.structure_result.structure
        if structure and structure.pdb_content:
            for compound in screening_result.compounds[:10]:
                result = self.structure_design.dock_ligand(
                    protein_pdb=structure.pdb_content,
                    ligand_smiles=compound.smiles,
                    ligand_name=compound.name,
                    num_poses=5
                )
                if result.success:
                    compound.docking_score = result.best_score

            # Re-rank by docking score
            screening_result.compounds.sort(
                key=lambda c: c.docking_score if c.docking_score else 0
            )

        runtime = time.time() - start_time

        project.screening_result = ScreeningResult2(
            total_screened=screening_result.total_screened,
            hits=screening_result.passed_filters,
            top_compounds=screening_result.compounds[:50],
            filters_applied=[f.value for f in filters],
            runtime_seconds=runtime
        )

        # Update candidate compounds
        project.candidate_compounds = [
            c.to_dict() for c in screening_result.compounds[:20]
        ]

        self._log(project, "Virtual screening completed", {
            "total_screened": screening_result.total_screened,
            "hits": screening_result.passed_filters,
            "hit_rate": f"{screening_result.passed_filters/max(1,screening_result.total_screened):.1%}"
        })

        return project

    def _generate_report(self, project: ResearchProject) -> ResearchProject:
        """Generate comprehensive research report"""
        project.current_stage = PipelineStage.REPORT_GENERATION
        self._log(project, "Generating research report")

        target = project.target_result.selected_target
        structure = project.structure_result.structure

        report = {
            'project_summary': {
                'project_id': project.project_id,
                'disease': project.disease,
                'created_at': project.created_at,
                'completed_at': datetime.now().isoformat(),
                'status': 'SUCCESS'
            },
            'target_summary': {
                'gene_name': target.gene_name,
                'uniprot_id': target.uniprot_id,
                'protein_name': target.protein_name,
                'target_type': target.target_type.value,
                'druggability_score': target.druggability_score,
                'disease_association_score': target.disease_association_score,
                'known_drugs': target.known_drugs
            },
            'structure_summary': {
                'structure_id': structure.structure_id if structure else None,
                'source': project.structure_result.source,
                'quality': structure.quality.value if structure else None,
                'resolution': structure.resolution if structure else None,
                'ligands_count': len(structure.ligands) if structure else 0
            },
            'design_summary': {
                'binding_site_residues': len(project.design_result.binding_site.residues) if project.design_result.binding_site else 0,
                'druggability': project.design_result.binding_site.druggability_score if project.design_result.binding_site else 0,
                'compounds_docked': len(project.design_result.docking_results),
                'top_docking_compounds': project.design_result.top_compounds[:5]
            },
            'screening_summary': {
                'library_screened': project.config.get('screening_library', 'zinc').upper(),
                'total_compounds': project.screening_result.total_screened,
                'hits': project.screening_result.hits,
                'hit_rate': project.screening_result.hits / max(1, project.screening_result.total_screened),
                'filters_applied': project.screening_result.filters_applied
            },
            'candidate_compounds': project.candidate_compounds[:20],
            'recommendations': self._generate_recommendations(project),
            'next_steps': [
                "Perform detailed ADMET profiling on top candidates",
                "Conduct molecular dynamics simulations for binding validation",
                "Synthesize and test top 5-10 compounds in biochemical assays",
                "Evaluate selectivity against related targets",
                "Assess cellular activity in disease-relevant models"
            ]
        }

        project.report = report
        self._log(project, "Report generation completed")

        return project

    def _generate_recommendations(self, project: ResearchProject) -> List[str]:
        """Generate research recommendations based on results"""
        recommendations = []

        # Target-based recommendations
        target = project.target_result.selected_target
        if target.druggability_score < 0.5:
            recommendations.append(
                f"Target {target.gene_name} has moderate druggability. "
                "Consider alternative binding sites or allosteric approaches."
            )
        else:
            recommendations.append(
                f"Target {target.gene_name} shows good druggability (score: {target.druggability_score:.2f}). "
                "Proceed with structure-based optimization."
            )

        # Structure-based recommendations
        if project.structure_result.source == "AlphaFold":
            recommendations.append(
                "Structure is predicted (AlphaFold). Experimental validation recommended, "
                "especially for binding site region."
            )

        # Screening recommendations
        hit_rate = project.screening_result.hits / max(1, project.screening_result.total_screened)
        if hit_rate < 0.1:
            recommendations.append(
                f"Low hit rate ({hit_rate:.1%}). Consider relaxing filters or "
                "exploring different chemical scaffolds."
            )
        else:
            recommendations.append(
                f"Good hit rate ({hit_rate:.1%}). Focus on optimizing ADMET properties "
                "of top candidates."
            )

        # Top compound recommendations
        if project.candidate_compounds:
            top_score = project.candidate_compounds[0].get('docking_score', 0)
            if top_score and top_score < -8:
                recommendations.append(
                    f"Top compound shows strong binding (score: {top_score:.1f} kcal/mol). "
                    "Prioritize for experimental validation."
                )

        return recommendations

    def _log(self, project: ResearchProject, message: str,
             data: Optional[Dict] = None, level: str = "info"):
        """Add log entry to project"""
        log_entry = {
            'timestamp': datetime.now().isoformat(),
            'level': level,
            'stage': project.current_stage.value,
            'message': message
        }
        if data:
            log_entry['data'] = data

        project.logs.append(log_entry)
        logger.info(f"[{project.project_id}] {message}")

    def _save_project(self, project: ResearchProject):
        """Save project to file"""
        project_dir = os.path.join(self.work_dir, project.project_id)
        os.makedirs(project_dir, exist_ok=True)

        # Save project data
        project_file = os.path.join(project_dir, "project.json")
        with open(project_file, 'w') as f:
            json.dump(project.to_dict(), f, indent=2, default=str)

        # Save report separately
        if project.report:
            report_file = os.path.join(project_dir, "report.json")
            with open(report_file, 'w') as f:
                json.dump(project.report, f, indent=2)

        logger.info(f"Project saved to: {project_dir}")

    def load_project(self, project_id: str) -> Optional[ResearchProject]:
        """Load project from file"""
        project_file = os.path.join(self.work_dir, project_id, "project.json")

        if os.path.exists(project_file):
            with open(project_file, 'r') as f:
                data = json.load(f)

            # Reconstruct project (simplified)
            project = ResearchProject(
                project_id=data['project_id'],
                disease=data['disease'],
                status=ResearchStatus(data['status'])
            )
            return project

        return None

    def get_project_summary(self, project: ResearchProject) -> str:
        """Get human-readable project summary"""
        lines = [
            f"\n{'='*60}",
            f"AI Drug Discovery Research Report",
            f"{'='*60}",
            f"\nProject: {project.project_id}",
            f"Disease: {project.disease}",
            f"Status: {project.status.value.upper()}",
            f"\n{'─'*60}",
            "TARGET DISCOVERY",
            f"{'─'*60}",
        ]

        if project.target_result and project.target_result.selected_target:
            target = project.target_result.selected_target
            lines.extend([
                f"Selected Target: {target.gene_name} ({target.uniprot_id})",
                f"Protein: {target.protein_name}",
                f"Type: {target.target_type.value}",
                f"Druggability Score: {target.druggability_score:.2f}",
                f"Disease Association: {target.disease_association_score:.2f}"
            ])

        lines.extend([f"\n{'─'*60}", "STRUCTURE", f"{'─'*60}"])

        if project.structure_result and project.structure_result.structure:
            struct = project.structure_result.structure
            lines.extend([
                f"Structure ID: {struct.structure_id}",
                f"Source: {project.structure_result.source}",
                f"Quality: {struct.quality.value}",
                f"Resolution: {struct.resolution or 'N/A'} Å",
                f"Ligands: {len(struct.ligands)}"
            ])

        lines.extend([f"\n{'─'*60}", "VIRTUAL SCREENING", f"{'─'*60}"])

        if project.screening_result:
            sr = project.screening_result
            hit_rate = sr.hits / max(1, sr.total_screened)
            lines.extend([
                f"Compounds Screened: {sr.total_screened}",
                f"Hits: {sr.hits}",
                f"Hit Rate: {hit_rate:.1%}",
                f"Filters: {', '.join(sr.filters_applied)}"
            ])

        lines.extend([f"\n{'─'*60}", "TOP CANDIDATES", f"{'─'*60}"])

        if project.candidate_compounds:
            for i, compound in enumerate(project.candidate_compounds[:5], 1):
                name = compound.get('name', 'Unknown')
                score = compound.get('docking_score', 'N/A')
                lines.append(f"{i}. {name}: {score} kcal/mol")

        lines.append(f"\n{'='*60}\n")

        return '\n'.join(lines)


# Main entry point functions
def run_drug_discovery(disease: str, config: Optional[Dict] = None) -> ResearchProject:
    """
    Run fully automated drug discovery pipeline

    Args:
        disease: Target disease (e.g., "lung cancer", "Alzheimer's")
        config: Optional configuration parameters

    Returns:
        Completed ResearchProject with all results
    """
    researcher = AIDrugDiscoveryResearcher()
    project = researcher.create_project(disease, config)
    project = researcher.run_full_pipeline(project)

    print(researcher.get_project_summary(project))

    return project


def quick_target_search(disease: str, limit: int = 5) -> List[Dict]:
    """
    Quick search for drug targets

    Args:
        disease: Disease name
        limit: Maximum targets

    Returns:
        List of target dictionaries
    """
    targets = discover_targets(disease, limit)
    return [t.to_dict() for t in targets]


if __name__ == "__main__":
    print("\n" + "="*60)
    print("AI Drug Discovery Researcher - Demo")
    print("="*60)

    # Run demo pipeline
    project = run_drug_discovery(
        disease="lung cancer",
        config={
            'max_targets': 5,
            'max_screening_compounds': 100
        }
    )

    print("\nPipeline execution completed!")
    print(f"Project ID: {project.project_id}")
    print(f"Status: {project.status.value}")
    print(f"Candidate compounds found: {len(project.candidate_compounds)}")
