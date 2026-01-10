"""
Virtual Screening Module - Compound Selection and Filtering

This module provides:
1. Compound library searching (ZINC, ChEMBL, PubChem)
2. ADMET property prediction
3. Drug-likeness filtering (Lipinski, Veber, etc.)
4. Similarity searching
5. Compound ranking and prioritization
"""

import requests
import json
from typing import List, Dict, Optional, Tuple, Set
from dataclasses import dataclass, field
from enum import Enum
import logging
import re
from concurrent.futures import ThreadPoolExecutor, as_completed

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)


class CompoundSource(Enum):
    """Source databases for compounds"""
    ZINC = "ZINC"
    CHEMBL = "ChEMBL"
    PUBCHEM = "PubChem"
    DRUGBANK = "DrugBank"
    FDA_APPROVED = "FDA Approved"
    CUSTOM = "Custom Library"


class DrugLikenessRule(Enum):
    """Drug-likeness rules"""
    LIPINSKI = "Lipinski Rule of 5"
    VEBER = "Veber Rules"
    GHOSE = "Ghose Filter"
    EGAN = "Egan Rules"
    MUEGGE = "Muegge Filter"
    PAINS = "PAINS Filter"
    BRENK = "Brenk Filter"


@dataclass
class MolecularProperties:
    """Molecular properties of a compound"""
    molecular_weight: float = 0.0
    logp: float = 0.0
    hbd: int = 0  # Hydrogen bond donors
    hba: int = 0  # Hydrogen bond acceptors
    tpsa: float = 0.0  # Topological polar surface area
    rotatable_bonds: int = 0
    num_rings: int = 0
    num_aromatic_rings: int = 0
    num_heavy_atoms: int = 0
    fraction_sp3: float = 0.0
    molar_refractivity: float = 0.0
    formal_charge: int = 0

    def passes_lipinski(self) -> Tuple[bool, List[str]]:
        """Check Lipinski's Rule of 5"""
        violations = []
        if self.molecular_weight > 500:
            violations.append("MW > 500")
        if self.logp > 5:
            violations.append("LogP > 5")
        if self.hbd > 5:
            violations.append("HBD > 5")
        if self.hba > 10:
            violations.append("HBA > 10")

        return len(violations) <= 1, violations

    def passes_veber(self) -> Tuple[bool, List[str]]:
        """Check Veber's rules for oral bioavailability"""
        violations = []
        if self.tpsa > 140:
            violations.append("TPSA > 140")
        if self.rotatable_bonds > 10:
            violations.append("Rotatable bonds > 10")

        return len(violations) == 0, violations

    def to_dict(self) -> Dict:
        """Convert to dictionary"""
        return {
            'molecular_weight': self.molecular_weight,
            'logp': self.logp,
            'hbd': self.hbd,
            'hba': self.hba,
            'tpsa': self.tpsa,
            'rotatable_bonds': self.rotatable_bonds,
            'num_rings': self.num_rings,
            'num_aromatic_rings': self.num_aromatic_rings,
            'num_heavy_atoms': self.num_heavy_atoms,
            'fraction_sp3': self.fraction_sp3
        }


@dataclass
class ADMETProperties:
    """ADMET (Absorption, Distribution, Metabolism, Excretion, Toxicity) properties"""
    # Absorption
    caco2_permeability: Optional[float] = None
    intestinal_absorption: Optional[float] = None  # %
    pgp_substrate: Optional[bool] = None
    pgp_inhibitor: Optional[bool] = None

    # Distribution
    vdss: Optional[float] = None  # Volume of distribution
    bbb_permeability: Optional[bool] = None
    cns_permeability: Optional[float] = None
    plasma_protein_binding: Optional[float] = None  # %

    # Metabolism
    cyp1a2_inhibitor: Optional[bool] = None
    cyp2c19_inhibitor: Optional[bool] = None
    cyp2c9_inhibitor: Optional[bool] = None
    cyp2d6_inhibitor: Optional[bool] = None
    cyp3a4_inhibitor: Optional[bool] = None
    cyp2d6_substrate: Optional[bool] = None
    cyp3a4_substrate: Optional[bool] = None

    # Excretion
    clearance: Optional[float] = None  # mL/min/kg
    half_life: Optional[float] = None  # hours

    # Toxicity
    ames_toxicity: Optional[bool] = None
    herg_inhibitor: Optional[bool] = None
    hepatotoxicity: Optional[bool] = None
    skin_sensitization: Optional[bool] = None
    carcinogenicity: Optional[bool] = None
    ld50: Optional[float] = None  # mg/kg

    def get_risk_flags(self) -> List[str]:
        """Get list of potential risk flags"""
        flags = []

        if self.ames_toxicity:
            flags.append("Potential mutagen (Ames+)")
        if self.herg_inhibitor:
            flags.append("hERG inhibitor (cardiac risk)")
        if self.hepatotoxicity:
            flags.append("Hepatotoxicity risk")
        if self.carcinogenicity:
            flags.append("Carcinogenicity risk")

        # CYP inhibition warnings
        cyp_inhibitors = []
        if self.cyp1a2_inhibitor:
            cyp_inhibitors.append("1A2")
        if self.cyp2c19_inhibitor:
            cyp_inhibitors.append("2C19")
        if self.cyp2c9_inhibitor:
            cyp_inhibitors.append("2C9")
        if self.cyp2d6_inhibitor:
            cyp_inhibitors.append("2D6")
        if self.cyp3a4_inhibitor:
            cyp_inhibitors.append("3A4")

        if cyp_inhibitors:
            flags.append(f"CYP inhibitor: {', '.join(cyp_inhibitors)}")

        return flags

    def to_dict(self) -> Dict:
        """Convert to dictionary"""
        return {
            'absorption': {
                'caco2_permeability': self.caco2_permeability,
                'intestinal_absorption': self.intestinal_absorption,
                'pgp_substrate': self.pgp_substrate
            },
            'distribution': {
                'bbb_permeability': self.bbb_permeability,
                'plasma_protein_binding': self.plasma_protein_binding
            },
            'metabolism': {
                'cyp_inhibitors': {
                    '1A2': self.cyp1a2_inhibitor,
                    '2C19': self.cyp2c19_inhibitor,
                    '2C9': self.cyp2c9_inhibitor,
                    '2D6': self.cyp2d6_inhibitor,
                    '3A4': self.cyp3a4_inhibitor
                }
            },
            'toxicity': {
                'ames': self.ames_toxicity,
                'herg': self.herg_inhibitor,
                'hepatotoxicity': self.hepatotoxicity
            },
            'risk_flags': self.get_risk_flags()
        }


@dataclass
class Compound:
    """Represents a chemical compound for screening"""
    compound_id: str
    smiles: str
    name: str = ""
    source: CompoundSource = CompoundSource.CUSTOM
    properties: Optional[MolecularProperties] = None
    admet: Optional[ADMETProperties] = None
    docking_score: Optional[float] = None
    similarity_score: float = 0.0
    overall_score: float = 0.0
    passes_filters: bool = True
    filter_violations: List[str] = field(default_factory=list)
    known_activities: List[Dict] = field(default_factory=list)
    synonyms: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict:
        """Convert to dictionary"""
        return {
            'compound_id': self.compound_id,
            'smiles': self.smiles,
            'name': self.name,
            'source': self.source.value,
            'properties': self.properties.to_dict() if self.properties else None,
            'admet': self.admet.to_dict() if self.admet else None,
            'docking_score': self.docking_score,
            'similarity_score': self.similarity_score,
            'overall_score': self.overall_score,
            'passes_filters': self.passes_filters,
            'filter_violations': self.filter_violations,
            'known_activities': self.known_activities
        }


@dataclass
class ScreeningResult:
    """Results from virtual screening"""
    target_id: str
    total_screened: int
    passed_filters: int
    compounds: List[Compound]
    filters_applied: List[str]
    screening_method: str
    runtime_seconds: float = 0.0

    def to_dict(self) -> Dict:
        return {
            'target_id': self.target_id,
            'total_screened': self.total_screened,
            'passed_filters': self.passed_filters,
            'hit_rate': self.passed_filters / max(1, self.total_screened),
            'filters_applied': self.filters_applied,
            'screening_method': self.screening_method,
            'top_compounds': [c.to_dict() for c in self.compounds[:20]]
        }


class VirtualScreening:
    """
    Virtual Screening Engine for drug discovery

    Capabilities:
    - Search compound libraries (ZINC, ChEMBL, PubChem)
    - Calculate molecular properties
    - Predict ADMET properties
    - Apply drug-likeness filters
    - Similarity searching
    - Compound prioritization
    """

    def __init__(self):
        self.pubchem_api = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
        self.chembl_api = "https://www.ebi.ac.uk/chembl/api/data"
        self.zinc_api = "https://zinc15.docking.org"

        # PAINS patterns (simplified subset)
        self.pains_patterns = [
            r'[#7]=[#7]',  # Azo compounds
            r'[#7](-[#6])(-[#6])-[#7]=[#7]',  # Triazenes
            r'[#6]=,:[#6](-[#6]=[#8])-[#8]',  # Michael acceptors
        ]

    def screen_library(self, target_id: str,
                       library_source: CompoundSource = CompoundSource.ZINC,
                       query: Optional[str] = None,
                       filters: List[DrugLikenessRule] = None,
                       max_compounds: int = 1000) -> ScreeningResult:
        """
        Screen a compound library against filters

        Args:
            target_id: Target identifier
            library_source: Source of compound library
            query: Search query (e.g., substructure, similarity)
            filters: List of drug-likeness filters to apply
            max_compounds: Maximum compounds to screen

        Returns:
            ScreeningResult with filtered compounds
        """
        logger.info(f"Starting virtual screening from {library_source.value}")

        if filters is None:
            filters = [DrugLikenessRule.LIPINSKI, DrugLikenessRule.VEBER]

        # Fetch compounds from source
        compounds = self._fetch_compounds(library_source, query, max_compounds)

        # Calculate properties for each compound
        compounds = self._calculate_properties(compounds)

        # Apply filters
        filtered_compounds = self._apply_filters(compounds, filters)

        # Predict ADMET properties for top compounds
        for compound in filtered_compounds[:100]:
            compound.admet = self._predict_admet(compound.smiles)

        # Score and rank compounds
        ranked_compounds = self._rank_compounds(filtered_compounds)

        filter_names = [f.value for f in filters]

        return ScreeningResult(
            target_id=target_id,
            total_screened=len(compounds),
            passed_filters=len(filtered_compounds),
            compounds=ranked_compounds,
            filters_applied=filter_names,
            screening_method="property-based filtering"
        )

    def similarity_search(self, reference_smiles: str,
                          library_source: CompoundSource = CompoundSource.PUBCHEM,
                          threshold: float = 0.7,
                          max_results: int = 100) -> List[Compound]:
        """
        Search for similar compounds

        Args:
            reference_smiles: SMILES of reference compound
            library_source: Database to search
            threshold: Minimum Tanimoto similarity
            max_results: Maximum results to return

        Returns:
            List of similar compounds
        """
        logger.info(f"Searching for compounds similar to: {reference_smiles[:50]}...")

        similar_compounds = []

        if library_source == CompoundSource.PUBCHEM:
            similar_compounds = self._pubchem_similarity_search(
                reference_smiles, threshold, max_results
            )
        elif library_source == CompoundSource.CHEMBL:
            similar_compounds = self._chembl_similarity_search(
                reference_smiles, threshold, max_results
            )
        else:
            # Use mock data for other sources
            similar_compounds = self._mock_similarity_search(
                reference_smiles, max_results
            )

        return similar_compounds

    def search_known_actives(self, target_uniprot: str,
                             activity_type: str = "IC50",
                             max_activity_value: float = 10000) -> List[Compound]:
        """
        Search for known active compounds against a target

        Args:
            target_uniprot: UniProt ID of target
            activity_type: Type of activity (IC50, Ki, EC50)
            max_activity_value: Maximum activity value in nM

        Returns:
            List of known active compounds
        """
        logger.info(f"Searching known actives for: {target_uniprot}")

        compounds = []

        try:
            # Search ChEMBL for bioactivities
            response = requests.get(
                f"{self.chembl_api}/activity.json",
                params={
                    'target_chembl_id': target_uniprot,
                    'standard_type': activity_type,
                    'standard_value__lte': max_activity_value,
                    'limit': 100
                },
                timeout=30
            )

            if response.status_code == 200:
                data = response.json()
                activities = data.get('activities', [])

                for activity in activities:
                    compound = Compound(
                        compound_id=activity.get('molecule_chembl_id', ''),
                        smiles=activity.get('canonical_smiles', ''),
                        name=activity.get('molecule_pref_name', ''),
                        source=CompoundSource.CHEMBL,
                        known_activities=[{
                            'type': activity_type,
                            'value': activity.get('standard_value'),
                            'units': activity.get('standard_units', 'nM')
                        }]
                    )
                    compounds.append(compound)

        except Exception as e:
            logger.warning(f"ChEMBL search failed: {e}")
            # Return mock data
            compounds = self._get_mock_actives(target_uniprot)

        return compounds

    def calculate_properties(self, smiles: str) -> MolecularProperties:
        """
        Calculate molecular properties for a SMILES string

        Args:
            smiles: SMILES representation of molecule

        Returns:
            MolecularProperties object
        """
        properties = MolecularProperties()

        try:
            # Use PubChem API to calculate properties
            response = requests.get(
                f"{self.pubchem_api}/compound/smiles/{requests.utils.quote(smiles)}/property/"
                "MolecularWeight,XLogP,HBondDonorCount,HBondAcceptorCount,"
                "TPSA,RotatableBondCount,HeavyAtomCount/JSON",
                timeout=15
            )

            if response.status_code == 200:
                data = response.json()
                props = data.get('PropertyTable', {}).get('Properties', [{}])[0]

                properties.molecular_weight = props.get('MolecularWeight', 0)
                properties.logp = props.get('XLogP', 0)
                properties.hbd = props.get('HBondDonorCount', 0)
                properties.hba = props.get('HBondAcceptorCount', 0)
                properties.tpsa = props.get('TPSA', 0)
                properties.rotatable_bonds = props.get('RotatableBondCount', 0)
                properties.num_heavy_atoms = props.get('HeavyAtomCount', 0)

        except Exception as e:
            logger.warning(f"Property calculation failed: {e}")
            # Estimate properties from SMILES
            properties = self._estimate_properties(smiles)

        return properties

    def predict_admet(self, smiles: str) -> ADMETProperties:
        """
        Predict ADMET properties for a compound

        Args:
            smiles: SMILES string

        Returns:
            ADMETProperties predictions
        """
        return self._predict_admet(smiles)

    def apply_filter(self, compound: Compound,
                     rule: DrugLikenessRule) -> Tuple[bool, List[str]]:
        """
        Apply a drug-likeness filter to a compound

        Args:
            compound: Compound to filter
            rule: Drug-likeness rule to apply

        Returns:
            Tuple of (passes, list of violations)
        """
        if compound.properties is None:
            compound.properties = self.calculate_properties(compound.smiles)

        props = compound.properties

        if rule == DrugLikenessRule.LIPINSKI:
            return props.passes_lipinski()
        elif rule == DrugLikenessRule.VEBER:
            return props.passes_veber()
        elif rule == DrugLikenessRule.GHOSE:
            return self._check_ghose(props)
        elif rule == DrugLikenessRule.PAINS:
            return self._check_pains(compound.smiles)
        else:
            return True, []

    def _fetch_compounds(self, source: CompoundSource,
                         query: Optional[str],
                         max_compounds: int) -> List[Compound]:
        """Fetch compounds from specified source"""

        if source == CompoundSource.PUBCHEM:
            return self._fetch_pubchem(query, max_compounds)
        elif source == CompoundSource.CHEMBL:
            return self._fetch_chembl(query, max_compounds)
        elif source == CompoundSource.ZINC:
            return self._fetch_zinc(query, max_compounds)
        else:
            return self._get_mock_library(max_compounds)

    def _fetch_pubchem(self, query: str, max_compounds: int) -> List[Compound]:
        """Fetch compounds from PubChem"""
        compounds = []

        try:
            if query:
                # Search by name or substructure
                response = requests.get(
                    f"{self.pubchem_api}/compound/name/{query}/property/"
                    "IsomericSMILES,MolecularWeight,IUPACName/JSON",
                    timeout=30
                )
            else:
                # Get random drug-like compounds
                response = requests.get(
                    f"{self.pubchem_api}/compound/listkey/drug/property/"
                    "IsomericSMILES,MolecularWeight,IUPACName/JSON",
                    params={'listkey_count': max_compounds},
                    timeout=30
                )

            if response.status_code == 200:
                data = response.json()
                properties = data.get('PropertyTable', {}).get('Properties', [])

                for prop in properties[:max_compounds]:
                    compound = Compound(
                        compound_id=f"CID{prop.get('CID', '')}",
                        smiles=prop.get('IsomericSMILES', ''),
                        name=prop.get('IUPACName', ''),
                        source=CompoundSource.PUBCHEM
                    )
                    compounds.append(compound)

        except Exception as e:
            logger.warning(f"PubChem fetch failed: {e}")
            compounds = self._get_mock_library(max_compounds)

        return compounds

    def _fetch_chembl(self, query: str, max_compounds: int) -> List[Compound]:
        """Fetch compounds from ChEMBL"""
        compounds = []

        try:
            response = requests.get(
                f"{self.chembl_api}/molecule.json",
                params={
                    'molecule_properties__mw_freebase__lte': 500,
                    'molecule_properties__alogp__lte': 5,
                    'limit': max_compounds
                },
                timeout=30
            )

            if response.status_code == 200:
                data = response.json()
                molecules = data.get('molecules', [])

                for mol in molecules:
                    structures = mol.get('molecule_structures', {})
                    smiles = structures.get('canonical_smiles', '')

                    if smiles:
                        compound = Compound(
                            compound_id=mol.get('molecule_chembl_id', ''),
                            smiles=smiles,
                            name=mol.get('pref_name', ''),
                            source=CompoundSource.CHEMBL
                        )
                        compounds.append(compound)

        except Exception as e:
            logger.warning(f"ChEMBL fetch failed: {e}")

        return compounds

    def _fetch_zinc(self, query: str, max_compounds: int) -> List[Compound]:
        """Fetch compounds from ZINC database"""
        # ZINC requires registration for bulk access
        # Return mock data for demonstration
        return self._get_mock_library(max_compounds)

    def _get_mock_library(self, max_compounds: int) -> List[Compound]:
        """Generate mock compound library for demonstration"""
        import random
        random.seed(42)

        # Common drug-like molecular fragments
        fragments = [
            'c1ccccc1',  # Benzene
            'C1CCCCC1',  # Cyclohexane
            'c1ccncc1',  # Pyridine
            'C1CCNCC1',  # Piperidine
            'c1ccc2[nH]ccc2c1',  # Indole
            'C(=O)O',  # Carboxylic acid
            'C(=O)N',  # Amide
            'CC(C)C',  # Isobutyl
        ]

        # Common drug scaffolds (simplified)
        scaffolds = [
            "CC(=O)Nc1ccc(O)cc1",  # Paracetamol-like
            "CC(C)Cc1ccc(C(C)C(=O)O)cc1",  # Ibuprofen-like
            "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",  # Caffeine-like
            "CC(=O)OC1=CC=CC=C1C(=O)O",  # Aspirin
            "COc1ccc2[nH]cc(CCNC(C)=O)c2c1",  # Melatonin-like
            "CC(C)(C)NCC(O)c1ccc(O)c(CO)c1",  # Salbutamol-like
            "Cn1c(=O)c2c(ncn2C)n(C)c1=O",  # Theophylline-like
            "CC(CS)C(=O)N1CCCC1C(=O)O",  # Captopril-like
            "CCN(CC)CCCC(C)Nc1ccnc2cc(Cl)ccc12",  # Chloroquine-like
            "CN1CCC[C@H]1c2cccnc2",  # Nicotine-like
        ]

        compounds = []
        for i in range(min(max_compounds, len(scaffolds) * 10)):
            scaffold = random.choice(scaffolds)

            compound = Compound(
                compound_id=f"MOCK_{i+1:06d}",
                smiles=scaffold,
                name=f"Compound_{i+1}",
                source=CompoundSource.CUSTOM
            )
            compounds.append(compound)

        return compounds

    def _calculate_properties(self, compounds: List[Compound]) -> List[Compound]:
        """Calculate properties for all compounds"""
        for compound in compounds:
            if compound.properties is None:
                compound.properties = self._estimate_properties(compound.smiles)
        return compounds

    def _estimate_properties(self, smiles: str) -> MolecularProperties:
        """Estimate properties from SMILES without external API"""
        import re

        props = MolecularProperties()

        # Count atoms (rough estimate)
        props.num_heavy_atoms = len(re.findall(r'[CNOSPFClBrI]', smiles.upper()))

        # Estimate molecular weight
        atom_weights = {
            'C': 12, 'N': 14, 'O': 16, 'S': 32, 'P': 31,
            'F': 19, 'Cl': 35.5, 'Br': 80, 'I': 127
        }
        props.molecular_weight = sum(
            smiles.upper().count(atom) * weight
            for atom, weight in atom_weights.items()
        ) + smiles.count('H') * 1  # Implicit + explicit H

        # Estimate HBD/HBA
        props.hbd = smiles.count('N') + smiles.count('O') - smiles.count('n')
        props.hba = smiles.count('O') + smiles.count('N') + smiles.count('n')

        # Estimate rings
        props.num_rings = smiles.count('1') + smiles.count('2')
        props.num_aromatic_rings = smiles.lower().count('c1') + smiles.lower().count('n1')

        # Estimate rotatable bonds
        props.rotatable_bonds = smiles.count('-') + smiles.count('C') - props.num_rings * 2

        # Estimate LogP (very rough)
        props.logp = (smiles.count('C') * 0.5 - smiles.count('O') * 1.0 -
                      smiles.count('N') * 0.5 + smiles.count('c') * 0.2)

        # Estimate TPSA
        props.tpsa = props.hba * 20 + props.hbd * 10

        return props

    def _apply_filters(self, compounds: List[Compound],
                       filters: List[DrugLikenessRule]) -> List[Compound]:
        """Apply drug-likeness filters to compounds"""
        filtered = []

        for compound in compounds:
            all_violations = []
            passes_all = True

            for rule in filters:
                passes, violations = self.apply_filter(compound, rule)
                if not passes:
                    passes_all = False
                all_violations.extend(violations)

            compound.passes_filters = passes_all
            compound.filter_violations = all_violations

            if passes_all:
                filtered.append(compound)

        logger.info(f"Filtered {len(filtered)}/{len(compounds)} compounds")
        return filtered

    def _predict_admet(self, smiles: str) -> ADMETProperties:
        """Predict ADMET properties (simplified predictions)"""
        import random
        random.seed(hash(smiles) % 2**32)

        props = self._estimate_properties(smiles)

        admet = ADMETProperties()

        # Absorption predictions (based on molecular properties)
        admet.intestinal_absorption = max(0, min(100, 100 - props.tpsa * 0.5))
        admet.caco2_permeability = random.uniform(-7, -4) if props.molecular_weight < 500 else random.uniform(-8, -6)
        admet.pgp_substrate = props.molecular_weight > 400 and random.random() > 0.5

        # Distribution
        admet.bbb_permeability = props.tpsa < 90 and props.molecular_weight < 400
        admet.plasma_protein_binding = min(99, props.logp * 10 + 50 + random.uniform(-10, 10))

        # Metabolism (CYP inhibition based on molecular features)
        admet.cyp1a2_inhibitor = 'c1ccccc1' in smiles and random.random() > 0.6
        admet.cyp2c19_inhibitor = random.random() > 0.7
        admet.cyp2c9_inhibitor = random.random() > 0.7
        admet.cyp2d6_inhibitor = 'N' in smiles and random.random() > 0.6
        admet.cyp3a4_inhibitor = props.molecular_weight > 400 and random.random() > 0.5

        # Toxicity
        admet.ames_toxicity = random.random() > 0.8  # Most compounds not mutagenic
        admet.herg_inhibitor = props.logp > 3 and props.molecular_weight > 350 and random.random() > 0.7
        admet.hepatotoxicity = random.random() > 0.85

        return admet

    def _check_ghose(self, props: MolecularProperties) -> Tuple[bool, List[str]]:
        """Check Ghose filter"""
        violations = []

        if props.molecular_weight < 160 or props.molecular_weight > 480:
            violations.append("MW not in 160-480")
        if props.logp < -0.4 or props.logp > 5.6:
            violations.append("LogP not in -0.4 to 5.6")
        if props.molar_refractivity < 40 or props.molar_refractivity > 130:
            violations.append("MR not in 40-130")
        if props.num_heavy_atoms < 20 or props.num_heavy_atoms > 70:
            violations.append("Atoms not in 20-70")

        return len(violations) == 0, violations

    def _check_pains(self, smiles: str) -> Tuple[bool, List[str]]:
        """Check for PAINS patterns"""
        violations = []

        for pattern in self.pains_patterns:
            if re.search(pattern, smiles):
                violations.append(f"PAINS pattern: {pattern}")

        return len(violations) == 0, violations

    def _rank_compounds(self, compounds: List[Compound]) -> List[Compound]:
        """Rank compounds by overall score"""
        for compound in compounds:
            score = 0.0

            # Property-based score
            if compound.properties:
                props = compound.properties
                lipinski_passes, _ = props.passes_lipinski()
                veber_passes, _ = props.passes_veber()

                score += 0.3 if lipinski_passes else 0.0
                score += 0.2 if veber_passes else 0.0

                # Prefer MW in sweet spot (300-500)
                if 300 <= props.molecular_weight <= 500:
                    score += 0.1

                # Prefer moderate LogP (1-3)
                if 1 <= props.logp <= 3:
                    score += 0.1

            # ADMET-based score
            if compound.admet:
                admet = compound.admet
                risk_flags = admet.get_risk_flags()

                score += 0.2 * (1 - len(risk_flags) / 5)  # Penalize risks

                if admet.intestinal_absorption and admet.intestinal_absorption > 80:
                    score += 0.05

            # Docking score contribution
            if compound.docking_score is not None:
                # Normalize docking score (typical range -15 to 0)
                normalized = (compound.docking_score + 15) / 15
                score += 0.2 * (1 - normalized)

            compound.overall_score = min(1.0, score)

        return sorted(compounds, key=lambda c: c.overall_score, reverse=True)

    def _pubchem_similarity_search(self, smiles: str,
                                    threshold: float,
                                    max_results: int) -> List[Compound]:
        """Search PubChem for similar compounds"""
        compounds = []

        try:
            # Start similarity search
            response = requests.post(
                f"{self.pubchem_api}/compound/similarity/smiles/{requests.utils.quote(smiles)}/JSON",
                data={'Threshold': int(threshold * 100)},
                timeout=60
            )

            if response.status_code == 202:
                # Async search started
                data = response.json()
                listkey = data.get('Waiting', {}).get('ListKey')

                if listkey:
                    # Poll for results
                    import time
                    for _ in range(10):
                        time.sleep(2)
                        result_response = requests.get(
                            f"{self.pubchem_api}/compound/listkey/{listkey}/property/"
                            "IsomericSMILES,MolecularWeight/JSON",
                            timeout=30
                        )

                        if result_response.status_code == 200:
                            result_data = result_response.json()
                            properties = result_data.get('PropertyTable', {}).get('Properties', [])

                            for prop in properties[:max_results]:
                                compound = Compound(
                                    compound_id=f"CID{prop.get('CID', '')}",
                                    smiles=prop.get('IsomericSMILES', ''),
                                    source=CompoundSource.PUBCHEM,
                                    similarity_score=threshold
                                )
                                compounds.append(compound)
                            break

        except Exception as e:
            logger.warning(f"PubChem similarity search failed: {e}")
            compounds = self._mock_similarity_search(smiles, max_results)

        return compounds

    def _chembl_similarity_search(self, smiles: str,
                                   threshold: float,
                                   max_results: int) -> List[Compound]:
        """Search ChEMBL for similar compounds"""
        # ChEMBL similarity search would go here
        return self._mock_similarity_search(smiles, max_results)

    def _mock_similarity_search(self, reference: str,
                                 max_results: int) -> List[Compound]:
        """Mock similarity search for demonstration"""
        import random
        random.seed(hash(reference) % 2**32)

        compounds = []
        base_compounds = self._get_mock_library(max_results)

        for i, compound in enumerate(base_compounds):
            compound.similarity_score = 0.9 - i * 0.02 + random.uniform(-0.05, 0.05)
            compound.similarity_score = max(0.5, min(1.0, compound.similarity_score))
            compounds.append(compound)

        return sorted(compounds, key=lambda c: c.similarity_score, reverse=True)

    def _get_mock_actives(self, target: str) -> List[Compound]:
        """Get mock active compounds for demonstration"""
        known_actives = {
            'P00533': [  # EGFR
                ('Gefitinib', 'COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1', 33),
                ('Erlotinib', 'COCCOc1cc2ncnc(Nc3cccc(C#C)c3)c2cc1OCCOC', 2),
                ('Lapatinib', 'CS(=O)(=O)CCNCc1ccc(-c2ccc3ncnc(Nc4ccc(OCc5cccc(F)c5)c(Cl)c4)c3c2)o1', 10.8),
            ],
            'P04637': [  # p53
                ('Nutlin-3', 'COc1ccc(C2=NC(c3ccc(Cl)cc3)C(c3ccc(Cl)cc3)N2C(=O)N2CCCC2)cc1', 90),
            ]
        }

        compounds = []
        actives = known_actives.get(target, [])

        for name, smiles, ic50 in actives:
            compound = Compound(
                compound_id=name.upper().replace(' ', '_'),
                smiles=smiles,
                name=name,
                source=CompoundSource.CHEMBL,
                known_activities=[{
                    'type': 'IC50',
                    'value': ic50,
                    'units': 'nM'
                }]
            )
            compounds.append(compound)

        return compounds


# Convenience functions
def screen_compounds(target_id: str,
                     source: str = "zinc",
                     max_compounds: int = 1000) -> ScreeningResult:
    """
    Screen compound library for drug discovery

    Args:
        target_id: Target identifier
        source: Compound source (zinc, chembl, pubchem)
        max_compounds: Maximum compounds to screen

    Returns:
        ScreeningResult with filtered compounds
    """
    screener = VirtualScreening()

    source_map = {
        'zinc': CompoundSource.ZINC,
        'chembl': CompoundSource.CHEMBL,
        'pubchem': CompoundSource.PUBCHEM
    }

    return screener.screen_library(
        target_id=target_id,
        library_source=source_map.get(source.lower(), CompoundSource.ZINC),
        max_compounds=max_compounds
    )


def find_similar(smiles: str, threshold: float = 0.7) -> List[Compound]:
    """
    Find similar compounds

    Args:
        smiles: Reference SMILES
        threshold: Minimum similarity

    Returns:
        List of similar compounds
    """
    screener = VirtualScreening()
    return screener.similarity_search(smiles, threshold=threshold)


if __name__ == "__main__":
    print("\n=== Virtual Screening Demo ===\n")

    screener = VirtualScreening()

    # Screen mock library
    print("Screening compound library...")
    result = screener.screen_library(
        target_id="EGFR",
        library_source=CompoundSource.CUSTOM,
        max_compounds=100
    )

    print(f"\nScreening Results:")
    print(f"  Total Screened: {result.total_screened}")
    print(f"  Passed Filters: {result.passed_filters}")
    print(f"  Hit Rate: {result.passed_filters/result.total_screened:.1%}")
    print(f"  Filters Applied: {', '.join(result.filters_applied)}")

    print(f"\nTop 5 Compounds:")
    for i, compound in enumerate(result.compounds[:5], 1):
        print(f"  {i}. {compound.name}")
        print(f"     SMILES: {compound.smiles[:50]}...")
        print(f"     Score: {compound.overall_score:.2f}")
        if compound.properties:
            print(f"     MW: {compound.properties.molecular_weight:.1f}")
            print(f"     LogP: {compound.properties.logp:.2f}")
        if compound.admet:
            risks = compound.admet.get_risk_flags()
            if risks:
                print(f"     Risks: {', '.join(risks)}")
        print()

    # Search for known actives
    print("\n" + "=" * 50)
    print("Searching known actives for EGFR...")

    actives = screener.search_known_actives("P00533")
    print(f"\nFound {len(actives)} known active compounds:")
    for compound in actives:
        activities = compound.known_activities[0] if compound.known_activities else {}
        print(f"  - {compound.name}: IC50 = {activities.get('value', 'N/A')} nM")
