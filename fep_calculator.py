"""
Free Energy Perturbation (FEP) Calculator Module

This module provides simplified FEP calculations for binding free energy estimation.
Uses MM-GBSA/PBSA approximation for rapid estimation.
"""

import numpy as np
from scipy import constants
from typing import Dict, List, Tuple, Optional


class FEPCalculator:
    """
    Simplified FEP calculator for protein-ligand binding free energy

    Uses empirical scoring functions and statistical mechanics principles
    to estimate binding free energy changes.
    """

    # Physical constants
    R = constants.R / 1000  # Gas constant in kcal/(mol*K)
    T = 298.15  # Temperature in Kelvin (25°C)
    RT = R * T  # RT at 298K ≈ 0.593 kcal/mol

    # Solvation parameters (simplified GBSA)
    SOLVENT_DIELECTRIC = 78.5  # Water
    PROTEIN_DIELECTRIC = 4.0   # Protein interior

    # Atom parameters for energy calculation
    ATOM_RADII = {
        'C': 1.70, 'N': 1.55, 'O': 1.52, 'S': 1.80,
        'P': 1.80, 'H': 1.20, 'F': 1.47, 'Cl': 1.75,
        'Br': 1.85, 'I': 1.98
    }

    # van der Waals parameters (ε in kcal/mol)
    VDW_EPSILON = {
        'C': 0.120, 'N': 0.160, 'O': 0.200, 'S': 0.250,
        'P': 0.200, 'H': 0.020, 'F': 0.061, 'Cl': 0.265
    }

    def __init__(self):
        """Initialize FEP calculator"""
        self.energy_components = {}

    def calculate_binding_free_energy(
        self,
        interactions: Dict[str, List],
        binding_site: List[Dict],
        ligand_atoms: List
    ) -> Dict[str, float]:
        """
        Calculate binding free energy using FEP approximation

        Args:
            interactions: Dictionary of protein-ligand interactions
            binding_site: List of binding site residues
            ligand_atoms: List of ligand atoms

        Returns:
            Dictionary containing energy components and total ΔG
        """
        # Calculate energy components
        delta_E_vdw = self._calculate_vdw_energy(interactions)
        delta_E_elec = self._calculate_electrostatic_energy(interactions)
        delta_E_hbond = self._calculate_hbond_energy(interactions)
        delta_G_solv = self._calculate_solvation_energy(interactions, ligand_atoms)
        delta_G_conf = self._calculate_conformational_entropy(binding_site)

        # Total binding free energy (ΔG_bind)
        # ΔG_bind = ΔE_vdw + ΔE_elec + ΔE_hbond + ΔG_solv - TΔS_conf
        delta_G_bind = (
            delta_E_vdw +
            delta_E_elec +
            delta_E_hbond +
            delta_G_solv -
            delta_G_conf
        )

        # Calculate binding affinity (Kd) from ΔG
        # ΔG = RT ln(Kd)
        # Kd = exp(ΔG / RT)
        Kd = np.exp(delta_G_bind / self.RT)
        pKd = -np.log10(Kd)  # Convert to pKd

        self.energy_components = {
            'delta_E_vdw': round(delta_E_vdw, 3),
            'delta_E_elec': round(delta_E_elec, 3),
            'delta_E_hbond': round(delta_E_hbond, 3),
            'delta_G_solv': round(delta_G_solv, 3),
            'delta_G_conf': round(delta_G_conf, 3),
            'delta_G_bind': round(delta_G_bind, 3),
            'Kd_nM': round(Kd * 1e9, 3),  # Convert M to nM
            'pKd': round(pKd, 3),
            'uncertainty': round(self._estimate_uncertainty(), 3)
        }

        return self.energy_components

    def _calculate_vdw_energy(self, interactions: Dict[str, List]) -> float:
        """
        Calculate van der Waals interaction energy

        Uses Lennard-Jones 6-12 potential approximation
        """
        E_vdw = 0.0

        # Hydrophobic interactions contribute to favorable vdw
        hydrophobic = interactions.get('hydrophobic', [])

        for interaction in hydrophobic:
            distance = interaction['distance']
            # Simplified LJ potential
            # E = ε[(σ/r)^12 - 2(σ/r)^6]
            # Using typical values for C-C interactions
            epsilon = 0.12  # kcal/mol
            sigma = 3.5     # Angstroms

            if distance > 0:
                r6 = (sigma / distance) ** 6
                E_vdw += epsilon * (r6 * r6 - 2 * r6)

        # Average contribution per interaction
        if len(hydrophobic) > 0:
            E_vdw = E_vdw * 0.7  # Scaling factor for buried surface

        return E_vdw

    def _calculate_electrostatic_energy(self, interactions: Dict[str, List]) -> float:
        """
        Calculate electrostatic interaction energy

        Includes salt bridges and dipole interactions
        """
        E_elec = 0.0

        # Salt bridges (strong electrostatic)
        salt_bridges = interactions.get('salt_bridges', [])
        for sb in salt_bridges:
            distance = sb.get('distance', 4.0)
            # Coulomb's law with distance-dependent dielectric
            # E = k * q1 * q2 / (ε * r)
            dielectric = 4.0 + 0.5 * distance  # Distance-dependent
            charge_product = 1.0  # Full charges (+1, -1)
            coulomb_constant = 332.0  # kcal*Å/(mol*e^2)

            E_elec += -coulomb_constant * charge_product / (dielectric * distance)

        return E_elec

    def _calculate_hbond_energy(self, interactions: Dict[str, List]) -> float:
        """
        Calculate hydrogen bond energy

        Uses distance and angle-dependent potential
        """
        E_hbond = 0.0

        hydrogen_bonds = interactions.get('hydrogen_bonds', [])

        for hbond in hydrogen_bonds:
            distance = hbond['distance']

            # Optimal H-bond distance is ~2.8 Å
            optimal_dist = 2.8

            # Energy function: E = E_max * exp(-α(r - r0)^2)
            E_max = -3.0  # kcal/mol (typical H-bond strength)
            alpha = 2.0

            E_hbond += E_max * np.exp(-alpha * (distance - optimal_dist) ** 2)

        return E_hbond

    def _calculate_solvation_energy(
        self,
        interactions: Dict[str, List],
        ligand_atoms: List
    ) -> float:
        """
        Calculate solvation free energy change (ΔG_solv)

        Uses simplified GBSA model
        """
        # Desolvation penalty for burying polar atoms
        delta_G_solv = 0.0

        hydrogen_bonds = interactions.get('hydrogen_bonds', [])
        hydrophobic = interactions.get('hydrophobic', [])

        # Polar desolvation penalty
        # Each buried polar atom costs ~2-3 kcal/mol
        n_buried_polar = len(hydrogen_bonds)
        delta_G_solv += n_buried_polar * 2.5

        # Hydrophobic desolvation is favorable
        # Each buried hydrophobic atom gains ~0.3-0.5 kcal/mol
        n_buried_hydrophobic = len(hydrophobic)
        delta_G_solv -= n_buried_hydrophobic * 0.4

        # Ligand size penalty (larger molecules have higher desolvation cost)
        if len(ligand_atoms) > 0:
            size_penalty = 0.02 * len(ligand_atoms)
            delta_G_solv += size_penalty

        return delta_G_solv

    def _calculate_conformational_entropy(self, binding_site: List[Dict]) -> float:
        """
        Calculate conformational entropy loss (TΔS)

        Estimates entropy loss upon binding
        """
        # Rotatable bonds lose ~0.6 kcal/mol per bond
        # Translation/rotation loss ~10-15 kcal/mol

        # Base entropy loss for binding event
        delta_S_binding = 10.0  # kcal/mol at 298K

        # Additional loss based on binding site size
        # Larger binding sites restrict more residues
        n_binding_residues = len(binding_site)
        delta_S_residues = n_binding_residues * 0.3

        total_TdeltaS = delta_S_binding + delta_S_residues

        return total_TdeltaS

    def _estimate_uncertainty(self) -> float:
        """
        Estimate uncertainty in ΔG prediction

        Returns:
            Uncertainty in kcal/mol
        """
        # Typical uncertainty for MM-GBSA is 2-3 kcal/mol
        # This will be reduced by ML model in hybrid approach
        base_uncertainty = 2.5

        # Uncertainty increases with fewer interactions
        n_interactions = sum([
            len(self.energy_components.get(key, []))
            for key in ['delta_E_hbond', 'delta_E_vdw', 'delta_E_elec']
        ])

        if n_interactions < 5:
            base_uncertainty += 1.0

        return base_uncertainty

    def calculate_perturbation_free_energy(
        self,
        state_A_interactions: Dict,
        state_B_interactions: Dict,
        binding_site: List[Dict],
        ligand_atoms_A: List,
        ligand_atoms_B: List
    ) -> Dict[str, float]:
        """
        Calculate free energy difference between two states (A -> B)

        This is the core FEP calculation: ΔΔG = ΔG_B - ΔG_A

        Args:
            state_A_interactions: Interactions in state A
            state_B_interactions: Interactions in state B
            binding_site: Binding site residues
            ligand_atoms_A: Ligand atoms in state A
            ligand_atoms_B: Ligand atoms in state B

        Returns:
            Dictionary with ΔΔG and components
        """
        # Calculate binding free energies for both states
        dG_A = self.calculate_binding_free_energy(
            state_A_interactions,
            binding_site,
            ligand_atoms_A
        )

        dG_B = self.calculate_binding_free_energy(
            state_B_interactions,
            binding_site,
            ligand_atoms_B
        )

        # Relative binding free energy
        ddG = dG_B['delta_G_bind'] - dG_A['delta_G_bind']

        # Relative affinity change
        Kd_ratio = dG_B['Kd_nM'] / dG_A['Kd_nM']

        return {
            'state_A': dG_A,
            'state_B': dG_B,
            'ddG': round(ddG, 3),
            'Kd_ratio': round(Kd_ratio, 3),
            'fold_change': round(1.0 / Kd_ratio if Kd_ratio > 0 else 0, 2)
        }

    def predict_mutation_effect(
        self,
        wild_type_interactions: Dict,
        mutant_interactions: Dict,
        binding_site: List[Dict],
        ligand_atoms: List
    ) -> Dict[str, float]:
        """
        Predict the effect of a mutation on binding affinity

        Args:
            wild_type_interactions: Interactions with wild-type protein
            mutant_interactions: Interactions with mutant protein
            binding_site: Binding site residues
            ligand_atoms: Ligand atoms

        Returns:
            Dictionary with mutation effect predictions
        """
        return self.calculate_perturbation_free_energy(
            wild_type_interactions,
            mutant_interactions,
            binding_site,
            ligand_atoms,
            ligand_atoms  # Same ligand
        )


def estimate_binding_affinity_from_interactions(interactions: Dict[str, List]) -> Dict[str, float]:
    """
    Quick estimation of binding affinity from interaction counts

    This is a simplified scoring function for rapid estimation

    Args:
        interactions: Dictionary of interactions

    Returns:
        Dictionary with estimated binding metrics
    """
    # Empirical scoring weights
    weight_hbond = -1.5      # kcal/mol per H-bond
    weight_hydrophobic = -0.6 # kcal/mol per hydrophobic contact
    weight_pi_stack = -1.0   # kcal/mol per pi-stacking
    weight_salt = -2.0       # kcal/mol per salt bridge

    n_hbonds = len(interactions.get('hydrogen_bonds', []))
    n_hydrophobic = len(interactions.get('hydrophobic', []))
    n_pi = len(interactions.get('pi_stacking', []))
    n_salt = len(interactions.get('salt_bridges', []))

    # Calculate score
    score = (
        n_hbonds * weight_hbond +
        n_hydrophobic * weight_hydrophobic +
        n_pi * weight_pi_stack +
        n_salt * weight_salt
    )

    # Add base penalty for desolvation
    desolvation_penalty = 5.0
    score += desolvation_penalty

    # Convert to Kd (very approximate)
    RT = 0.593  # kcal/mol at 298K
    Kd_M = np.exp(score / RT)
    Kd_nM = Kd_M * 1e9

    return {
        'estimated_dG': round(score, 2),
        'estimated_Kd_nM': round(Kd_nM, 2),
        'n_hbonds': n_hbonds,
        'n_hydrophobic': n_hydrophobic,
        'n_pi_stacking': n_pi,
        'n_salt_bridges': n_salt
    }
