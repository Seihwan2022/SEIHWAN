"""
Molecular Dynamics Simulation Module
Performs energy minimization and MD simulation for peptides
"""

import numpy as np
from Bio.PDB import PDBParser, PDBIO, Select
from Bio.PDB.Polypeptide import PPBuilder
import tempfile
import os
from typing import Dict, List, Tuple, Optional
import json


class SimplifiedMDSimulator:
    """
    Simplified molecular dynamics simulator for peptides
    Uses simplified force field for demonstration
    """

    def __init__(self):
        self.parser = PDBParser(QUIET=True)
        self.kb = 1.987204e-3  # Boltzmann constant in kcal/(mol·K)

    def calculate_distance(self, coord1: np.ndarray, coord2: np.ndarray) -> float:
        """Calculate Euclidean distance between two coordinates"""
        return np.linalg.norm(coord1 - coord2)

    def extract_ca_coordinates(self, pdb_content: str) -> Tuple[np.ndarray, List[str]]:
        """
        Extract C-alpha coordinates from PDB structure

        Args:
            pdb_content: PDB format string

        Returns:
            Tuple of (coordinates array, residue names)
        """
        with tempfile.NamedTemporaryFile(mode='w', suffix='.pdb', delete=False) as f:
            f.write(pdb_content)
            temp_path = f.name

        structure = self.parser.get_structure('peptide', temp_path)
        os.unlink(temp_path)

        ca_coords = []
        residues = []

        for model in structure:
            for chain in model:
                for residue in chain:
                    if 'CA' in residue:
                        ca_coords.append(residue['CA'].coord)
                        residues.append(residue.resname)

        return np.array(ca_coords), residues

    def calculate_energy(self, coords: np.ndarray, residues: List[str]) -> Dict[str, float]:
        """
        Calculate simplified potential energy

        Args:
            coords: C-alpha coordinates
            residues: Residue names

        Returns:
            Dictionary of energy components
        """
        n_residues = len(coords)

        # Bond energy (between consecutive residues)
        bond_energy = 0.0
        ideal_bond_length = 3.8  # Å
        k_bond = 100.0  # kcal/(mol·Å²)

        for i in range(n_residues - 1):
            dist = self.calculate_distance(coords[i], coords[i + 1])
            bond_energy += k_bond * (dist - ideal_bond_length) ** 2

        # Van der Waals energy (simplified)
        vdw_energy = 0.0
        epsilon = 0.5  # kcal/mol
        sigma = 4.0  # Å

        for i in range(n_residues):
            for j in range(i + 2, n_residues):  # Skip adjacent residues
                dist = self.calculate_distance(coords[i], coords[j])
                if dist > 0.1:  # Avoid division by zero
                    # Lennard-Jones potential (simplified)
                    vdw_energy += epsilon * ((sigma / dist) ** 12 - 2 * (sigma / dist) ** 6)

        # Hydrophobic interactions
        hydrophobic = set(['ALA', 'VAL', 'LEU', 'ILE', 'MET', 'PHE', 'TRP', 'PRO'])
        hydrophobic_energy = 0.0

        for i in range(n_residues):
            for j in range(i + 3, n_residues):
                if residues[i] in hydrophobic and residues[j] in hydrophobic:
                    dist = self.calculate_distance(coords[i], coords[j])
                    if dist < 8.0:
                        hydrophobic_energy -= 1.0  # Favorable interaction

        total_energy = bond_energy + vdw_energy + hydrophobic_energy

        return {
            'total': round(total_energy, 2),
            'bond': round(bond_energy, 2),
            'vdw': round(vdw_energy, 2),
            'hydrophobic': round(hydrophobic_energy, 2)
        }

    def energy_minimization(self, coords: np.ndarray, residues: List[str],
                          max_iterations: int = 100, learning_rate: float = 0.01) -> Tuple[np.ndarray, List[float]]:
        """
        Perform simplified energy minimization using gradient descent

        Args:
            coords: Initial coordinates
            residues: Residue names
            max_iterations: Maximum optimization steps
            learning_rate: Step size for gradient descent

        Returns:
            Tuple of (minimized coordinates, energy trajectory)
        """
        coords = coords.copy()
        energy_trajectory = []

        for iteration in range(max_iterations):
            # Calculate current energy
            energy = self.calculate_energy(coords, residues)
            energy_trajectory.append(energy['total'])

            # Simple gradient descent (numerical gradient)
            forces = np.zeros_like(coords)
            epsilon = 0.01

            for i in range(len(coords)):
                for j in range(3):
                    # Numerical gradient
                    coords_plus = coords.copy()
                    coords_plus[i, j] += epsilon
                    energy_plus = self.calculate_energy(coords_plus, residues)['total']

                    coords_minus = coords.copy()
                    coords_minus[i, j] -= epsilon
                    energy_minus = self.calculate_energy(coords_minus, residues)['total']

                    forces[i, j] = -(energy_plus - energy_minus) / (2 * epsilon)

            # Update coordinates
            coords += learning_rate * forces

            # Check convergence
            if iteration > 0 and abs(energy_trajectory[-1] - energy_trajectory[-2]) < 0.1:
                print(f"Converged at iteration {iteration}")
                break

        return coords, energy_trajectory

    def calculate_rmsd(self, coords1: np.ndarray, coords2: np.ndarray) -> float:
        """
        Calculate RMSD between two coordinate sets

        Args:
            coords1: First coordinate set
            coords2: Second coordinate set

        Returns:
            RMSD value in Angstroms
        """
        # Center coordinates
        coords1_centered = coords1 - coords1.mean(axis=0)
        coords2_centered = coords2 - coords2.mean(axis=0)

        # Calculate RMSD
        diff = coords1_centered - coords2_centered
        rmsd = np.sqrt(np.mean(np.sum(diff ** 2, axis=1)))

        return rmsd

    def calculate_rmsf(self, trajectory: List[np.ndarray]) -> np.ndarray:
        """
        Calculate Root Mean Square Fluctuation per residue

        Args:
            trajectory: List of coordinate arrays

        Returns:
            RMSF values per residue
        """
        trajectory = np.array(trajectory)
        mean_coords = trajectory.mean(axis=0)

        rmsf = np.sqrt(np.mean(np.sum((trajectory - mean_coords) ** 2, axis=2), axis=0))

        return rmsf

    def calculate_radius_of_gyration(self, coords: np.ndarray) -> float:
        """
        Calculate radius of gyration

        Args:
            coords: Coordinate array

        Returns:
            Radius of gyration in Angstroms
        """
        center = coords.mean(axis=0)
        distances = np.sum((coords - center) ** 2, axis=1)
        rg = np.sqrt(distances.mean())

        return rg

    def run_simple_md(self, pdb_content: str, n_steps: int = 100,
                     temperature: float = 300.0) -> Dict:
        """
        Run simplified molecular dynamics simulation

        Args:
            pdb_content: PDB format string
            n_steps: Number of MD steps
            temperature: Temperature in Kelvin

        Returns:
            Dictionary with simulation results
        """
        # Extract coordinates
        initial_coords, residues = self.extract_ca_coordinates(pdb_content)

        # Energy minimization
        print("Performing energy minimization...")
        minimized_coords, energy_trajectory = self.energy_minimization(
            initial_coords, residues, max_iterations=50
        )

        # Simple MD simulation (Langevin dynamics approximation)
        print(f"Running MD simulation for {n_steps} steps...")
        trajectory = [minimized_coords.copy()]
        energies = []

        coords = minimized_coords.copy()
        dt = 0.001  # Time step (ps)
        friction = 1.0

        for step in range(n_steps):
            # Add random thermal motion
            random_force = np.random.randn(*coords.shape) * np.sqrt(2 * self.kb * temperature * friction / dt)

            # Simple integration (Euler method)
            coords += random_force * dt * 0.1  # Scaled down for stability

            trajectory.append(coords.copy())

            # Calculate energy
            energy = self.calculate_energy(coords, residues)
            energies.append(energy['total'])

        # Analysis
        rmsd_values = [self.calculate_rmsd(initial_coords, frame) for frame in trajectory]
        rmsf_values = self.calculate_rmsf(trajectory)
        rg_values = [self.calculate_radius_of_gyration(frame) for frame in trajectory]

        final_energy = self.calculate_energy(trajectory[-1], residues)

        return {
            'initial_energy': self.calculate_energy(initial_coords, residues),
            'minimized_energy': self.calculate_energy(minimized_coords, residues),
            'final_energy': final_energy,
            'energy_trajectory': energies,
            'minimization_trajectory': energy_trajectory,
            'rmsd_trajectory': [round(r, 2) for r in rmsd_values[::max(1, len(rmsd_values)//50)]],  # Subsample
            'rmsf_per_residue': [round(r, 2) for r in rmsf_values],
            'radius_of_gyration': [round(r, 2) for r in rg_values[::max(1, len(rg_values)//50)]],
            'mean_rmsd': round(np.mean(rmsd_values), 2),
            'mean_rmsf': round(np.mean(rmsf_values), 2),
            'mean_rg': round(np.mean(rg_values), 2),
            'n_steps': n_steps,
            'temperature': temperature
        }


def simulate_peptide_dynamics(pdb_content: str, n_steps: int = 100,
                              temperature: float = 300.0) -> Dict:
    """
    Main function to run MD simulation

    Args:
        pdb_content: PDB format string
        n_steps: Number of simulation steps
        temperature: Temperature in Kelvin

    Returns:
        Simulation results
    """
    simulator = SimplifiedMDSimulator()
    results = simulator.run_simple_md(pdb_content, n_steps, temperature)

    return results


if __name__ == "__main__":
    # Test with a simple PDB structure
    print("Testing MD simulation module...")

    # Create a simple test structure
    test_pdb = """ATOM      1  CA  GLY A   1       0.000   0.000   0.000  1.00  0.00           C
ATOM      2  CA  ALA A   2       3.800   0.000   0.000  1.00  0.00           C
ATOM      3  CA  VAL A   3       7.600   0.000   0.000  1.00  0.00           C
ATOM      4  CA  LEU A   4      11.400   0.000   0.000  1.00  0.00           C
END"""

    result = simulate_peptide_dynamics(test_pdb, n_steps=50)

    print("\nSimulation Results:")
    print(f"Initial Energy: {result['initial_energy']['total']} kcal/mol")
    print(f"Minimized Energy: {result['minimized_energy']['total']} kcal/mol")
    print(f"Final Energy: {result['final_energy']['total']} kcal/mol")
    print(f"Mean RMSD: {result['mean_rmsd']} Å")
    print(f"Mean RMSF: {result['mean_rmsf']} Å")
    print(f"Mean Radius of Gyration: {result['mean_rg']} Å")
