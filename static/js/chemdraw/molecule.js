/**
 * Molecule Class
 * Represents a complete molecule with atoms and bonds
 */
class Molecule {
    constructor() {
        this.atoms = [];
        this.bonds = [];
        this.selectedAtoms = new Set();
        this.selectedBonds = new Set();
    }

    /**
     * Add an atom to the molecule
     */
    addAtom(atom) {
        if (!this.atoms.includes(atom)) {
            this.atoms.push(atom);
        }
        return atom;
    }

    /**
     * Remove an atom from the molecule
     */
    removeAtom(atom) {
        // Remove all bonds connected to this atom
        const bondsToRemove = atom.bonds.slice();
        for (const bond of bondsToRemove) {
            this.removeBond(bond);
        }

        // Remove from selection
        this.selectedAtoms.delete(atom);

        // Remove from atoms array
        const index = this.atoms.indexOf(atom);
        if (index > -1) {
            this.atoms.splice(index, 1);
        }
    }

    /**
     * Add a bond to the molecule
     */
    addBond(bond) {
        if (!this.bonds.includes(bond)) {
            this.bonds.push(bond);

            // Ensure both atoms are in the molecule
            if (bond.atom1 && !this.atoms.includes(bond.atom1)) {
                this.addAtom(bond.atom1);
            }
            if (bond.atom2 && !this.atoms.includes(bond.atom2)) {
                this.addAtom(bond.atom2);
            }
        }
        return bond;
    }

    /**
     * Remove a bond from the molecule
     */
    removeBond(bond) {
        // Remove from atoms
        bond.destroy();

        // Remove from selection
        this.selectedBonds.delete(bond);

        // Remove from bonds array
        const index = this.bonds.indexOf(bond);
        if (index > -1) {
            this.bonds.splice(index, 1);
        }
    }

    /**
     * Find atom at position
     */
    findAtomAt(x, y, threshold = 10) {
        for (const atom of this.atoms) {
            if (atom.distanceToPoint(x, y) <= threshold) {
                return atom;
            }
        }
        return null;
    }

    /**
     * Find bond at position
     */
    findBondAt(x, y, threshold = 5) {
        for (const bond of this.bonds) {
            if (bond.containsPoint(x, y, threshold)) {
                return bond;
            }
        }
        return null;
    }

    /**
     * Get bond between two atoms
     */
    getBondBetween(atom1, atom2) {
        return this.bonds.find(bond =>
            (bond.atom1 === atom1 && bond.atom2 === atom2) ||
            (bond.atom1 === atom2 && bond.atom2 === atom1)
        );
    }

    /**
     * Select atom
     */
    selectAtom(atom, addToSelection = false) {
        if (!addToSelection) {
            this.clearSelection();
        }
        atom.selected = true;
        this.selectedAtoms.add(atom);
    }

    /**
     * Select bond
     */
    selectBond(bond, addToSelection = false) {
        if (!addToSelection) {
            this.clearSelection();
        }
        bond.selected = true;
        this.selectedBonds.add(bond);
    }

    /**
     * Deselect atom
     */
    deselectAtom(atom) {
        atom.selected = false;
        this.selectedAtoms.delete(atom);
    }

    /**
     * Deselect bond
     */
    deselectBond(bond) {
        bond.selected = false;
        this.selectedBonds.delete(bond);
    }

    /**
     * Clear all selections
     */
    clearSelection() {
        for (const atom of this.selectedAtoms) {
            atom.selected = false;
        }
        for (const bond of this.selectedBonds) {
            bond.selected = false;
        }
        this.selectedAtoms.clear();
        this.selectedBonds.clear();
    }

    /**
     * Select atoms in rectangle
     */
    selectInRectangle(x1, y1, x2, y2, addToSelection = false) {
        if (!addToSelection) {
            this.clearSelection();
        }

        const minX = Math.min(x1, x2);
        const maxX = Math.max(x1, x2);
        const minY = Math.min(y1, y2);
        const maxY = Math.max(y1, y2);

        for (const atom of this.atoms) {
            if (atom.x >= minX && atom.x <= maxX &&
                atom.y >= minY && atom.y <= maxY) {
                this.selectAtom(atom, true);
            }
        }
    }

    /**
     * Delete selected atoms and bonds
     */
    deleteSelected() {
        // Delete selected bonds
        const bondsToDelete = Array.from(this.selectedBonds);
        for (const bond of bondsToDelete) {
            this.removeBond(bond);
        }

        // Delete selected atoms
        const atomsToDelete = Array.from(this.selectedAtoms);
        for (const atom of atomsToDelete) {
            this.removeAtom(atom);
        }
    }

    /**
     * Move selected atoms
     */
    moveSelected(dx, dy) {
        for (const atom of this.selectedAtoms) {
            atom.translate(dx, dy);
        }
    }

    /**
     * Rotate selected atoms around center
     */
    rotateSelected(angle) {
        if (this.selectedAtoms.size === 0) return;

        // Calculate center of selection
        const center = this.getSelectionCenter();

        // Rotate each atom
        for (const atom of this.selectedAtoms) {
            atom.rotateAround(center.x, center.y, angle);
        }
    }

    /**
     * Get center of selection
     */
    getSelectionCenter() {
        if (this.selectedAtoms.size === 0) {
            return { x: 0, y: 0 };
        }

        let sumX = 0, sumY = 0;
        for (const atom of this.selectedAtoms) {
            sumX += atom.x;
            sumY += atom.y;
        }

        return {
            x: sumX / this.selectedAtoms.size,
            y: sumY / this.selectedAtoms.size
        };
    }

    /**
     * Get bounding box of molecule
     */
    getBoundingBox() {
        if (this.atoms.length === 0) {
            return { minX: 0, minY: 0, maxX: 0, maxY: 0, width: 0, height: 0 };
        }

        let minX = Infinity, minY = Infinity;
        let maxX = -Infinity, maxY = -Infinity;

        for (const atom of this.atoms) {
            minX = Math.min(minX, atom.x);
            minY = Math.min(minY, atom.y);
            maxX = Math.max(maxX, atom.x);
            maxY = Math.max(maxY, atom.y);
        }

        return {
            minX, minY, maxX, maxY,
            width: maxX - minX,
            height: maxY - minY
        };
    }

    /**
     * Calculate molecular formula
     */
    getMolecularFormula() {
        const elementCounts = {};

        for (const atom of this.atoms) {
            // Count the atom itself
            elementCounts[atom.element] = (elementCounts[atom.element] || 0) + 1;

            // Count implicit hydrogens
            if (atom.implicitHydrogens > 0) {
                elementCounts['H'] = (elementCounts['H'] || 0) + atom.implicitHydrogens;
            }

            // Count explicit hydrogens
            if (atom.explicitHydrogens > 0) {
                elementCounts['H'] = (elementCounts['H'] || 0) + atom.explicitHydrogens;
            }
        }

        // Format as Hill notation (C, H, then alphabetical)
        let formula = '';
        const sortedElements = Object.keys(elementCounts).sort((a, b) => {
            if (a === 'C') return -1;
            if (b === 'C') return 1;
            if (a === 'H') return b === 'C' ? 1 : -1;
            if (b === 'H') return a === 'C' ? -1 : 1;
            return a.localeCompare(b);
        });

        for (const element of sortedElements) {
            const count = elementCounts[element];
            formula += element;
            if (count > 1) {
                formula += count;
            }
        }

        return formula || '-';
    }

    /**
     * Calculate molecular weight
     */
    getMolecularWeight() {
        let weight = 0;

        for (const atom of this.atoms) {
            // Add atom weight
            weight += atom.getMass();

            // Add implicit hydrogen weights
            if (atom.implicitHydrogens > 0) {
                weight += atom.implicitHydrogens * 1.008;
            }

            // Add explicit hydrogen weights
            if (atom.explicitHydrogens > 0) {
                weight += atom.explicitHydrogens * 1.008;
            }
        }

        return weight.toFixed(3);
    }

    /**
     * Detect rings using DFS
     */
    detectRings() {
        const rings = [];
        const visited = new Set();

        const dfs = (atom, path, parent) => {
            if (visited.has(atom)) {
                // Found a cycle
                const cycleStart = path.indexOf(atom);
                if (cycleStart >= 0) {
                    const ring = path.slice(cycleStart);
                    if (ring.length >= 3) {
                        rings.push(ring);
                    }
                }
                return;
            }

            visited.add(atom);
            path.push(atom);

            for (const neighbor of atom.getNeighbors()) {
                if (neighbor !== parent) {
                    dfs(neighbor, [...path], atom);
                }
            }
        };

        for (const atom of this.atoms) {
            if (!visited.has(atom)) {
                dfs(atom, [], null);
            }
        }

        return rings;
    }

    /**
     * Check if bond is in a ring
     */
    isInRing(bond) {
        const rings = this.detectRings();
        for (const ring of rings) {
            const index1 = ring.indexOf(bond.atom1);
            const index2 = ring.indexOf(bond.atom2);
            if (index1 >= 0 && index2 >= 0 && Math.abs(index1 - index2) === 1) {
                return true;
            }
        }
        return false;
    }

    /**
     * Clear the entire molecule
     */
    clear() {
        // Clear all bonds first
        for (const bond of this.bonds) {
            bond.destroy();
        }

        this.atoms = [];
        this.bonds = [];
        this.selectedAtoms.clear();
        this.selectedBonds.clear();
    }

    /**
     * Clone the entire molecule
     */
    clone() {
        const newMolecule = new Molecule();
        const atomMap = new Map();

        // Clone atoms
        for (const atom of this.atoms) {
            const newAtom = atom.clone();
            atomMap.set(atom, newAtom);
            newMolecule.addAtom(newAtom);
        }

        // Clone bonds
        for (const bond of this.bonds) {
            const newAtom1 = atomMap.get(bond.atom1);
            const newAtom2 = atomMap.get(bond.atom2);
            if (newAtom1 && newAtom2) {
                const newBond = new Bond(newAtom1, newAtom2, bond.type);
                newBond.stereo = bond.stereo;
                newMolecule.addBond(newBond);
            }
        }

        return newMolecule;
    }

    /**
     * Convert to JSON
     */
    toJSON() {
        return {
            atoms: this.atoms.map(atom => atom.toJSON()),
            bonds: this.bonds.map(bond => bond.toJSON())
        };
    }

    /**
     * Load from JSON
     */
    static fromJSON(json) {
        const molecule = new Molecule();
        const atomMap = {};

        // Create atoms
        for (const atomData of json.atoms || []) {
            const atom = Atom.fromJSON(atomData);
            atomMap[atomData.id] = atom;
            molecule.addAtom(atom);
        }

        // Create bonds
        for (const bondData of json.bonds || []) {
            const bond = Bond.fromJSON(bondData, atomMap);
            if (bond) {
                molecule.addBond(bond);
            }
        }

        return molecule;
    }
}
