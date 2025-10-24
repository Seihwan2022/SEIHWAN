/**
 * Atom Class
 * Represents an atom in a chemical structure
 */
class Atom {
    static nextId = 0;

    // Atomic properties database
    static ELEMENTS = {
        'H': { atomicNumber: 1, mass: 1.008, valence: 1, color: '#FFFFFF', radius: 0.31 },
        'C': { atomicNumber: 6, mass: 12.011, valence: 4, color: '#909090', radius: 0.76 },
        'N': { atomicNumber: 7, mass: 14.007, valence: 3, color: '#3050F8', radius: 0.71 },
        'O': { atomicNumber: 8, mass: 15.999, valence: 2, color: '#FF0D0D', radius: 0.66 },
        'F': { atomicNumber: 9, mass: 18.998, valence: 1, color: '#90E050', radius: 0.57 },
        'P': { atomicNumber: 15, mass: 30.974, valence: 5, color: '#FF8000', radius: 1.07 },
        'S': { atomicNumber: 16, mass: 32.065, valence: 6, color: '#FFFF30', radius: 1.05 },
        'Cl': { atomicNumber: 17, mass: 35.453, valence: 1, color: '#1FF01F', radius: 1.02 },
        'Br': { atomicNumber: 35, mass: 79.904, valence: 1, color: '#A62929', radius: 1.20 },
        'I': { atomicNumber: 53, mass: 126.904, valence: 1, color: '#940094', radius: 1.39 },
        'B': { atomicNumber: 5, mass: 10.811, valence: 3, color: '#FFB5B5', radius: 0.84 },
        'Si': { atomicNumber: 14, mass: 28.085, valence: 4, color: '#F0C8A0', radius: 1.11 },
        'Se': { atomicNumber: 34, mass: 78.971, valence: 6, color: '#FFA100', radius: 1.20 },
        'Li': { atomicNumber: 3, mass: 6.941, valence: 1, color: '#CC80FF', radius: 1.52 },
        'Na': { atomicNumber: 11, mass: 22.990, valence: 1, color: '#AB5CF2', radius: 1.86 },
        'K': { atomicNumber: 19, mass: 39.098, valence: 1, color: '#8F40D4', radius: 2.27 },
        'Mg': { atomicNumber: 12, mass: 24.305, valence: 2, color: '#8AFF00', radius: 1.73 },
        'Ca': { atomicNumber: 20, mass: 40.078, valence: 2, color: '#3DFF00', radius: 2.31 },
        'Fe': { atomicNumber: 26, mass: 55.845, valence: 3, color: '#E06633', radius: 1.52 },
        'Zn': { atomicNumber: 30, mass: 65.38, valence: 2, color: '#7D80B0', radius: 1.42 }
    };

    constructor(element = 'C', x = 0, y = 0) {
        this.id = Atom.nextId++;
        this.element = element;
        this.x = x;
        this.y = y;
        this.charge = 0;
        this.isotope = null;
        this.radical = null; // 'singlet', 'doublet', 'triplet'
        this.implicitHydrogens = 0;
        this.explicitHydrogens = 0;
        this.bonds = []; // Array of Bond objects
        this.selected = false;
        this.hovered = false;

        // Calculate implicit hydrogens
        this.updateImplicitHydrogens();
    }

    /**
     * Get element properties
     */
    getElementData() {
        return Atom.ELEMENTS[this.element] || Atom.ELEMENTS['C'];
    }

    /**
     * Get atomic mass
     */
    getMass() {
        if (this.isotope) {
            return this.isotope;
        }
        return this.getElementData().mass;
    }

    /**
     * Get color for rendering
     */
    getColor() {
        return this.getElementData().color;
    }

    /**
     * Get covalent radius
     */
    getRadius() {
        return this.getElementData().radius;
    }

    /**
     * Get valence electrons
     */
    getValence() {
        return this.getElementData().valence;
    }

    /**
     * Calculate implicit hydrogens based on bonds and valence
     */
    updateImplicitHydrogens() {
        if (this.element === 'H') {
            this.implicitHydrogens = 0;
            return;
        }

        const valence = this.getValence();
        let bondOrder = 0;

        for (const bond of this.bonds) {
            if (bond.type === 'single') bondOrder += 1;
            else if (bond.type === 'double') bondOrder += 2;
            else if (bond.type === 'triple') bondOrder += 3;
            else if (bond.type === 'aromatic') bondOrder += 1.5;
        }

        // Account for charge
        let targetValence = valence - this.charge;

        // Calculate implicit hydrogens
        this.implicitHydrogens = Math.max(0, targetValence - bondOrder - this.explicitHydrogens);
    }

    /**
     * Add a bond to this atom
     */
    addBond(bond) {
        if (!this.bonds.includes(bond)) {
            this.bonds.push(bond);
            this.updateImplicitHydrogens();
        }
    }

    /**
     * Remove a bond from this atom
     */
    removeBond(bond) {
        const index = this.bonds.indexOf(bond);
        if (index > -1) {
            this.bonds.splice(index, 1);
            this.updateImplicitHydrogens();
        }
    }

    /**
     * Get all neighboring atoms
     */
    getNeighbors() {
        return this.bonds.map(bond => bond.getOtherAtom(this)).filter(atom => atom !== null);
    }

    /**
     * Get bond to another atom
     */
    getBondTo(otherAtom) {
        return this.bonds.find(bond =>
            bond.atom1 === otherAtom || bond.atom2 === otherAtom
        );
    }

    /**
     * Check if atom is connected to another atom
     */
    isConnectedTo(otherAtom) {
        return this.bonds.some(bond =>
            bond.atom1 === otherAtom || bond.atom2 === otherAtom
        );
    }

    /**
     * Calculate distance to another atom
     */
    distanceTo(otherAtom) {
        const dx = this.x - otherAtom.x;
        const dy = this.y - otherAtom.y;
        return Math.sqrt(dx * dx + dy * dy);
    }

    /**
     * Calculate distance to a point
     */
    distanceToPoint(x, y) {
        const dx = this.x - x;
        const dy = this.y - y;
        return Math.sqrt(dx * dx + dy * dy);
    }

    /**
     * Move atom to new position
     */
    moveTo(x, y) {
        this.x = x;
        this.y = y;
    }

    /**
     * Translate atom by offset
     */
    translate(dx, dy) {
        this.x += dx;
        this.y += dy;
    }

    /**
     * Rotate atom around a point
     */
    rotateAround(centerX, centerY, angle) {
        const cos = Math.cos(angle);
        const sin = Math.sin(angle);
        const dx = this.x - centerX;
        const dy = this.y - centerY;

        this.x = centerX + dx * cos - dy * sin;
        this.y = centerY + dx * sin + dy * cos;
    }

    /**
     * Clone this atom
     */
    clone() {
        const newAtom = new Atom(this.element, this.x, this.y);
        newAtom.charge = this.charge;
        newAtom.isotope = this.isotope;
        newAtom.radical = this.radical;
        newAtom.explicitHydrogens = this.explicitHydrogens;
        return newAtom;
    }

    /**
     * Convert to string representation
     */
    toString() {
        let str = this.element;
        if (this.charge > 0) str += `+${this.charge}`;
        else if (this.charge < 0) str += `${this.charge}`;
        if (this.isotope) str = `${this.isotope}${str}`;
        return str;
    }

    /**
     * Convert to JSON
     */
    toJSON() {
        return {
            id: this.id,
            element: this.element,
            x: this.x,
            y: this.y,
            charge: this.charge,
            isotope: this.isotope,
            radical: this.radical,
            implicitHydrogens: this.implicitHydrogens,
            explicitHydrogens: this.explicitHydrogens
        };
    }

    /**
     * Create atom from JSON
     */
    static fromJSON(json) {
        const atom = new Atom(json.element, json.x, json.y);
        atom.id = json.id;
        atom.charge = json.charge || 0;
        atom.isotope = json.isotope || null;
        atom.radical = json.radical || null;
        atom.explicitHydrogens = json.explicitHydrogens || 0;
        atom.updateImplicitHydrogens();
        return atom;
    }
}
