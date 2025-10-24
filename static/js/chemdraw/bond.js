/**
 * Bond Class
 * Represents a bond between two atoms in a chemical structure
 */
class Bond {
    static nextId = 0;

    // Bond types
    static TYPE = {
        SINGLE: 'single',
        DOUBLE: 'double',
        TRIPLE: 'triple',
        AROMATIC: 'aromatic',
        SINGLE_UP: 'wedge',      // Wedge bond (stereochemistry up)
        SINGLE_DOWN: 'hash',     // Hash bond (stereochemistry down)
        EITHER: 'either'         // Either stereochemistry
    };

    constructor(atom1, atom2, type = 'single') {
        this.id = Bond.nextId++;
        this.atom1 = atom1;
        this.atom2 = atom2;
        this.type = type;
        this.stereo = 'none'; // 'none', 'wedge', 'hash', 'either'
        this.selected = false;
        this.hovered = false;

        // Add this bond to both atoms
        if (atom1) atom1.addBond(this);
        if (atom2) atom2.addBond(this);
    }

    /**
     * Get the other atom in this bond
     */
    getOtherAtom(atom) {
        if (this.atom1 === atom) return this.atom2;
        if (this.atom2 === atom) return this.atom1;
        return null;
    }

    /**
     * Check if bond contains an atom
     */
    containsAtom(atom) {
        return this.atom1 === atom || this.atom2 === atom;
    }

    /**
     * Get bond length
     */
    getLength() {
        if (!this.atom1 || !this.atom2) return 0;
        return this.atom1.distanceTo(this.atom2);
    }

    /**
     * Get bond angle (in radians)
     */
    getAngle() {
        if (!this.atom1 || !this.atom2) return 0;
        return Math.atan2(
            this.atom2.y - this.atom1.y,
            this.atom2.x - this.atom1.x
        );
    }

    /**
     * Get bond midpoint
     */
    getMidpoint() {
        if (!this.atom1 || !this.atom2) return { x: 0, y: 0 };
        return {
            x: (this.atom1.x + this.atom2.x) / 2,
            y: (this.atom1.y + this.atom2.y) / 2
        };
    }

    /**
     * Get bond order (1, 2, 3, or 1.5 for aromatic)
     */
    getOrder() {
        switch (this.type) {
            case 'single':
            case 'wedge':
            case 'hash':
            case 'either':
                return 1;
            case 'double':
                return 2;
            case 'triple':
                return 3;
            case 'aromatic':
                return 1.5;
            default:
                return 1;
        }
    }

    /**
     * Set bond type
     */
    setType(type) {
        this.type = type;

        // Update implicit hydrogens for both atoms
        if (this.atom1) this.atom1.updateImplicitHydrogens();
        if (this.atom2) this.atom2.updateImplicitHydrogens();
    }

    /**
     * Set stereochemistry
     */
    setStereo(stereo) {
        this.stereo = stereo;

        // Update bond type based on stereo
        if (stereo === 'wedge' || stereo === 'hash' || stereo === 'either') {
            this.type = stereo;
        }
    }

    /**
     * Cycle bond type (for interactive editing)
     */
    cycleBondType() {
        const types = ['single', 'double', 'triple', 'aromatic'];
        let currentIndex = types.indexOf(this.type);
        if (currentIndex === -1) currentIndex = 0;

        const nextIndex = (currentIndex + 1) % types.length;
        this.setType(types[nextIndex]);
    }

    /**
     * Check if bond is at a point (for hit detection)
     */
    containsPoint(x, y, threshold = 5) {
        if (!this.atom1 || !this.atom2) return false;

        // Calculate distance from point to line segment
        const x1 = this.atom1.x;
        const y1 = this.atom1.y;
        const x2 = this.atom2.x;
        const y2 = this.atom2.y;

        const A = x - x1;
        const B = y - y1;
        const C = x2 - x1;
        const D = y2 - y1;

        const dot = A * C + B * D;
        const lenSq = C * C + D * D;
        let param = -1;

        if (lenSq !== 0) {
            param = dot / lenSq;
        }

        let xx, yy;

        if (param < 0) {
            xx = x1;
            yy = y1;
        } else if (param > 1) {
            xx = x2;
            yy = y2;
        } else {
            xx = x1 + param * C;
            yy = y1 + param * D;
        }

        const dx = x - xx;
        const dy = y - yy;
        const distance = Math.sqrt(dx * dx + dy * dy);

        return distance <= threshold;
    }

    /**
     * Get perpendicular offset for double bonds
     */
    getPerpendicularOffset(distance) {
        const angle = this.getAngle();
        return {
            dx: -Math.sin(angle) * distance,
            dy: Math.cos(angle) * distance
        };
    }

    /**
     * Check if this bond is part of a ring
     */
    isInRing(molecule) {
        if (!molecule) return false;
        return molecule.isInRing(this);
    }

    /**
     * Clone this bond (without atoms)
     */
    clone() {
        const newBond = new Bond(null, null, this.type);
        newBond.stereo = this.stereo;
        return newBond;
    }

    /**
     * Convert to string representation
     */
    toString() {
        let str = '';
        switch (this.type) {
            case 'single': str = '-'; break;
            case 'double': str = '='; break;
            case 'triple': str = '#'; break;
            case 'aromatic': str = ':'; break;
            case 'wedge': str = '/'; break;
            case 'hash': str = '\\'; break;
            default: str = '-';
        }
        return str;
    }

    /**
     * Convert to JSON
     */
    toJSON() {
        return {
            id: this.id,
            atom1Id: this.atom1 ? this.atom1.id : null,
            atom2Id: this.atom2 ? this.atom2.id : null,
            type: this.type,
            stereo: this.stereo
        };
    }

    /**
     * Create bond from JSON (atoms must be provided separately)
     */
    static fromJSON(json, atomMap) {
        const atom1 = atomMap[json.atom1Id];
        const atom2 = atomMap[json.atom2Id];

        if (!atom1 || !atom2) return null;

        const bond = new Bond(atom1, atom2, json.type);
        bond.id = json.id;
        bond.stereo = json.stereo || 'none';
        return bond;
    }

    /**
     * Destroy this bond (remove from atoms)
     */
    destroy() {
        if (this.atom1) {
            this.atom1.removeBond(this);
        }
        if (this.atom2) {
            this.atom2.removeBond(this);
        }
    }
}
