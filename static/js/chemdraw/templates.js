/**
 * Templates for common chemical structures
 */
class Templates {
    /**
     * Generate a ring structure
     */
    static generateRing(size, centerX, centerY, radius = 40, aromatic = false) {
        const atoms = [];
        const bonds = [];
        const angleStep = (2 * Math.PI) / size;
        const startAngle = -Math.PI / 2; // Start at top

        // Create atoms
        for (let i = 0; i < size; i++) {
            const angle = startAngle + i * angleStep;
            const x = centerX + radius * Math.cos(angle);
            const y = centerY + radius * Math.sin(angle);
            const atom = new Atom('C', x, y);
            atoms.push(atom);
        }

        // Create bonds
        for (let i = 0; i < size; i++) {
            const nextIndex = (i + 1) % size;
            const bondType = aromatic ? 'aromatic' : 'single';
            const bond = new Bond(atoms[i], atoms[nextIndex], bondType);
            bonds.push(bond);
        }

        return { atoms, bonds };
    }

    /**
     * Generate cyclopropane (3-membered ring)
     */
    static generateCyclopropane(centerX, centerY) {
        return Templates.generateRing(3, centerX, centerY, 30);
    }

    /**
     * Generate cyclobutane (4-membered ring)
     */
    static generateCyclobutane(centerX, centerY) {
        return Templates.generateRing(4, centerX, centerY, 35);
    }

    /**
     * Generate cyclopentane (5-membered ring)
     */
    static generateCyclopentane(centerX, centerY) {
        return Templates.generateRing(5, centerX, centerY, 40);
    }

    /**
     * Generate cyclohexane (6-membered ring)
     */
    static generateCyclohexane(centerX, centerY) {
        return Templates.generateRing(6, centerX, centerY, 40);
    }

    /**
     * Generate benzene (aromatic 6-membered ring)
     */
    static generateBenzene(centerX, centerY) {
        const structure = Templates.generateRing(6, centerX, centerY, 40, false);

        // Make alternating double bonds
        for (let i = 0; i < structure.bonds.length; i += 2) {
            structure.bonds[i].setType('double');
        }

        return structure;
    }

    /**
     * Generate cycloheptane (7-membered ring)
     */
    static generateCycloheptane(centerX, centerY) {
        return Templates.generateRing(7, centerX, centerY, 45);
    }

    /**
     * Generate cyclooctane (8-membered ring)
     */
    static generateCyclooctane(centerX, centerY) {
        return Templates.generateRing(8, centerX, centerY, 50);
    }

    /**
     * Generate naphthalene (fused benzene rings)
     */
    static generateNaphthalene(centerX, centerY) {
        const atoms = [];
        const bonds = [];
        const bondLength = 40;

        // Create 10 carbon atoms
        const positions = [
            [0, 0], [bondLength, 0], [1.5 * bondLength, bondLength * 0.866],
            [bondLength, 2 * bondLength * 0.866], [0, 2 * bondLength * 0.866],
            [-0.5 * bondLength, bondLength * 0.866], [-0.5 * bondLength, bondLength * 0.866],
            [0, 0], [bondLength, 0], [1.5 * bondLength, bondLength * 0.866]
        ];

        // Simplified naphthalene structure
        // Top ring
        for (let i = 0; i < 6; i++) {
            const angle = -Math.PI / 2 + (i * 2 * Math.PI) / 6;
            const x = centerX + bondLength * Math.cos(angle);
            const y = centerY + bondLength * Math.sin(angle) - bondLength / 2;
            atoms.push(new Atom('C', x, y));
        }

        // Bottom ring (shares two atoms with top ring)
        for (let i = 0; i < 4; i++) {
            const angle = Math.PI / 2 + (i * 2 * Math.PI) / 6;
            const x = centerX + bondLength * Math.cos(angle);
            const y = centerY + bondLength * Math.sin(angle) + bondLength / 2;
            atoms.push(new Atom('C', x, y));
        }

        // Create bonds for top ring
        for (let i = 0; i < 6; i++) {
            const nextIndex = (i + 1) % 6;
            const bondType = i % 2 === 0 ? 'double' : 'single';
            bonds.push(new Bond(atoms[i], atoms[nextIndex], bondType));
        }

        // Create bonds for bottom ring
        bonds.push(new Bond(atoms[1], atoms[6], 'single'));
        bonds.push(new Bond(atoms[6], atoms[7], 'double'));
        bonds.push(new Bond(atoms[7], atoms[8], 'single'));
        bonds.push(new Bond(atoms[8], atoms[9], 'double'));
        bonds.push(new Bond(atoms[9], atoms[4], 'single'));

        return { atoms, bonds };
    }

    /**
     * Generate carboxyl group (-COOH)
     */
    static generateCarboxyl(startAtom, angle = 0) {
        const atoms = [];
        const bonds = [];
        const bondLength = 40;

        const x1 = startAtom.x + bondLength * Math.cos(angle);
        const y1 = startAtom.y + bondLength * Math.sin(angle);
        const carbon = new Atom('C', x1, y1);
        atoms.push(carbon);

        // Double bonded oxygen
        const x2 = x1 + bondLength * Math.cos(angle + Math.PI / 3);
        const y2 = y1 + bondLength * Math.sin(angle + Math.PI / 3);
        const oxygen1 = new Atom('O', x2, y2);
        atoms.push(oxygen1);

        // Single bonded oxygen (hydroxyl)
        const x3 = x1 + bondLength * Math.cos(angle - Math.PI / 3);
        const y3 = y1 + bondLength * Math.sin(angle - Math.PI / 3);
        const oxygen2 = new Atom('O', x3, y3);
        atoms.push(oxygen2);

        bonds.push(new Bond(startAtom, carbon, 'single'));
        bonds.push(new Bond(carbon, oxygen1, 'double'));
        bonds.push(new Bond(carbon, oxygen2, 'single'));

        return { atoms, bonds };
    }

    /**
     * Generate amino group (-NH2)
     */
    static generateAmino(startAtom, angle = 0) {
        const atoms = [];
        const bonds = [];
        const bondLength = 40;

        const x1 = startAtom.x + bondLength * Math.cos(angle);
        const y1 = startAtom.y + bondLength * Math.sin(angle);
        const nitrogen = new Atom('N', x1, y1);
        atoms.push(nitrogen);

        bonds.push(new Bond(startAtom, nitrogen, 'single'));

        return { atoms, bonds };
    }

    /**
     * Generate hydroxyl group (-OH)
     */
    static generateHydroxyl(startAtom, angle = 0) {
        const atoms = [];
        const bonds = [];
        const bondLength = 40;

        const x1 = startAtom.x + bondLength * Math.cos(angle);
        const y1 = startAtom.y + bondLength * Math.sin(angle);
        const oxygen = new Atom('O', x1, y1);
        atoms.push(oxygen);

        bonds.push(new Bond(startAtom, oxygen, 'single'));

        return { atoms, bonds };
    }

    /**
     * Generate methyl group (-CH3)
     */
    static generateMethyl(startAtom, angle = 0) {
        const atoms = [];
        const bonds = [];
        const bondLength = 40;

        const x1 = startAtom.x + bondLength * Math.cos(angle);
        const y1 = startAtom.y + bondLength * Math.sin(angle);
        const carbon = new Atom('C', x1, y1);
        atoms.push(carbon);

        bonds.push(new Bond(startAtom, carbon, 'single'));

        return { atoms, bonds };
    }

    /**
     * Generate phenyl group (-Ph)
     */
    static generatePhenyl(startAtom, angle = 0) {
        const atoms = [];
        const bonds = [];
        const bondLength = 40;

        // Connection point
        const x1 = startAtom.x + bondLength * Math.cos(angle);
        const y1 = startAtom.y + bondLength * Math.sin(angle);
        const carbon1 = new Atom('C', x1, y1);
        atoms.push(carbon1);
        bonds.push(new Bond(startAtom, carbon1, 'single'));

        // Generate benzene ring
        const ring = Templates.generateBenzene(
            x1 + bondLength * Math.cos(angle),
            y1 + bondLength * Math.sin(angle)
        );

        // Connect first ring atom to carbon1
        bonds.push(new Bond(carbon1, ring.atoms[0], 'single'));

        return {
            atoms: [...atoms, ...ring.atoms],
            bonds: [...bonds, ...ring.bonds]
        };
    }

    /**
     * Generate nitro group (-NO2)
     */
    static generateNitro(startAtom, angle = 0) {
        const atoms = [];
        const bonds = [];
        const bondLength = 40;

        const x1 = startAtom.x + bondLength * Math.cos(angle);
        const y1 = startAtom.y + bondLength * Math.sin(angle);
        const nitrogen = new Atom('N', x1, y1);
        nitrogen.charge = 1;
        atoms.push(nitrogen);

        // First oxygen (double bond)
        const x2 = x1 + bondLength * Math.cos(angle + Math.PI / 4);
        const y2 = y1 + bondLength * Math.sin(angle + Math.PI / 4);
        const oxygen1 = new Atom('O', x2, y2);
        atoms.push(oxygen1);

        // Second oxygen (single bond with negative charge)
        const x3 = x1 + bondLength * Math.cos(angle - Math.PI / 4);
        const y3 = y1 + bondLength * Math.sin(angle - Math.PI / 4);
        const oxygen2 = new Atom('O', x3, y3);
        oxygen2.charge = -1;
        atoms.push(oxygen2);

        bonds.push(new Bond(startAtom, nitrogen, 'single'));
        bonds.push(new Bond(nitrogen, oxygen1, 'double'));
        bonds.push(new Bond(nitrogen, oxygen2, 'single'));

        return { atoms, bonds };
    }

    /**
     * Generate carbonyl group (C=O)
     */
    static generateCarbonyl(startAtom, angle = 0) {
        const atoms = [];
        const bonds = [];
        const bondLength = 40;

        const x1 = startAtom.x + bondLength * Math.cos(angle);
        const y1 = startAtom.y + bondLength * Math.sin(angle);
        const carbon = new Atom('C', x1, y1);
        atoms.push(carbon);

        const x2 = x1 + bondLength * Math.cos(angle);
        const y2 = y1 + bondLength * Math.sin(angle);
        const oxygen = new Atom('O', x2, y2);
        atoms.push(oxygen);

        bonds.push(new Bond(startAtom, carbon, 'single'));
        bonds.push(new Bond(carbon, oxygen, 'double'));

        return { atoms, bonds };
    }

    /**
     * Get template by name
     */
    static getTemplate(name, x, y, startAtom = null) {
        switch (name) {
            case 'ring-3':
                return Templates.generateCyclopropane(x, y);
            case 'ring-4':
                return Templates.generateCyclobutane(x, y);
            case 'ring-5':
                return Templates.generateCyclopentane(x, y);
            case 'ring-6':
                return Templates.generateCyclohexane(x, y);
            case 'ring-benzene':
                return Templates.generateBenzene(x, y);
            case 'ring-7':
                return Templates.generateCycloheptane(x, y);
            case 'ring-8':
                return Templates.generateCyclooctane(x, y);
            case 'template-carboxyl':
                return startAtom ? Templates.generateCarboxyl(startAtom) : null;
            case 'template-amino':
                return startAtom ? Templates.generateAmino(startAtom) : null;
            case 'template-hydroxyl':
                return startAtom ? Templates.generateHydroxyl(startAtom) : null;
            case 'template-methyl':
                return startAtom ? Templates.generateMethyl(startAtom) : null;
            case 'template-phenyl':
                return startAtom ? Templates.generatePhenyl(startAtom) : null;
            case 'template-nitro':
                return startAtom ? Templates.generateNitro(startAtom) : null;
            default:
                return null;
        }
    }
}
