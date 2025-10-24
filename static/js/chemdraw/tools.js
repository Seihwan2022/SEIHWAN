/**
 * Drawing tools for the chemical structure editor
 */
class Tools {
    static BOND_LENGTH = 40; // Default bond length in pixels
    static BOND_ANGLE = 30 * Math.PI / 180; // 30 degrees in radians

    /**
     * Calculate position for new atom based on existing atom and angle
     */
    static calculateNewAtomPosition(fromAtom, angle = null, length = Tools.BOND_LENGTH) {
        if (angle === null) {
            // Calculate default angle based on existing bonds
            angle = Tools.getDefaultBondAngle(fromAtom);
        }

        return {
            x: fromAtom.x + length * Math.cos(angle),
            y: fromAtom.y + length * Math.sin(angle)
        };
    }

    /**
     * Get default bond angle for new bond from atom
     */
    static getDefaultBondAngle(atom) {
        const neighbors = atom.getNeighbors();

        if (neighbors.length === 0) {
            // No neighbors, default to right (0 degrees)
            return 0;
        }

        if (neighbors.length === 1) {
            // One neighbor, add bond at standard angle
            const existingAngle = Math.atan2(
                neighbors[0].y - atom.y,
                neighbors[0].x - atom.x
            );

            // Add 120 degrees (tetrahedral angle approximation)
            return existingAngle + (2 * Math.PI / 3);
        }

        // Multiple neighbors, find largest gap
        const angles = neighbors.map(neighbor =>
            Math.atan2(neighbor.y - atom.y, neighbor.x - atom.x)
        ).sort((a, b) => a - b);

        // Find largest gap between angles
        let maxGap = 0;
        let maxGapAngle = 0;

        for (let i = 0; i < angles.length; i++) {
            const nextIndex = (i + 1) % angles.length;
            let gap = angles[nextIndex] - angles[i];

            if (gap < 0) gap += 2 * Math.PI;

            if (gap > maxGap) {
                maxGap = gap;
                maxGapAngle = angles[i] + gap / 2;
            }
        }

        return maxGapAngle;
    }

    /**
     * Snap angle to nearest standard angle (30 degree increments)
     */
    static snapAngle(angle) {
        const snapIncrement = Math.PI / 6; // 30 degrees
        return Math.round(angle / snapIncrement) * snapIncrement;
    }

    /**
     * Snap point to grid
     */
    static snapToGrid(x, y, gridSize = 10) {
        return {
            x: Math.round(x / gridSize) * gridSize,
            y: Math.round(y / gridSize) * gridSize
        };
    }

    /**
     * Find nearest atom to point
     */
    static findNearestAtom(molecule, x, y, maxDistance = 20) {
        let nearestAtom = null;
        let minDistance = maxDistance;

        for (const atom of molecule.atoms) {
            const distance = atom.distanceToPoint(x, y);
            if (distance < minDistance) {
                minDistance = distance;
                nearestAtom = atom;
            }
        }

        return nearestAtom;
    }

    /**
     * Calculate angle between two points
     */
    static angleBetweenPoints(x1, y1, x2, y2) {
        return Math.atan2(y2 - y1, x2 - x1);
    }

    /**
     * Calculate distance between two points
     */
    static distanceBetweenPoints(x1, y1, x2, y2) {
        const dx = x2 - x1;
        const dy = y2 - y1;
        return Math.sqrt(dx * dx + dy * dy);
    }

    /**
     * Check if point is near line segment
     */
    static isPointNearLine(px, py, x1, y1, x2, y2, threshold = 5) {
        const A = px - x1;
        const B = py - y1;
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

        const dx = px - xx;
        const dy = py - yy;
        return Math.sqrt(dx * dx + dy * dy) <= threshold;
    }

    /**
     * Get perpendicular offset for double bond rendering
     */
    static getPerpendicularOffset(x1, y1, x2, y2, distance) {
        const angle = Math.atan2(y2 - y1, x2 - x1);
        return {
            dx: -Math.sin(angle) * distance,
            dy: Math.cos(angle) * distance
        };
    }

    /**
     * Calculate center point
     */
    static getCenterPoint(points) {
        if (points.length === 0) return { x: 0, y: 0 };

        let sumX = 0, sumY = 0;
        for (const point of points) {
            sumX += point.x;
            sumY += point.y;
        }

        return {
            x: sumX / points.length,
            y: sumY / points.length
        };
    }

    /**
     * Rotate point around center
     */
    static rotatePoint(x, y, centerX, centerY, angle) {
        const cos = Math.cos(angle);
        const sin = Math.sin(angle);
        const dx = x - centerX;
        const dy = y - centerY;

        return {
            x: centerX + dx * cos - dy * sin,
            y: centerY + dx * sin + dy * cos
        };
    }

    /**
     * Check if two atoms can be bonded (not too far apart)
     */
    static canBond(atom1, atom2, maxDistance = 150) {
        return atom1.distanceTo(atom2) <= maxDistance;
    }

    /**
     * Get optimal zoom level for molecule
     */
    static getOptimalZoom(molecule, canvasWidth, canvasHeight, padding = 50) {
        const bbox = molecule.getBoundingBox();

        if (bbox.width === 0 || bbox.height === 0) {
            return 1.0;
        }

        const scaleX = (canvasWidth - 2 * padding) / bbox.width;
        const scaleY = (canvasHeight - 2 * padding) / bbox.height;

        return Math.min(scaleX, scaleY, 2.0); // Max zoom of 2.0
    }

    /**
     * Center molecule in canvas
     */
    static centerMolecule(molecule, canvasWidth, canvasHeight) {
        const bbox = molecule.getBoundingBox();
        const centerX = canvasWidth / 2;
        const centerY = canvasHeight / 2;

        const moleculeCenterX = (bbox.minX + bbox.maxX) / 2;
        const moleculeCenterY = (bbox.minY + bbox.maxY) / 2;

        const dx = centerX - moleculeCenterX;
        const dy = centerY - moleculeCenterY;

        for (const atom of molecule.atoms) {
            atom.translate(dx, dy);
        }
    }

    /**
     * Clean up structure (simple force-directed layout)
     */
    static cleanUpStructure(molecule, iterations = 100) {
        const idealBondLength = Tools.BOND_LENGTH;
        const k_spring = 0.1; // Spring constant
        const k_repulsion = 1000; // Repulsion constant

        for (let iter = 0; iter < iterations; iter++) {
            const forces = new Map();

            // Initialize forces
            for (const atom of molecule.atoms) {
                forces.set(atom, { x: 0, y: 0 });
            }

            // Spring forces (bonds)
            for (const bond of molecule.bonds) {
                const atom1 = bond.atom1;
                const atom2 = bond.atom2;

                const dx = atom2.x - atom1.x;
                const dy = atom2.y - atom1.y;
                const distance = Math.sqrt(dx * dx + dy * dy);

                if (distance > 0) {
                    const displacement = distance - idealBondLength;
                    const force = k_spring * displacement;

                    const fx = (force * dx) / distance;
                    const fy = (force * dy) / distance;

                    const f1 = forces.get(atom1);
                    const f2 = forces.get(atom2);

                    f1.x += fx;
                    f1.y += fy;
                    f2.x -= fx;
                    f2.y -= fy;
                }
            }

            // Repulsion forces (all atom pairs)
            for (let i = 0; i < molecule.atoms.length; i++) {
                for (let j = i + 1; j < molecule.atoms.length; j++) {
                    const atom1 = molecule.atoms[i];
                    const atom2 = molecule.atoms[j];

                    const dx = atom2.x - atom1.x;
                    const dy = atom2.y - atom1.y;
                    const distanceSq = dx * dx + dy * dy;

                    if (distanceSq > 0 && distanceSq < idealBondLength * idealBondLength * 4) {
                        const force = k_repulsion / distanceSq;
                        const distance = Math.sqrt(distanceSq);

                        const fx = (force * dx) / distance;
                        const fy = (force * dy) / distance;

                        const f1 = forces.get(atom1);
                        const f2 = forces.get(atom2);

                        f1.x -= fx;
                        f1.y -= fy;
                        f2.x += fx;
                        f2.y += fy;
                    }
                }
            }

            // Apply forces with damping
            const damping = 0.5;
            for (const atom of molecule.atoms) {
                const force = forces.get(atom);
                atom.x += force.x * damping;
                atom.y += force.y * damping;
            }
        }
    }

    /**
     * Align bond angles to standard angles
     */
    static alignBondAngles(molecule) {
        for (const bond of molecule.bonds) {
            const angle = bond.getAngle();
            const snappedAngle = Tools.snapAngle(angle);

            if (Math.abs(angle - snappedAngle) > 0.1) {
                const length = bond.getLength();
                bond.atom2.x = bond.atom1.x + length * Math.cos(snappedAngle);
                bond.atom2.y = bond.atom1.y + length * Math.sin(snappedAngle);
            }
        }
    }
}
