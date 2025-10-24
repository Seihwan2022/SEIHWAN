/**
 * MolViewer - High-performance Molecular 3D Viewer using Three.js
 * PyMOL-like features with modern web technologies
 */

import * as THREE from 'https://cdn.jsdelivr.net/npm/three@0.160.0/build/three.module.js';
import { OrbitControls } from 'https://cdn.jsdelivr.net/npm/three@0.160.0/examples/jsm/controls/OrbitControls.js';
import { TrackballControls } from 'https://cdn.jsdelivr.net/npm/three@0.160.0/examples/jsm/controls/TrackballControls.js';

class MolViewer {
    constructor(containerElement) {
        this.container = containerElement;
        this.scene = null;
        this.camera = null;
        this.renderer = null;
        this.controls = null;
        this.raycaster = new THREE.Raycaster();
        this.mouse = new THREE.Vector2();

        // Molecular data
        this.molecule = null;
        this.atoms = [];
        this.bonds = [];
        this.atomMeshes = [];
        this.bondMeshes = [];
        this.surfaceMeshes = [];
        this.labelSprites = [];
        this.measurementObjects = [];

        // Rendering options
        this.renderMode = 'cartoon'; // cartoon, stick, ball-and-stick, surface, ribbon, mesh, spacefill
        this.colorScheme = 'element'; // element, structure, residue, hydrophobic, charge, rainbow, chain
        this.showLabels = false;
        this.showHydrogens = false;
        this.quality = 'high'; // low, medium, high, ultra

        // Selection
        this.selectedAtoms = new Set();
        this.hoveredAtom = null;

        // Measurement tools
        this.measurementMode = null; // distance, angle, dihedral
        this.measurementPoints = [];

        // Animation
        this.isAnimating = false;
        this.animationId = null;
        this.rotationSpeed = 0.001;

        this.init();
    }

    init() {
        // Scene setup
        this.scene = new THREE.Scene();
        this.scene.background = new THREE.Color(0x1a1a1a);
        this.scene.fog = new THREE.Fog(0x1a1a1a, 100, 200);

        // Camera setup
        const width = this.container.clientWidth;
        const height = this.container.clientHeight;
        this.camera = new THREE.PerspectiveCamera(45, width / height, 0.1, 1000);
        this.camera.position.set(0, 0, 50);

        // Renderer setup
        this.renderer = new THREE.WebGLRenderer({
            antialias: true,
            alpha: true,
            preserveDrawingBuffer: true
        });
        this.renderer.setSize(width, height);
        this.renderer.setPixelRatio(window.devicePixelRatio);
        this.renderer.shadowMap.enabled = true;
        this.renderer.shadowMap.type = THREE.PCFSoftShadowMap;
        this.container.appendChild(this.renderer.domElement);

        // Controls setup
        this.controls = new OrbitControls(this.camera, this.renderer.domElement);
        this.controls.enableDamping = true;
        this.controls.dampingFactor = 0.05;
        this.controls.screenSpacePanning = false;
        this.controls.minDistance = 10;
        this.controls.maxDistance = 200;

        // Lights
        const ambientLight = new THREE.AmbientLight(0xffffff, 0.6);
        this.scene.add(ambientLight);

        const directionalLight1 = new THREE.DirectionalLight(0xffffff, 0.8);
        directionalLight1.position.set(50, 50, 50);
        directionalLight1.castShadow = true;
        this.scene.add(directionalLight1);

        const directionalLight2 = new THREE.DirectionalLight(0xffffff, 0.4);
        directionalLight2.position.set(-50, -50, -50);
        this.scene.add(directionalLight2);

        // Event listeners
        window.addEventListener('resize', () => this.onWindowResize());
        this.renderer.domElement.addEventListener('mousemove', (e) => this.onMouseMove(e));
        this.renderer.domElement.addEventListener('click', (e) => this.onClick(e));

        // Start animation loop
        this.animate();
    }

    animate() {
        this.animationId = requestAnimationFrame(() => this.animate());

        // Auto-rotation if enabled
        if (this.isAnimating) {
            this.scene.rotation.y += this.rotationSpeed;
        }

        this.controls.update();
        this.renderer.render(this.scene, this.camera);
    }

    onWindowResize() {
        const width = this.container.clientWidth;
        const height = this.container.clientHeight;

        this.camera.aspect = width / height;
        this.camera.updateProjectionMatrix();
        this.renderer.setSize(width, height);
    }

    onMouseMove(event) {
        const rect = this.renderer.domElement.getBoundingClientRect();
        this.mouse.x = ((event.clientX - rect.left) / rect.width) * 2 - 1;
        this.mouse.y = -((event.clientY - rect.top) / rect.height) * 2 + 1;

        // Raycasting for hover detection
        this.raycaster.setFromCamera(this.mouse, this.camera);
        const intersects = this.raycaster.intersectObjects(this.atomMeshes);

        if (intersects.length > 0) {
            const atom = intersects[0].object.userData.atom;
            if (this.hoveredAtom !== atom) {
                this.hoveredAtom = atom;
                this.showAtomTooltip(atom, event);
            }
        } else {
            this.hoveredAtom = null;
            this.hideAtomTooltip();
        }
    }

    onClick(event) {
        if (!this.molecule) return;

        this.raycaster.setFromCamera(this.mouse, this.camera);
        const intersects = this.raycaster.intersectObjects(this.atomMeshes);

        if (intersects.length > 0) {
            const atom = intersects[0].object.userData.atom;

            if (this.measurementMode) {
                this.addMeasurementPoint(atom);
            } else {
                this.toggleAtomSelection(atom);
            }
        }
    }

    loadMolecule(pdbContent) {
        this.clear();
        this.molecule = this.parsePDB(pdbContent);
        this.createMolecularRepresentation();
        this.centerMolecule();
        this.render();
    }

    parsePDB(pdbContent) {
        const atoms = [];
        const bonds = [];
        const lines = pdbContent.split('\n');

        for (const line of lines) {
            if (line.startsWith('ATOM') || line.startsWith('HETATM')) {
                const atom = {
                    serial: parseInt(line.substring(6, 11)),
                    name: line.substring(12, 16).trim(),
                    resname: line.substring(17, 20).trim(),
                    chain: line.substring(21, 22).trim(),
                    resnum: parseInt(line.substring(22, 26)),
                    x: parseFloat(line.substring(30, 38)),
                    y: parseFloat(line.substring(38, 46)),
                    z: parseFloat(line.substring(46, 54)),
                    occupancy: parseFloat(line.substring(54, 60)) || 1.0,
                    tempFactor: parseFloat(line.substring(60, 66)) || 0.0,
                    element: line.substring(76, 78).trim() || line.substring(12, 14).trim().charAt(0),
                    isHetatm: line.startsWith('HETATM')
                };
                atoms.push(atom);
            }
        }

        // Auto-detect bonds
        this.detectBonds(atoms, bonds);

        return { atoms, bonds };
    }

    detectBonds(atoms, bonds) {
        const covalentRadii = {
            'H': 0.31, 'C': 0.76, 'N': 0.71, 'O': 0.66, 'S': 1.05,
            'P': 1.07, 'F': 0.57, 'Cl': 1.02, 'Br': 1.20, 'I': 1.39
        };

        for (let i = 0; i < atoms.length; i++) {
            for (let j = i + 1; j < atoms.length; j++) {
                const a1 = atoms[i];
                const a2 = atoms[j];

                const dx = a1.x - a2.x;
                const dy = a1.y - a2.y;
                const dz = a1.z - a2.z;
                const dist = Math.sqrt(dx * dx + dy * dy + dz * dz);

                const r1 = covalentRadii[a1.element] || 0.7;
                const r2 = covalentRadii[a2.element] || 0.7;
                const maxBondLength = (r1 + r2) * 1.3;

                if (dist <= maxBondLength && dist > 0.4) {
                    bonds.push({ atom1: i, atom2: j, order: 1 });
                }
            }
        }
    }

    createMolecularRepresentation() {
        if (!this.molecule) return;

        // Clear previous representation
        this.clearMeshes();

        switch (this.renderMode) {
            case 'stick':
                this.createStickRepresentation();
                break;
            case 'ball-and-stick':
                this.createBallAndStickRepresentation();
                break;
            case 'spacefill':
                this.createSpacefillRepresentation();
                break;
            case 'cartoon':
                this.createCartoonRepresentation();
                break;
            case 'ribbon':
                this.createRibbonRepresentation();
                break;
            case 'surface':
                this.createSurfaceRepresentation();
                break;
            case 'mesh':
                this.createMeshRepresentation();
                break;
            default:
                this.createBallAndStickRepresentation();
        }

        if (this.showLabels) {
            this.createLabels();
        }
    }

    createBallAndStickRepresentation() {
        const atoms = this.molecule.atoms;
        const bonds = this.molecule.bonds;

        // Create atoms
        const atomGeometries = {};
        const qualitySphereDetail = { low: 8, medium: 16, high: 32, ultra: 64 }[this.quality];

        for (const atom of atoms) {
            if (!this.showHydrogens && atom.element === 'H') continue;

            const radius = this.getVDWRadius(atom.element) * 0.3;

            if (!atomGeometries[radius]) {
                atomGeometries[radius] = new THREE.SphereGeometry(radius, qualitySphereDetail, qualitySphereDetail);
            }

            const color = this.getAtomColor(atom);
            const material = new THREE.MeshPhongMaterial({
                color: color,
                shininess: 30,
                specular: 0x222222
            });

            const sphere = new THREE.Mesh(atomGeometries[radius], material);
            sphere.position.set(atom.x, atom.y, atom.z);
            sphere.userData.atom = atom;
            sphere.castShadow = true;
            sphere.receiveShadow = true;

            this.atomMeshes.push(sphere);
            this.scene.add(sphere);
        }

        // Create bonds
        for (const bond of bonds) {
            const atom1 = atoms[bond.atom1];
            const atom2 = atoms[bond.atom2];

            if (!this.showHydrogens && (atom1.element === 'H' || atom2.element === 'H')) continue;

            const start = new THREE.Vector3(atom1.x, atom1.y, atom1.z);
            const end = new THREE.Vector3(atom2.x, atom2.y, atom2.z);
            const mid = start.clone().lerp(end, 0.5);

            // Create two cylinders with different colors
            this.createBondCylinder(start, mid, this.getAtomColor(atom1), 0.15);
            this.createBondCylinder(mid, end, this.getAtomColor(atom2), 0.15);
        }
    }

    createStickRepresentation() {
        const atoms = this.molecule.atoms;
        const bonds = this.molecule.bonds;

        for (const bond of bonds) {
            const atom1 = atoms[bond.atom1];
            const atom2 = atoms[bond.atom2];

            if (!this.showHydrogens && (atom1.element === 'H' || atom2.element === 'H')) continue;

            const start = new THREE.Vector3(atom1.x, atom1.y, atom1.z);
            const end = new THREE.Vector3(atom2.x, atom2.y, atom2.z);
            const mid = start.clone().lerp(end, 0.5);

            this.createBondCylinder(start, mid, this.getAtomColor(atom1), 0.2);
            this.createBondCylinder(mid, end, this.getAtomColor(atom2), 0.2);
        }
    }

    createSpacefillRepresentation() {
        const atoms = this.molecule.atoms;
        const qualitySphereDetail = { low: 8, medium: 16, high: 32, ultra: 64 }[this.quality];

        for (const atom of atoms) {
            if (!this.showHydrogens && atom.element === 'H') continue;

            const radius = this.getVDWRadius(atom.element);
            const geometry = new THREE.SphereGeometry(radius, qualitySphereDetail, qualitySphereDetail);
            const color = this.getAtomColor(atom);
            const material = new THREE.MeshPhongMaterial({
                color: color,
                shininess: 30,
                specular: 0x222222
            });

            const sphere = new THREE.Mesh(geometry, material);
            sphere.position.set(atom.x, atom.y, atom.z);
            sphere.userData.atom = atom;
            sphere.castShadow = true;
            sphere.receiveShadow = true;

            this.atomMeshes.push(sphere);
            this.scene.add(sphere);
        }
    }

    createCartoonRepresentation() {
        // Simplified cartoon representation
        // In a real implementation, this would detect secondary structure and create ribbons/helices
        const atoms = this.molecule.atoms;
        const caAtoms = atoms.filter(a => a.name === 'CA' && !a.isHetatm);

        if (caAtoms.length < 2) {
            // Fallback to ball-and-stick for non-proteins
            this.createBallAndStickRepresentation();
            return;
        }

        // Create smooth spline through CA atoms
        const points = caAtoms.map(a => new THREE.Vector3(a.x, a.y, a.z));
        const curve = new THREE.CatmullRomCurve3(points);
        const tubeGeometry = new THREE.TubeGeometry(curve, points.length * 2, 1.0, 16, false);

        // Color by chain or secondary structure
        const colors = [];
        const color1 = new THREE.Color(0xff0000);
        const color2 = new THREE.Color(0x0000ff);

        for (let i = 0; i < tubeGeometry.attributes.position.count; i++) {
            const t = i / tubeGeometry.attributes.position.count;
            const color = color1.clone().lerp(color2, t);
            colors.push(color.r, color.g, color.b);
        }

        tubeGeometry.setAttribute('color', new THREE.Float32BufferAttribute(colors, 3));

        const material = new THREE.MeshPhongMaterial({
            vertexColors: true,
            shininess: 30,
            specular: 0x222222
        });

        const tube = new THREE.Mesh(tubeGeometry, material);
        tube.castShadow = true;
        tube.receiveShadow = true;
        this.scene.add(tube);
        this.atomMeshes.push(tube);

        // Add ligands and heteroatoms as balls
        const heteroAtoms = atoms.filter(a => a.isHetatm && a.resname !== 'HOH');
        for (const atom of heteroAtoms) {
            const radius = this.getVDWRadius(atom.element) * 0.4;
            const geometry = new THREE.SphereGeometry(radius, 16, 16);
            const color = this.getAtomColor(atom);
            const material = new THREE.MeshPhongMaterial({ color: color });

            const sphere = new THREE.Mesh(geometry, material);
            sphere.position.set(atom.x, atom.y, atom.z);
            sphere.userData.atom = atom;
            this.atomMeshes.push(sphere);
            this.scene.add(sphere);
        }
    }

    createRibbonRepresentation() {
        // Similar to cartoon but thinner
        const atoms = this.molecule.atoms;
        const caAtoms = atoms.filter(a => a.name === 'CA' && !a.isHetatm);

        if (caAtoms.length < 2) {
            this.createBallAndStickRepresentation();
            return;
        }

        const points = caAtoms.map(a => new THREE.Vector3(a.x, a.y, a.z));
        const curve = new THREE.CatmullRomCurve3(points);
        const tubeGeometry = new THREE.TubeGeometry(curve, points.length * 2, 0.3, 8, false);

        const material = new THREE.MeshPhongMaterial({
            color: 0x4488ff,
            shininess: 30,
            side: THREE.DoubleSide
        });

        const ribbon = new THREE.Mesh(tubeGeometry, material);
        this.scene.add(ribbon);
        this.atomMeshes.push(ribbon);
    }

    createSurfaceRepresentation() {
        // Placeholder for surface representation
        // In a real implementation, this would use the C++ surface calculator
        console.log('Surface representation would use C++ backend');
        this.createBallAndStickRepresentation();
    }

    createMeshRepresentation() {
        // Wireframe version of surface
        this.createBallAndStickRepresentation();
    }

    createBondCylinder(start, end, color, radius) {
        const direction = new THREE.Vector3().subVectors(end, start);
        const length = direction.length();
        const orientation = new THREE.Matrix4();
        orientation.lookAt(start, end, new THREE.Object3D().up);
        orientation.multiply(new THREE.Matrix4().makeRotationX(Math.PI / 2));

        const geometry = new THREE.CylinderGeometry(radius, radius, length, 8);
        const material = new THREE.MeshPhongMaterial({
            color: color,
            shininess: 20
        });

        const cylinder = new THREE.Mesh(geometry, material);
        cylinder.applyMatrix4(orientation);
        cylinder.position.copy(start.clone().lerp(end, 0.5));
        cylinder.castShadow = true;
        cylinder.receiveShadow = true;

        this.bondMeshes.push(cylinder);
        this.scene.add(cylinder);
    }

    getAtomColor(atom) {
        switch (this.colorScheme) {
            case 'element':
                return this.getElementColor(atom.element);
            case 'chain':
                return this.getChainColor(atom.chain);
            case 'residue':
                return this.getResidueColor(atom.resname);
            case 'rainbow':
                return this.getRainbowColor(atom.resnum);
            case 'hydrophobic':
                return this.getHydrophobicColor(atom.resname);
            case 'charge':
                return this.getChargeColor(atom.resname);
            case 'structure':
                return this.getStructureColor(atom);
            default:
                return this.getElementColor(atom.element);
        }
    }

    getElementColor(element) {
        const colors = {
            'H': 0xFFFFFF, 'C': 0x909090, 'N': 0x3050F8, 'O': 0xFF0D0D,
            'S': 0xFFFF30, 'P': 0xFF8000, 'F': 0x90E050, 'Cl': 0x1FF01F,
            'Br': 0xA62929, 'I': 0x940094, 'Fe': 0xE06633, 'Ca': 0x3DFF00
        };
        return colors[element] || 0xFF1493;
    }

    getChainColor(chain) {
        const chainColors = {
            'A': 0xFF0000, 'B': 0x00FF00, 'C': 0x0000FF, 'D': 0xFFFF00,
            'E': 0xFF00FF, 'F': 0x00FFFF, 'G': 0xFF8800, 'H': 0x8800FF
        };
        return chainColors[chain] || 0x888888;
    }

    getResidueColor(resname) {
        // Color by residue type
        const hydrophobic = ['ALA', 'VAL', 'LEU', 'ILE', 'MET', 'PHE', 'TRP', 'PRO'];
        const polar = ['SER', 'THR', 'CYS', 'TYR', 'ASN', 'GLN'];
        const positive = ['LYS', 'ARG', 'HIS'];
        const negative = ['ASP', 'GLU'];

        if (hydrophobic.includes(resname)) return 0x00FF00;
        if (polar.includes(resname)) return 0xFFFFFF;
        if (positive.includes(resname)) return 0x0000FF;
        if (negative.includes(resname)) return 0xFF0000;
        return 0x888888;
    }

    getRainbowColor(resnum) {
        const hue = (resnum * 7) % 360;
        return new THREE.Color().setHSL(hue / 360, 1.0, 0.5).getHex();
    }

    getHydrophobicColor(resname) {
        const hydrophobic = ['ALA', 'VAL', 'LEU', 'ILE', 'MET', 'PHE', 'TRP', 'PRO'];
        return hydrophobic.includes(resname) ? 0xFFAA00 : 0x4488FF;
    }

    getChargeColor(resname) {
        const positive = ['LYS', 'ARG', 'HIS'];
        const negative = ['ASP', 'GLU'];

        if (positive.includes(resname)) return 0x0000FF;
        if (negative.includes(resname)) return 0xFF0000;
        return 0xCCCCCC;
    }

    getStructureColor(atom) {
        // Would detect secondary structure and color accordingly
        return this.getElementColor(atom.element);
    }

    getVDWRadius(element) {
        const radii = {
            'H': 1.20, 'C': 1.70, 'N': 1.55, 'O': 1.52, 'S': 1.80,
            'P': 1.80, 'F': 1.47, 'Cl': 1.75, 'Br': 1.85, 'I': 1.98
        };
        return radii[element] || 1.70;
    }

    createLabels() {
        // Create text labels for atoms
        // Simplified implementation
    }

    toggleAtomSelection(atom) {
        const atomId = atom.serial;
        if (this.selectedAtoms.has(atomId)) {
            this.selectedAtoms.delete(atomId);
        } else {
            this.selectedAtoms.add(atomId);
        }
        this.updateSelection();
    }

    updateSelection() {
        // Highlight selected atoms
        for (const mesh of this.atomMeshes) {
            if (mesh.userData.atom && this.selectedAtoms.has(mesh.userData.atom.serial)) {
                mesh.material.emissive = new THREE.Color(0xFFFF00);
            } else {
                mesh.material.emissive = new THREE.Color(0x000000);
            }
        }
    }

    // Measurement tools
    setMeasurementMode(mode) {
        this.measurementMode = mode;
        this.measurementPoints = [];
        this.clearMeasurements();
    }

    addMeasurementPoint(atom) {
        this.measurementPoints.push(atom);

        const requiredPoints = {
            'distance': 2,
            'angle': 3,
            'dihedral': 4
        };

        if (this.measurementPoints.length === requiredPoints[this.measurementMode]) {
            this.calculateMeasurement();
            this.measurementPoints = [];
        }
    }

    calculateMeasurement() {
        const points = this.measurementPoints;

        if (this.measurementMode === 'distance' && points.length === 2) {
            const dist = this.calculateDistance(points[0], points[1]);
            console.log(`Distance: ${dist.toFixed(2)} Å`);
            this.drawDistanceLine(points[0], points[1], dist);
        } else if (this.measurementMode === 'angle' && points.length === 3) {
            const angle = this.calculateAngle(points[0], points[1], points[2]);
            console.log(`Angle: ${angle.toFixed(2)}°`);
        } else if (this.measurementMode === 'dihedral' && points.length === 4) {
            const dihedral = this.calculateDihedral(points[0], points[1], points[2], points[3]);
            console.log(`Dihedral: ${dihedral.toFixed(2)}°`);
        }
    }

    calculateDistance(atom1, atom2) {
        const dx = atom1.x - atom2.x;
        const dy = atom1.y - atom2.y;
        const dz = atom1.z - atom2.z;
        return Math.sqrt(dx * dx + dy * dy + dz * dz);
    }

    calculateAngle(atom1, atom2, atom3) {
        const v1 = new THREE.Vector3(atom1.x - atom2.x, atom1.y - atom2.y, atom1.z - atom2.z);
        const v2 = new THREE.Vector3(atom3.x - atom2.x, atom3.y - atom2.y, atom3.z - atom2.z);
        return v1.angleTo(v2) * 180 / Math.PI;
    }

    calculateDihedral(atom1, atom2, atom3, atom4) {
        // Dihedral angle calculation
        const b1 = new THREE.Vector3(atom2.x - atom1.x, atom2.y - atom1.y, atom2.z - atom1.z);
        const b2 = new THREE.Vector3(atom3.x - atom2.x, atom3.y - atom2.y, atom3.z - atom2.z);
        const b3 = new THREE.Vector3(atom4.x - atom3.x, atom4.y - atom3.y, atom4.z - atom3.z);

        const n1 = new THREE.Vector3().crossVectors(b1, b2).normalize();
        const n2 = new THREE.Vector3().crossVectors(b2, b3).normalize();

        const m1 = new THREE.Vector3().crossVectors(n1, b2.normalize());
        const x = n1.dot(n2);
        const y = m1.dot(n2);

        return Math.atan2(y, x) * 180 / Math.PI;
    }

    drawDistanceLine(atom1, atom2, distance) {
        const start = new THREE.Vector3(atom1.x, atom1.y, atom1.z);
        const end = new THREE.Vector3(atom2.x, atom2.y, atom2.z);

        const geometry = new THREE.BufferGeometry().setFromPoints([start, end]);
        const material = new THREE.LineDashedMaterial({
            color: 0xFFFF00,
            dashSize: 0.5,
            gapSize: 0.3
        });

        const line = new THREE.Line(geometry, material);
        line.computeLineDistances();
        this.measurementObjects.push(line);
        this.scene.add(line);
    }

    clearMeasurements() {
        for (const obj of this.measurementObjects) {
            this.scene.remove(obj);
        }
        this.measurementObjects = [];
    }

    // Utility methods
    centerMolecule() {
        if (!this.molecule || this.molecule.atoms.length === 0) return;

        const atoms = this.molecule.atoms;
        let cx = 0, cy = 0, cz = 0;

        for (const atom of atoms) {
            cx += atom.x;
            cy += atom.y;
            cz += atom.z;
        }

        cx /= atoms.length;
        cy /= atoms.length;
        cz /= atoms.length;

        // Update atom positions
        for (const atom of atoms) {
            atom.x -= cx;
            atom.y -= cy;
            atom.z -= cz;
        }

        // Calculate bounding sphere
        let maxDist = 0;
        for (const atom of atoms) {
            const dist = Math.sqrt(atom.x * atom.x + atom.y * atom.y + atom.z * atom.z);
            maxDist = Math.max(maxDist, dist);
        }

        // Adjust camera
        const fov = this.camera.fov * (Math.PI / 180);
        const distance = maxDist / Math.sin(fov / 2) * 1.5;
        this.camera.position.set(0, 0, distance);
        this.controls.target.set(0, 0, 0);
        this.controls.update();
    }

    clear() {
        this.clearMeshes();
        this.clearMeasurements();
        this.molecule = null;
        this.selectedAtoms.clear();
        this.hoveredAtom = null;
    }

    clearMeshes() {
        // Remove all molecular meshes
        for (const mesh of [...this.atomMeshes, ...this.bondMeshes, ...this.surfaceMeshes]) {
            this.scene.remove(mesh);
            if (mesh.geometry) mesh.geometry.dispose();
            if (mesh.material) mesh.material.dispose();
        }

        this.atomMeshes = [];
        this.bondMeshes = [];
        this.surfaceMeshes = [];
    }

    render() {
        this.renderer.render(this.scene, this.camera);
    }

    // Export screenshot
    takeScreenshot() {
        return this.renderer.domElement.toDataURL('image/png');
    }

    // Animation controls
    toggleAutoRotation() {
        this.isAnimating = !this.isAnimating;
    }

    setRotationSpeed(speed) {
        this.rotationSpeed = speed;
    }

    // Appearance controls
    setRenderMode(mode) {
        this.renderMode = mode;
        this.createMolecularRepresentation();
    }

    setColorScheme(scheme) {
        this.colorScheme = scheme;
        this.createMolecularRepresentation();
    }

    setQuality(quality) {
        this.quality = quality;
        this.createMolecularRepresentation();
    }

    toggleLabels() {
        this.showLabels = !this.showLabels;
        this.createMolecularRepresentation();
    }

    toggleHydrogens() {
        this.showHydrogens = !this.showHydrogens;
        this.createMolecularRepresentation();
    }

    // Tooltip methods
    showAtomTooltip(atom, event) {
        // Implementation would show a tooltip with atom information
        console.log(`Atom: ${atom.name} (${atom.element}) - ${atom.resname}${atom.resnum}`);
    }

    hideAtomTooltip() {
        // Hide tooltip
    }

    destroy() {
        if (this.animationId) {
            cancelAnimationFrame(this.animationId);
        }
        this.clear();
        this.renderer.dispose();
        this.container.removeChild(this.renderer.domElement);
    }
}

export default MolViewer;
