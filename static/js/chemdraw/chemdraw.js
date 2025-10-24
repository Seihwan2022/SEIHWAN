/**
 * ChemDraw - Main Application
 * 2D Chemical Structure Editor
 */
class ChemDrawApp {
    constructor() {
        this.canvas = document.getElementById('main-canvas');
        this.ctx = this.canvas.getContext('2d');
        this.molecule = new Molecule();

        // State
        this.currentTool = 'select';
        this.currentAtom = 'C';
        this.currentBondType = 'single';
        this.isDrawing = false;
        this.isDragging = false;
        this.dragStart = null;
        this.tempAtom = null;
        this.tempBond = null;
        this.hoveredAtom = null;
        this.hoveredBond = null;

        // History for undo/redo
        this.history = [];
        this.historyIndex = -1;
        this.maxHistory = 50;

        // View settings
        this.zoom = 1.0;
        this.panX = 0;
        this.panY = 0;

        // Initialize
        this.initCanvas();
        this.initEventListeners();
        this.initToolbar();
        this.render();

        // Save initial state
        this.saveState();
    }

    /**
     * Initialize canvas size
     */
    initCanvas() {
        const container = document.getElementById('canvas-container');
        this.canvas.width = container.clientWidth;
        this.canvas.height = container.clientHeight;

        // Handle window resize
        window.addEventListener('resize', () => {
            this.canvas.width = container.clientWidth;
            this.canvas.height = container.clientHeight;
            this.render();
        });
    }

    /**
     * Initialize event listeners
     */
    initEventListeners() {
        // Mouse events
        this.canvas.addEventListener('mousedown', (e) => this.handleMouseDown(e));
        this.canvas.addEventListener('mousemove', (e) => this.handleMouseMove(e));
        this.canvas.addEventListener('mouseup', (e) => this.handleMouseUp(e));
        this.canvas.addEventListener('wheel', (e) => this.handleWheel(e));
        this.canvas.addEventListener('contextmenu', (e) => e.preventDefault());

        // Keyboard events
        document.addEventListener('keydown', (e) => this.handleKeyDown(e));

        // Toolbar events
        document.querySelectorAll('.tool-btn').forEach(btn => {
            btn.addEventListener('click', (e) => {
                const tool = e.currentTarget.dataset.tool;
                if (tool) {
                    this.selectTool(tool);
                }
            });
        });

        document.querySelectorAll('.atom-btn').forEach(btn => {
            btn.addEventListener('click', (e) => {
                this.currentAtom = e.currentTarget.dataset.atom;
                this.selectTool('atom');
                document.querySelectorAll('.atom-btn').forEach(b => b.classList.remove('active'));
                e.currentTarget.classList.add('active');
            });
        });

        // Top toolbar buttons
        document.getElementById('btn-new').addEventListener('click', () => this.newDocument());
        document.getElementById('btn-save').addEventListener('click', () => this.saveDocument());
        document.getElementById('btn-open').addEventListener('click', () => this.openDocument());
        document.getElementById('btn-undo').addEventListener('click', () => this.undo());
        document.getElementById('btn-redo').addEventListener('click', () => this.redo());
        document.getElementById('btn-copy').addEventListener('click', () => this.copy());
        document.getElementById('btn-paste').addEventListener('click', () => this.paste());
        document.getElementById('btn-delete').addEventListener('click', () => this.deleteSelected());
        document.getElementById('btn-cleanup').addEventListener('click', () => this.cleanUp());
        document.getElementById('btn-zoom-in').addEventListener('click', () => this.zoomIn());
        document.getElementById('btn-zoom-out').addEventListener('click', () => this.zoomOut());
        document.getElementById('btn-zoom-fit').addEventListener('click', () => this.zoomFit());
        document.getElementById('btn-export-png').addEventListener('click', () => this.exportPNG());
        document.getElementById('btn-export-svg').addEventListener('click', () => this.exportSVG());

        // Properties panel
        document.getElementById('btn-import-smiles').addEventListener('click', () => this.importSMILES());
        document.getElementById('btn-export-smiles').addEventListener('click', () => this.exportSMILES());
        document.getElementById('btn-import-mol').addEventListener('click', () => this.importMOL());
        document.getElementById('btn-export-mol').addEventListener('click', () => this.exportMOL());
    }

    /**
     * Initialize toolbar
     */
    initToolbar() {
        this.selectTool('select');
    }

    /**
     * Select a tool
     */
    selectTool(tool) {
        this.currentTool = tool;

        // Update active button
        document.querySelectorAll('.tool-btn').forEach(btn => {
            if (btn.dataset.tool === tool) {
                btn.classList.add('active');
            } else {
                btn.classList.remove('active');
            }
        });

        // Update cursor
        if (tool === 'select') {
            this.canvas.style.cursor = 'default';
        } else if (tool === 'erase') {
            this.canvas.style.cursor = 'not-allowed';
        } else {
            this.canvas.style.cursor = 'crosshair';
        }

        this.updateStatus(`Tool: ${tool}`);
    }

    /**
     * Get mouse position in canvas coordinates
     */
    getMousePos(e) {
        const rect = this.canvas.getBoundingClientRect();
        return {
            x: (e.clientX - rect.left) / this.zoom - this.panX,
            y: (e.clientY - rect.top) / this.zoom - this.panY
        };
    }

    /**
     * Handle mouse down
     */
    handleMouseDown(e) {
        const pos = this.getMousePos(e);

        if (this.currentTool === 'select') {
            const atom = this.molecule.findAtomAt(pos.x, pos.y);
            const bond = this.molecule.findBondAt(pos.x, pos.y);

            if (atom) {
                if (e.shiftKey) {
                    this.molecule.selectAtom(atom, true);
                } else {
                    if (!atom.selected) {
                        this.molecule.selectAtom(atom, false);
                    }
                    this.isDragging = true;
                    this.dragStart = pos;
                }
            } else if (bond) {
                if (e.shiftKey) {
                    this.molecule.selectBond(bond, true);
                } else {
                    this.molecule.selectBond(bond, false);
                }
            } else {
                if (!e.shiftKey) {
                    this.molecule.clearSelection();
                }
                // Start rectangle selection
                this.isDragging = true;
                this.dragStart = pos;
            }
        } else if (this.currentTool === 'erase') {
            const atom = this.molecule.findAtomAt(pos.x, pos.y);
            const bond = this.molecule.findBondAt(pos.x, pos.y);

            if (atom) {
                this.molecule.removeAtom(atom);
                this.saveState();
            } else if (bond) {
                this.molecule.removeBond(bond);
                this.saveState();
            }
        } else if (this.currentTool === 'atom') {
            const existingAtom = this.molecule.findAtomAt(pos.x, pos.y);

            if (existingAtom) {
                // Change element of existing atom
                existingAtom.element = this.currentAtom;
                existingAtom.updateImplicitHydrogens();
                this.saveState();
            } else {
                // Create new atom
                const newAtom = new Atom(this.currentAtom, pos.x, pos.y);
                this.molecule.addAtom(newAtom);
                this.saveState();
            }
        } else if (this.currentTool.startsWith('bond-')) {
            const startAtom = this.molecule.findAtomAt(pos.x, pos.y);

            if (startAtom) {
                this.isDrawing = true;
                this.tempAtom = startAtom;

                // Get bond type from tool name
                const bondType = this.currentTool.replace('bond-', '');
                this.currentBondType = bondType;
            } else {
                // Create new atom and start drawing
                const newAtom = new Atom('C', pos.x, pos.y);
                this.molecule.addAtom(newAtom);
                this.isDrawing = true;
                this.tempAtom = newAtom;

                const bondType = this.currentTool.replace('bond-', '');
                this.currentBondType = bondType;
            }
        } else if (this.currentTool.startsWith('ring-')) {
            const template = Templates.getTemplate(this.currentTool, pos.x, pos.y);
            if (template) {
                template.atoms.forEach(atom => this.molecule.addAtom(atom));
                template.bonds.forEach(bond => this.molecule.addBond(bond));
                this.saveState();
            }
        } else if (this.currentTool.startsWith('template-')) {
            const targetAtom = this.molecule.findAtomAt(pos.x, pos.y);
            const template = Templates.getTemplate(this.currentTool, pos.x, pos.y, targetAtom);
            if (template) {
                template.atoms.forEach(atom => this.molecule.addAtom(atom));
                template.bonds.forEach(bond => this.molecule.addBond(bond));
                this.saveState();
            }
        } else if (this.currentTool.startsWith('charge-')) {
            const atom = this.molecule.findAtomAt(pos.x, pos.y);
            if (atom) {
                if (this.currentTool === 'charge-plus') {
                    atom.charge++;
                } else if (this.currentTool === 'charge-minus') {
                    atom.charge--;
                } else if (this.currentTool === 'charge-remove') {
                    atom.charge = 0;
                }
                atom.updateImplicitHydrogens();
                this.saveState();
            }
        }

        this.render();
    }

    /**
     * Handle mouse move
     */
    handleMouseMove(e) {
        const pos = this.getMousePos(e);

        // Update cursor position display
        document.getElementById('cursor-position').textContent = `X: ${Math.round(pos.x)}, Y: ${Math.round(pos.y)}`;

        // Update hover state
        const atom = this.molecule.findAtomAt(pos.x, pos.y);
        const bond = this.molecule.findBondAt(pos.x, pos.y);

        if (this.hoveredAtom && this.hoveredAtom !== atom) {
            this.hoveredAtom.hovered = false;
        }
        if (this.hoveredBond && this.hoveredBond !== bond) {
            this.hoveredBond.hovered = false;
        }

        if (atom) {
            atom.hovered = true;
            this.hoveredAtom = atom;
        } else {
            this.hoveredAtom = null;
        }

        if (bond) {
            bond.hovered = true;
            this.hoveredBond = bond;
        } else {
            this.hoveredBond = null;
        }

        // Handle dragging
        if (this.isDragging && this.dragStart) {
            if (this.molecule.selectedAtoms.size > 0) {
                // Move selected atoms
                const dx = pos.x - this.dragStart.x;
                const dy = pos.y - this.dragStart.y;
                this.molecule.moveSelected(dx, dy);
                this.dragStart = pos;
            }
        }

        // Handle bond drawing
        if (this.isDrawing && this.tempAtom) {
            this.render();

            // Draw temporary bond
            this.ctx.save();
            this.ctx.strokeStyle = '#999';
            this.ctx.setLineDash([5, 5]);
            this.ctx.beginPath();
            this.ctx.moveTo(this.tempAtom.x, this.tempAtom.y);
            this.ctx.lineTo(pos.x, pos.y);
            this.ctx.stroke();
            this.ctx.restore();
        }

        this.render();
    }

    /**
     * Handle mouse up
     */
    handleMouseUp(e) {
        const pos = this.getMousePos(e);

        if (this.isDrawing && this.tempAtom) {
            const endAtom = this.molecule.findAtomAt(pos.x, pos.y);

            if (endAtom && endAtom !== this.tempAtom) {
                // Create bond to existing atom
                const existingBond = this.molecule.getBondBetween(this.tempAtom, endAtom);
                if (existingBond) {
                    // Cycle bond type
                    existingBond.cycleBondType();
                } else {
                    const bond = new Bond(this.tempAtom, endAtom, this.currentBondType);
                    this.molecule.addBond(bond);
                }
                this.saveState();
            } else {
                // Create new atom at position
                const angle = Tools.angleBetweenPoints(this.tempAtom.x, this.tempAtom.y, pos.x, pos.y);
                const snappedAngle = Tools.snapAngle(angle);
                const newPos = Tools.calculateNewAtomPosition(this.tempAtom, snappedAngle);

                const newAtom = new Atom('C', newPos.x, newPos.y);
                this.molecule.addAtom(newAtom);

                const bond = new Bond(this.tempAtom, newAtom, this.currentBondType);
                this.molecule.addBond(bond);
                this.saveState();
            }

            this.isDrawing = false;
            this.tempAtom = null;
        }

        if (this.isDragging) {
            if (this.molecule.selectedAtoms.size > 0) {
                this.saveState();
            }
            this.isDragging = false;
            this.dragStart = null;
        }

        this.render();
        this.updateInfo();
    }

    /**
     * Handle mouse wheel (zoom)
     */
    handleWheel(e) {
        e.preventDefault();
        const delta = e.deltaY > 0 ? 0.9 : 1.1;
        this.zoom *= delta;
        this.zoom = Math.max(0.1, Math.min(5.0, this.zoom));

        document.getElementById('zoom-level').textContent = `${Math.round(this.zoom * 100)}%`;
        this.render();
    }

    /**
     * Handle keyboard events
     */
    handleKeyDown(e) {
        // Ctrl/Cmd shortcuts
        if (e.ctrlKey || e.metaKey) {
            switch (e.key.toLowerCase()) {
                case 'z':
                    e.preventDefault();
                    if (e.shiftKey) {
                        this.redo();
                    } else {
                        this.undo();
                    }
                    break;
                case 'y':
                    e.preventDefault();
                    this.redo();
                    break;
                case 'c':
                    e.preventDefault();
                    this.copy();
                    break;
                case 'v':
                    e.preventDefault();
                    this.paste();
                    break;
                case 'x':
                    e.preventDefault();
                    this.cut();
                    break;
                case 'a':
                    e.preventDefault();
                    this.selectAll();
                    break;
                case 's':
                    e.preventDefault();
                    this.saveDocument();
                    break;
                case 'o':
                    e.preventDefault();
                    this.openDocument();
                    break;
                case 'n':
                    e.preventDefault();
                    this.newDocument();
                    break;
            }
        } else {
            // Tool shortcuts
            switch (e.key.toLowerCase()) {
                case 'v':
                    this.selectTool('select');
                    break;
                case 'm':
                    this.selectTool('move');
                    break;
                case 'e':
                    this.selectTool('erase');
                    break;
                case '1':
                    this.selectTool('bond-single');
                    break;
                case '2':
                    this.selectTool('bond-double');
                    break;
                case '3':
                    this.selectTool('bond-triple');
                    break;
                case 'delete':
                case 'backspace':
                    e.preventDefault();
                    this.deleteSelected();
                    break;
                case 'escape':
                    this.molecule.clearSelection();
                    this.render();
                    break;
                case '+':
                case '=':
                    this.zoomIn();
                    break;
                case '-':
                case '_':
                    this.zoomOut();
                    break;
            }
        }
    }

    /**
     * Render the molecule
     */
    render() {
        // Clear canvas
        this.ctx.clearRect(0, 0, this.canvas.width, this.canvas.height);

        this.ctx.save();
        this.ctx.scale(this.zoom, this.zoom);
        this.ctx.translate(this.panX, this.panY);

        // Draw bonds
        for (const bond of this.molecule.bonds) {
            this.drawBond(bond);
        }

        // Draw atoms
        for (const atom of this.molecule.atoms) {
            this.drawAtom(atom);
        }

        this.ctx.restore();
    }

    /**
     * Draw an atom
     */
    drawAtom(atom) {
        const ctx = this.ctx;

        // Draw selection highlight
        if (atom.selected) {
            ctx.fillStyle = 'rgba(33, 150, 243, 0.2)';
            ctx.beginPath();
            ctx.arc(atom.x, atom.y, 15, 0, 2 * Math.PI);
            ctx.fill();
        }

        // Draw hover highlight
        if (atom.hovered) {
            ctx.strokeStyle = '#FF9800';
            ctx.lineWidth = 2;
            ctx.beginPath();
            ctx.arc(atom.x, atom.y, 12, 0, 2 * Math.PI);
            ctx.stroke();
        }

        // Draw element symbol (skip C if no charge and has bonds)
        if (atom.element !== 'C' || atom.charge !== 0 || atom.bonds.length === 0) {
            const color = atom.getColor();

            // Draw circle background for non-carbon atoms
            if (atom.element !== 'C') {
                ctx.fillStyle = color;
                ctx.beginPath();
                ctx.arc(atom.x, atom.y, 10, 0, 2 * Math.PI);
                ctx.fill();
            }

            // Draw element text
            ctx.fillStyle = atom.element === 'C' ? '#000' : '#FFF';
            ctx.font = 'bold 14px Arial';
            ctx.textAlign = 'center';
            ctx.textBaseline = 'middle';
            ctx.fillText(atom.element, atom.x, atom.y);

            // Draw charge
            if (atom.charge !== 0) {
                const chargeText = atom.charge > 0 ?
                    (atom.charge === 1 ? '+' : `${atom.charge}+`) :
                    (atom.charge === -1 ? '-' : `${Math.abs(atom.charge)}-`);

                ctx.font = 'bold 10px Arial';
                ctx.fillStyle = '#000';
                ctx.fillText(chargeText, atom.x + 12, atom.y - 8);
            }
        }
    }

    /**
     * Draw a bond
     */
    drawBond(bond) {
        const ctx = this.ctx;

        if (!bond.atom1 || !bond.atom2) return;

        const x1 = bond.atom1.x;
        const y1 = bond.atom1.y;
        const x2 = bond.atom2.x;
        const y2 = bond.atom2.y;

        ctx.strokeStyle = bond.selected ? '#2196F3' : (bond.hovered ? '#FF9800' : '#000');
        ctx.lineWidth = bond.selected ? 3 : 2;
        ctx.lineCap = 'round';

        if (bond.type === 'single') {
            // Single bond
            ctx.beginPath();
            ctx.moveTo(x1, y1);
            ctx.lineTo(x2, y2);
            ctx.stroke();
        } else if (bond.type === 'double') {
            // Double bond
            const offset = bond.getPerpendicularOffset(3);
            ctx.beginPath();
            ctx.moveTo(x1 + offset.dx, y1 + offset.dy);
            ctx.lineTo(x2 + offset.dx, y2 + offset.dy);
            ctx.stroke();

            ctx.beginPath();
            ctx.moveTo(x1 - offset.dx, y1 - offset.dy);
            ctx.lineTo(x2 - offset.dx, y2 - offset.dy);
            ctx.stroke();
        } else if (bond.type === 'triple') {
            // Triple bond
            const offset = bond.getPerpendicularOffset(4);

            ctx.beginPath();
            ctx.moveTo(x1, y1);
            ctx.lineTo(x2, y2);
            ctx.stroke();

            ctx.beginPath();
            ctx.moveTo(x1 + offset.dx, y1 + offset.dy);
            ctx.lineTo(x2 + offset.dx, y2 + offset.dy);
            ctx.stroke();

            ctx.beginPath();
            ctx.moveTo(x1 - offset.dx, y1 - offset.dy);
            ctx.lineTo(x2 - offset.dx, y2 - offset.dy);
            ctx.stroke();
        } else if (bond.type === 'wedge') {
            // Wedge bond (solid triangle)
            const angle = Math.atan2(y2 - y1, x2 - x1);
            const perpAngle = angle + Math.PI / 2;
            const width = 6;

            ctx.fillStyle = '#000';
            ctx.beginPath();
            ctx.moveTo(x1, y1);
            ctx.lineTo(x2 + Math.cos(perpAngle) * width, y2 + Math.sin(perpAngle) * width);
            ctx.lineTo(x2 - Math.cos(perpAngle) * width, y2 - Math.sin(perpAngle) * width);
            ctx.closePath();
            ctx.fill();
        } else if (bond.type === 'hash') {
            // Hash bond (dashed)
            ctx.setLineDash([4, 4]);
            ctx.beginPath();
            ctx.moveTo(x1, y1);
            ctx.lineTo(x2, y2);
            ctx.stroke();
            ctx.setLineDash([]);
        } else if (bond.type === 'aromatic') {
            // Aromatic bond (dotted)
            ctx.setLineDash([2, 2]);
            ctx.beginPath();
            ctx.moveTo(x1, y1);
            ctx.lineTo(x2, y2);
            ctx.stroke();
            ctx.setLineDash([]);
        }
    }

    /**
     * Update molecule information display
     */
    updateInfo() {
        // Update formula
        const formula = this.molecule.getMolecularFormula();
        document.getElementById('formula-value').textContent = formula;

        // Update molecular weight
        const mw = this.molecule.getMolecularWeight();
        document.getElementById('molweight-value').textContent = mw;

        // Update counts
        document.getElementById('atom-count').textContent = this.molecule.atoms.length;
        document.getElementById('bond-count').textContent = this.molecule.bonds.length;
        document.getElementById('ring-count').textContent = this.molecule.detectRings().length;
    }

    /**
     * Update status message
     */
    updateStatus(message) {
        document.getElementById('status-message').textContent = message;
    }

    // File operations

    newDocument() {
        if (confirm('Create new document? Unsaved changes will be lost.')) {
            this.molecule.clear();
            this.history = [];
            this.historyIndex = -1;
            this.saveState();
            this.render();
            this.updateInfo();
        }
    }

    saveDocument() {
        const json = JSON.stringify(this.molecule.toJSON(), null, 2);
        FileIO.saveFile(json, 'molecule.json', 'application/json');
    }

    openDocument() {
        FileIO.loadFile((content, filename) => {
            try {
                const json = JSON.parse(content);
                this.molecule = Molecule.fromJSON(json);
                this.history = [];
                this.historyIndex = -1;
                this.saveState();
                this.render();
                this.updateInfo();
                this.updateStatus(`Opened: ${filename}`);
            } catch (error) {
                alert('Error loading file: ' + error.message);
            }
        });
    }

    exportMOL() {
        const mol = FileIO.toMOL(this.molecule);
        FileIO.saveFile(mol, 'molecule.mol', 'chemical/x-mdl-molfile');
    }

    importMOL() {
        FileIO.loadFile((content, filename) => {
            try {
                this.molecule = FileIO.fromMOL(content);
                this.saveState();
                this.render();
                this.updateInfo();
                this.updateStatus(`Imported: ${filename}`);
            } catch (error) {
                alert('Error importing MOL file: ' + error.message);
            }
        });
    }

    exportSMILES() {
        const smiles = FileIO.toSMILES(this.molecule);
        this.showSMILESDialog(smiles, 'export');
    }

    importSMILES() {
        this.showSMILESDialog('', 'import');
    }

    showSMILESDialog(smiles, mode) {
        const modal = document.getElementById('smiles-modal');
        const input = document.getElementById('smiles-input');
        const title = document.getElementById('smiles-modal-title');
        const okBtn = document.getElementById('smiles-ok-btn');

        title.textContent = mode === 'import' ? 'Import SMILES' : 'Export SMILES';
        input.value = smiles;
        input.readOnly = mode === 'export';
        modal.style.display = 'block';

        okBtn.onclick = () => {
            if (mode === 'import') {
                try {
                    this.molecule = FileIO.fromSMILES(input.value);
                    this.saveState();
                    this.render();
                    this.updateInfo();
                } catch (error) {
                    alert('Error parsing SMILES: ' + error.message);
                }
            } else {
                // Copy to clipboard
                input.select();
                document.execCommand('copy');
                this.updateStatus('SMILES copied to clipboard');
            }
            modal.style.display = 'none';
        };

        document.getElementById('smiles-cancel-btn').onclick = () => {
            modal.style.display = 'none';
        };

        document.querySelector('.modal-close').onclick = () => {
            modal.style.display = 'none';
        };
    }

    exportPNG() {
        const dataURL = FileIO.toPNG(this.canvas);
        const link = document.createElement('a');
        link.download = 'molecule.png';
        link.href = dataURL;
        link.click();
    }

    exportSVG() {
        const svg = FileIO.toSVG(this.molecule, this.canvas.width, this.canvas.height);
        FileIO.saveFile(svg, 'molecule.svg', 'image/svg+xml');
    }

    // Edit operations

    undo() {
        if (this.historyIndex > 0) {
            this.historyIndex--;
            this.molecule = Molecule.fromJSON(this.history[this.historyIndex]);
            this.render();
            this.updateInfo();
            this.updateStatus('Undo');
        }
    }

    redo() {
        if (this.historyIndex < this.history.length - 1) {
            this.historyIndex++;
            this.molecule = Molecule.fromJSON(this.history[this.historyIndex]);
            this.render();
            this.updateInfo();
            this.updateStatus('Redo');
        }
    }

    saveState() {
        // Remove any states after current index
        this.history = this.history.slice(0, this.historyIndex + 1);

        // Add new state
        this.history.push(this.molecule.toJSON());

        // Limit history size
        if (this.history.length > this.maxHistory) {
            this.history.shift();
        } else {
            this.historyIndex++;
        }

        this.updateInfo();
    }

    copy() {
        if (this.molecule.selectedAtoms.size > 0) {
            const selected = new Molecule();
            const atomMap = new Map();

            for (const atom of this.molecule.selectedAtoms) {
                const newAtom = atom.clone();
                atomMap.set(atom, newAtom);
                selected.addAtom(newAtom);
            }

            for (const bond of this.molecule.bonds) {
                if (this.molecule.selectedAtoms.has(bond.atom1) &&
                    this.molecule.selectedAtoms.has(bond.atom2)) {
                    const newBond = new Bond(
                        atomMap.get(bond.atom1),
                        atomMap.get(bond.atom2),
                        bond.type
                    );
                    selected.addBond(newBond);
                }
            }

            this.clipboard = selected.toJSON();
            this.updateStatus('Copied');
        }
    }

    cut() {
        this.copy();
        this.deleteSelected();
    }

    paste() {
        if (this.clipboard) {
            const pasted = Molecule.fromJSON(this.clipboard);

            // Offset pasted atoms
            for (const atom of pasted.atoms) {
                atom.translate(20, 20);
            }

            // Add to current molecule
            for (const atom of pasted.atoms) {
                this.molecule.addAtom(atom);
            }
            for (const bond of pasted.bonds) {
                this.molecule.addBond(bond);
            }

            this.saveState();
            this.render();
            this.updateStatus('Pasted');
        }
    }

    deleteSelected() {
        if (this.molecule.selectedAtoms.size > 0 || this.molecule.selectedBonds.size > 0) {
            this.molecule.deleteSelected();
            this.saveState();
            this.render();
            this.updateStatus('Deleted');
        }
    }

    selectAll() {
        for (const atom of this.molecule.atoms) {
            this.molecule.selectAtom(atom, true);
        }
        this.render();
        this.updateStatus('All selected');
    }

    // View operations

    zoomIn() {
        this.zoom *= 1.2;
        this.zoom = Math.min(5.0, this.zoom);
        document.getElementById('zoom-level').textContent = `${Math.round(this.zoom * 100)}%`;
        this.render();
    }

    zoomOut() {
        this.zoom *= 0.8;
        this.zoom = Math.max(0.1, this.zoom);
        document.getElementById('zoom-level').textContent = `${Math.round(this.zoom * 100)}%`;
        this.render();
    }

    zoomFit() {
        if (this.molecule.atoms.length > 0) {
            this.zoom = Tools.getOptimalZoom(this.molecule, this.canvas.width, this.canvas.height);
            Tools.centerMolecule(this.molecule, this.canvas.width / this.zoom, this.canvas.height / this.zoom);
            document.getElementById('zoom-level').textContent = `${Math.round(this.zoom * 100)}%`;
            this.render();
        }
    }

    cleanUp() {
        if (this.molecule.atoms.length > 0) {
            Tools.cleanUpStructure(this.molecule);
            this.saveState();
            this.render();
            this.updateStatus('Structure cleaned up');
        }
    }
}

// Initialize application when DOM is loaded
document.addEventListener('DOMContentLoaded', () => {
    window.chemDrawApp = new ChemDrawApp();
});
