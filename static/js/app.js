/**
 * MolViewer Application
 * Main application logic and UI integration
 */

import MolViewer from './molviewer.js';

// Global viewer instance
let viewer = null;
let currentData = null;

// Initialize viewer on page load
document.addEventListener('DOMContentLoaded', () => {
    const container = document.getElementById('viewer-container');
    viewer = new MolViewer(container);

    // Setup event listeners
    setupEventListeners();

    // Allow Enter key to load PDB
    document.getElementById('pdb-input').addEventListener('keypress', (e) => {
        if (e.key === 'Enter') {
            window.loadPDB();
        }
    });

    console.log('MolViewer initialized');
});

function setupEventListeners() {
    // Window resize
    window.addEventListener('resize', () => {
        if (viewer) {
            viewer.onWindowResize();
        }
    });

    // Keyboard shortcuts
    document.addEventListener('keydown', (e) => {
        handleKeyboardShortcuts(e);
    });
}

function handleKeyboardShortcuts(e) {
    // Ctrl/Cmd + S: Screenshot
    if ((e.ctrlKey || e.metaKey) && e.key === 's') {
        e.preventDefault();
        window.takeScreenshot();
    }

    // R: Reset view
    if (e.key === 'r' || e.key === 'R') {
        window.resetView();
    }

    // H: Toggle hydrogens
    if (e.key === 'h' || e.key === 'H') {
        document.getElementById('show-hydrogens').click();
    }

    // L: Toggle labels
    if (e.key === 'l' || e.key === 'L') {
        document.getElementById('show-labels').click();
    }

    // Space: Toggle auto-rotation
    if (e.key === ' ') {
        e.preventDefault();
        document.getElementById('auto-rotate').click();
    }

    // Escape: Cancel measurement mode
    if (e.key === 'Escape') {
        if (viewer && viewer.measurementMode) {
            viewer.setMeasurementMode(null);
            updateMeasurementButtons();
        }
    }
}

// Load PDB structure
window.loadPDB = async function() {
    const pdbInput = document.getElementById('pdb-input');
    const pdbId = pdbInput.value.trim().toUpperCase();

    if (!pdbId || pdbId.length !== 4) {
        showError('올바른 PDB ID를 입력하세요 (4자리)');
        return;
    }

    showLoading(true);
    hideError();

    try {
        const response = await fetch('/api/load_pdb', {
            method: 'POST',
            headers: {
                'Content-Type': 'application/json',
            },
            body: JSON.stringify({ pdb_id: pdbId })
        });

        const data = await response.json();

        if (!response.ok) {
            throw new Error(data.error || 'Failed to load PDB structure');
        }

        currentData = data;
        viewer.loadMolecule(data.pdb_content);

        // Update UI
        updateMoleculeInfo(data);
        updateStatistics();

        if (data.ligands && data.ligands.length > 0) {
            displayLigands(data.ligands);
            displayBindingSite(data.ligands[0]);
            displayInteractions(data.ligands[0]);
        } else {
            clearLigandInfo();
        }

        showSuccess(`${pdbId} 구조를 성공적으로 로드했습니다`);

    } catch (error) {
        showError(error.message);
        console.error('Error loading PDB:', error);
    } finally {
        showLoading(false);
    }
};

// Upload file
window.uploadFile = function() {
    document.getElementById('upload-modal').classList.remove('hidden');
};

window.closeModal = function() {
    document.getElementById('upload-modal').classList.add('hidden');
};

window.handleFileUpload = function() {
    const fileInput = document.getElementById('file-input');
    const file = fileInput.files[0];

    if (!file) {
        showError('파일을 선택하세요');
        return;
    }

    const reader = new FileReader();
    reader.onload = (e) => {
        const content = e.target.result;
        viewer.loadMolecule(content);
        updateStatistics();
        closeModal();
        showSuccess('파일을 성공적으로 로드했습니다');
    };
    reader.readAsText(file);
};

// Render mode
window.setRenderMode = function(button, mode) {
    // Update UI
    document.querySelectorAll('.mode-btn').forEach(btn => btn.classList.remove('active'));
    button.classList.add('active');

    // Update viewer
    if (viewer) {
        viewer.setRenderMode(mode);
    }
};

// Color scheme
window.setColorScheme = function(button, scheme) {
    // Update UI
    document.querySelectorAll('.color-btn').forEach(btn => btn.classList.remove('active'));
    button.classList.add('active');

    // Update viewer
    if (viewer) {
        viewer.setColorScheme(scheme);
    }
};

// Measurement tools
window.setMeasurement = function(mode) {
    if (!viewer) return;

    const buttons = document.querySelectorAll('.tool-btn');
    buttons.forEach(btn => {
        if (btn.textContent.includes(getMeasurementLabel(mode))) {
            btn.classList.toggle('active');
        } else {
            btn.classList.remove('active');
        }
    });

    const isActive = document.querySelector('.tool-btn.active');
    viewer.setMeasurementMode(isActive ? mode : null);
};

function getMeasurementLabel(mode) {
    const labels = { 'distance': '거리', 'angle': '각도', 'dihedral': '이면각' };
    return labels[mode] || mode;
}

function updateMeasurementButtons() {
    document.querySelectorAll('.tool-btn').forEach(btn => btn.classList.remove('active'));
}

window.clearMeasurements = function() {
    if (viewer) {
        viewer.clearMeasurements();
        updateMeasurementButtons();
    }
};

// Display options
window.toggleHydrogens = function() {
    if (viewer) {
        viewer.toggleHydrogens();
        updateStatistics();
    }
};

window.toggleLabels = function() {
    if (viewer) {
        viewer.toggleLabels();
    }
};

window.toggleAxes = function() {
    // Implementation for axes
    console.log('Toggle axes');
};

window.toggleAutoRotation = function() {
    if (viewer) {
        viewer.toggleAutoRotation();
    }
};

// Quality
window.setQuality = function(quality) {
    if (viewer) {
        viewer.setQuality(quality);
    }
};

// Camera controls
window.resetView = function() {
    if (viewer) {
        viewer.centerMolecule();
    }
};

window.takeScreenshot = function() {
    if (!viewer) return;

    const dataURL = viewer.takeScreenshot();
    const link = document.createElement('a');
    link.download = `molviewer_screenshot_${Date.now()}.png`;
    link.href = dataURL;
    link.click();

    showSuccess('스크린샷이 저장되었습니다');
};

window.toggleFullscreen = function() {
    const container = document.querySelector('.main-container');

    if (!document.fullscreenElement) {
        container.requestFullscreen();
    } else {
        document.exitFullscreen();
    }
};

// Update molecule info
function updateMoleculeInfo(data) {
    const infoDiv = document.getElementById('molecule-info');

    infoDiv.innerHTML = `
        <p><strong>PDB ID:</strong> ${data.pdb_id || 'Unknown'}</p>
        <p><strong>원자 수:</strong> ${viewer.molecule.atoms.length}</p>
        <p><strong>결합 수:</strong> ${viewer.molecule.bonds.length}</p>
        <p><strong>리간드 수:</strong> ${data.ligands ? data.ligands.length : 0}</p>
    `;
}

function updateStatistics() {
    if (!viewer || !viewer.molecule) return;

    const atoms = viewer.molecule.atoms;
    const bonds = viewer.molecule.bonds;

    // Count residues
    const residues = new Set(atoms.map(a => `${a.chain}:${a.resnum}`));

    document.getElementById('atom-count').textContent = atoms.length;
    document.getElementById('bond-count').textContent = bonds.length;
    document.getElementById('residue-count').textContent = residues.size;
}

// Display ligands
function displayLigands(ligands) {
    const ligandList = document.getElementById('ligand-list');

    if (!ligands || ligands.length === 0) {
        ligandList.innerHTML = '<p class="placeholder">이 구조에서 리간드를 찾을 수 없습니다</p>';
        return;
    }

    ligandList.innerHTML = '';

    ligands.forEach((ligand, index) => {
        const ligandItem = document.createElement('div');
        ligandItem.className = 'ligand-item';
        ligandItem.innerHTML = `
            <h3>${ligand.resname}</h3>
            <p>체인: ${ligand.chain} | 잔기 번호: ${ligand.resnum}</p>
            <p>결합 부위 잔기: ${ligand.binding_site.length}개</p>
        `;

        ligandItem.onclick = () => selectLigand(ligand, index);
        ligandList.appendChild(ligandItem);
    });
}

function selectLigand(ligand, index) {
    displayBindingSite(ligand);
    displayInteractions(ligand);

    // Focus on ligand in viewer
    if (viewer && viewer.molecule) {
        const ligandAtoms = viewer.molecule.atoms.filter(
            a => a.chain === ligand.chain && a.resnum === ligand.resnum
        );

        if (ligandAtoms.length > 0) {
            // Calculate center of ligand
            let cx = 0, cy = 0, cz = 0;
            for (const atom of ligandAtoms) {
                cx += atom.x;
                cy += atom.y;
                cz += atom.z;
            }
            cx /= ligandAtoms.length;
            cy /= ligandAtoms.length;
            cz /= ligandAtoms.length;

            // Zoom to ligand
            viewer.controls.target.set(cx, cy, cz);
            viewer.controls.update();
        }
    }
}

// Display binding site
function displayBindingSite(ligand) {
    const bindingSiteList = document.getElementById('binding-site-list');

    if (!ligand.binding_site || ligand.binding_site.length === 0) {
        bindingSiteList.innerHTML = '<p class="placeholder">결합 부위를 찾을 수 없습니다</p>';
        return;
    }

    const residueList = document.createElement('div');
    residueList.className = 'residue-list';

    ligand.binding_site.forEach(residue => {
        const residueTag = document.createElement('span');
        residueTag.className = 'residue-tag';
        residueTag.textContent = `${residue.resname}${residue.resnum} (${residue.chain})`;
        residueList.appendChild(residueTag);
    });

    bindingSiteList.innerHTML = '';
    bindingSiteList.appendChild(residueList);
}

// Display interactions
function displayInteractions(ligand) {
    displayInteractionType('h-bonds', ligand.interactions.hydrogen_bonds, '수소 결합');
    displayInteractionType('hydrophobic', ligand.interactions.hydrophobic, '소수성 상호작용');
    displayInteractionType('pi-stacking', ligand.interactions.pi_stacking, 'π-π 스태킹');
    displayInteractionType('salt-bridges', ligand.interactions.salt_bridges || [], '염다리');
}

function displayInteractionType(elementId, interactions, typeName) {
    const element = document.getElementById(elementId);

    if (!interactions || interactions.length === 0) {
        element.innerHTML = '<p class="placeholder">없음</p>';
        return;
    }

    element.innerHTML = '';

    interactions.forEach(interaction => {
        const item = document.createElement('div');
        item.className = 'interaction-item';

        if (elementId === 'h-bonds') {
            item.innerHTML = `
                <strong>${interaction.protein_residue}${interaction.protein_resnum}</strong> (${interaction.protein_chain})<br>
                ${interaction.ligand_atom} ↔ ${interaction.protein_atom}<br>
                거리: <span class="distance">${interaction.distance} Å</span>
            `;
        } else if (elementId === 'hydrophobic') {
            item.innerHTML = `
                <strong>${interaction.protein_residue}${interaction.protein_resnum}</strong> (${interaction.protein_chain})<br>
                리간드 원자: ${interaction.ligand_atom}<br>
                거리: <span class="distance">${interaction.distance} Å</span>
            `;
        } else if (elementId === 'pi-stacking') {
            item.innerHTML = `
                <strong>${interaction.protein_residue}${interaction.protein_resnum}</strong> (${interaction.protein_chain})<br>
                리간드 원자: ${interaction.ligand_atom}<br>
                거리: <span class="distance">${interaction.distance} Å</span>
            `;
        }

        element.appendChild(item);
    });
}

function clearLigandInfo() {
    document.getElementById('ligand-list').innerHTML = '<p class="placeholder">리간드 정보 없음</p>';
    document.getElementById('binding-site-list').innerHTML = '<p class="placeholder">결합 부위 정보 없음</p>';
    document.getElementById('h-bonds').innerHTML = '<p class="placeholder">없음</p>';
    document.getElementById('hydrophobic').innerHTML = '<p class="placeholder">없음</p>';
    document.getElementById('pi-stacking').innerHTML = '<p class="placeholder">없음</p>';
    document.getElementById('salt-bridges').innerHTML = '<p class="placeholder">없음</p>';
}

// Panel collapse/expand
window.togglePanel = function(header) {
    const panel = header.parentElement;
    panel.classList.toggle('collapsed');
};

// Loading/Error/Success messages
function showLoading(show) {
    const loading = document.getElementById('loading');
    if (show) {
        loading.classList.remove('hidden');
    } else {
        loading.classList.add('hidden');
    }
}

function showError(message) {
    const errorDiv = document.getElementById('error-message');
    errorDiv.textContent = message;
    errorDiv.classList.remove('hidden');

    setTimeout(() => {
        errorDiv.classList.add('hidden');
    }, 5000);
}

function hideError() {
    document.getElementById('error-message').classList.add('hidden');
}

function showSuccess(message) {
    // Create temporary success message
    const successDiv = document.createElement('div');
    successDiv.className = 'error-message';
    successDiv.style.background = 'var(--success-color)';
    successDiv.textContent = message;
    document.querySelector('.viewer-main').appendChild(successDiv);

    setTimeout(() => {
        successDiv.remove();
    }, 3000);
}

// FPS Counter
let frameCount = 0;
let lastTime = performance.now();

function updateFPS() {
    frameCount++;
    const currentTime = performance.now();

    if (currentTime >= lastTime + 1000) {
        const fps = Math.round((frameCount * 1000) / (currentTime - lastTime));
        document.getElementById('fps-counter').textContent = fps;
        frameCount = 0;
        lastTime = currentTime;
    }

    requestAnimationFrame(updateFPS);
}

updateFPS();

// Export for debugging
window.viewer = viewer;
window.currentData = currentData;

console.log('MolViewer App loaded successfully');
