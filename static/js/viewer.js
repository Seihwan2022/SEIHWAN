let viewer;
let currentData = null;
let showingSurface = false;
let showingInteractions = false;

// Initialize 3D viewer
function initViewer() {
    const element = $('#viewer-container');
    const config = {
        backgroundColor: '#1a1a1a'
    };
    viewer = $3Dmol.createViewer(element, config);
}

// Load PDB structure
async function loadPDB() {
    const pdbInput = document.getElementById('pdb-input');
    const pdbId = pdbInput.value.trim().toUpperCase();

    if (!pdbId || pdbId.length !== 4) {
        showError('올바른 PDB ID를 입력하세요 (4자리)');
        return;
    }

    // Show loading
    document.getElementById('loading').classList.remove('hidden');
    document.getElementById('error-message').classList.add('hidden');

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
        displayStructure(data);
        displayLigands(data.ligands);

        if (data.ligands && data.ligands.length > 0) {
            displayBindingSite(data.ligands[0]);
            displayInteractions(data.ligands[0]);
        }

    } catch (error) {
        showError(error.message);
    } finally {
        document.getElementById('loading').classList.add('hidden');
    }
}

// Display 3D structure
function displayStructure(data) {
    if (!viewer) {
        initViewer();
    }

    viewer.clear();

    // Add protein structure
    viewer.addModel(data.pdb_content, "pdb");

    // Style protein
    viewer.setStyle({}, {
        cartoon: {
            color: 'spectrum',
            opacity: 0.8
        }
    });

    // Highlight ligands
    if (data.ligands && data.ligands.length > 0) {
        data.ligands.forEach(ligand => {
            viewer.setStyle({
                chain: ligand.chain,
                resi: ligand.resnum
            }, {
                stick: {
                    colorscheme: 'greenCarbon',
                    radius: 0.3
                },
                sphere: {
                    colorscheme: 'greenCarbon',
                    radius: 0.4
                }
            });
        });
    }

    viewer.zoomTo();
    viewer.render();
}

// Display ligand information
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

// Display binding site residues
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

    // Highlight binding site in viewer
    highlightBindingSite(ligand);
}

// Display interactions
function displayInteractions(ligand) {
    const hBonds = document.getElementById('h-bonds');
    const hydrophobic = document.getElementById('hydrophobic');
    const piStacking = document.getElementById('pi-stacking');

    // Hydrogen bonds
    if (ligand.interactions.hydrogen_bonds.length > 0) {
        hBonds.innerHTML = '';
        ligand.interactions.hydrogen_bonds.forEach(interaction => {
            const item = document.createElement('div');
            item.className = 'interaction-item';
            item.innerHTML = `
                <strong>${interaction.protein_residue}${interaction.protein_resnum}</strong> (${interaction.protein_chain})<br>
                ${interaction.ligand_atom} ↔ ${interaction.protein_atom}<br>
                거리: <span class="distance">${interaction.distance} Å</span>
            `;
            hBonds.appendChild(item);
        });
    } else {
        hBonds.innerHTML = '<p class="placeholder">검출된 수소 결합 없음</p>';
    }

    // Hydrophobic interactions
    if (ligand.interactions.hydrophobic.length > 0) {
        hydrophobic.innerHTML = '';
        ligand.interactions.hydrophobic.forEach(interaction => {
            const item = document.createElement('div');
            item.className = 'interaction-item';
            item.innerHTML = `
                <strong>${interaction.protein_residue}${interaction.protein_resnum}</strong> (${interaction.protein_chain})<br>
                리간드 원자: ${interaction.ligand_atom}<br>
                거리: <span class="distance">${interaction.distance} Å</span>
            `;
            hydrophobic.appendChild(item);
        });
    } else {
        hydrophobic.innerHTML = '<p class="placeholder">검출된 소수성 상호작용 없음</p>';
    }

    // Pi-stacking
    if (ligand.interactions.pi_stacking.length > 0) {
        piStacking.innerHTML = '';
        ligand.interactions.pi_stacking.forEach(interaction => {
            const item = document.createElement('div');
            item.className = 'interaction-item';
            item.innerHTML = `
                <strong>${interaction.protein_residue}${interaction.protein_resnum}</strong> (${interaction.protein_chain})<br>
                리간드 원자: ${interaction.ligand_atom}<br>
                거리: <span class="distance">${interaction.distance} Å</span>
            `;
            piStacking.appendChild(item);
        });
    } else {
        piStacking.innerHTML = '<p class="placeholder">검출된 π-π 스태킹 없음</p>';
    }
}

// Select ligand
function selectLigand(ligand, index) {
    displayBindingSite(ligand);
    displayInteractions(ligand);

    // Focus on ligand in viewer
    viewer.zoomTo({
        chain: ligand.chain,
        resi: ligand.resnum
    });
    viewer.render();
}

// Highlight binding site
function highlightBindingSite(ligand) {
    // Reset previous highlights
    viewer.setStyle({}, {
        cartoon: {
            color: 'spectrum',
            opacity: 0.8
        }
    });

    // Highlight ligand
    viewer.setStyle({
        chain: ligand.chain,
        resi: ligand.resnum
    }, {
        stick: {
            colorscheme: 'greenCarbon',
            radius: 0.3
        },
        sphere: {
            colorscheme: 'greenCarbon',
            radius: 0.4
        }
    });

    // Highlight binding site residues
    ligand.binding_site.forEach(residue => {
        viewer.addStyle({
            chain: residue.chain,
            resi: residue.resnum
        }, {
            stick: {
                color: 'orange',
                radius: 0.2
            }
        });
    });

    viewer.render();
}

// Reset view
function resetView() {
    if (viewer && currentData) {
        viewer.zoomTo();
        viewer.render();
    }
}

// Toggle surface
function toggleSurface() {
    if (!viewer || !currentData) return;

    showingSurface = !showingSurface;

    if (showingSurface) {
        viewer.addSurface($3Dmol.SurfaceType.VDW, {
            opacity: 0.7,
            color: 'white'
        }, {
            hetflag: false
        });
    } else {
        viewer.removeAllSurfaces();
    }

    viewer.render();
}

// Toggle interactions
function toggleInteractions() {
    if (!viewer || !currentData) return;

    showingInteractions = !showingInteractions;

    if (showingInteractions && currentData.ligands && currentData.ligands.length > 0) {
        const ligand = currentData.ligands[0];

        // Draw hydrogen bonds
        ligand.interactions.hydrogen_bonds.forEach(interaction => {
            const start = {
                chain: ligand.chain,
                resi: ligand.resnum,
                atom: interaction.ligand_atom
            };
            const end = {
                chain: interaction.protein_chain,
                resi: interaction.protein_resnum,
                atom: interaction.protein_atom
            };

            viewer.addCylinder({
                start: start,
                end: end,
                radius: 0.1,
                color: 'yellow',
                dashed: true
            });
        });

        viewer.render();
    } else {
        // Redraw structure to remove cylinders
        displayStructure(currentData);
    }
}

// Show error message
function showError(message) {
    const errorDiv = document.getElementById('error-message');
    errorDiv.textContent = message;
    errorDiv.classList.remove('hidden');

    setTimeout(() => {
        errorDiv.classList.add('hidden');
    }, 5000);
}

// ==================== Quantum Chemistry Functions ====================

let quantumViewer;
let currentQuantumData = null;
let showingLabels = false;
let showingCharges = false;

// Switch between tabs
function switchTab(tabName) {
    // Hide all tabs
    document.querySelectorAll('.tab-content').forEach(tab => {
        tab.classList.remove('active');
    });

    // Remove active class from all buttons
    document.querySelectorAll('.tab-button').forEach(btn => {
        btn.classList.remove('active');
    });

    // Show selected tab
    document.getElementById(`${tabName}-tab`).classList.add('active');

    // Activate button
    event.target.classList.add('active');

    // Initialize quantum viewer if switching to quantum tab
    if (tabName === 'quantum' && !quantumViewer) {
        initQuantumViewer();
    }
}

// Initialize quantum viewer
function initQuantumViewer() {
    const element = $('#quantum-viewer-container');
    const config = {
        backgroundColor: '#1a1a1a'
    };
    quantumViewer = $3Dmol.createViewer(element, config);
}

// Calculate quantum properties
async function calculateQuantum() {
    const smilesInput = document.getElementById('smiles-input');
    const smiles = smilesInput.value.trim();
    const method = document.getElementById('method-select').value;
    const basis = document.getElementById('basis-select').value;

    if (!smiles) {
        showQuantumError('SMILES 문자열을 입력하세요');
        return;
    }

    // Show loading
    document.getElementById('quantum-loading').classList.remove('hidden');
    document.getElementById('quantum-error').classList.add('hidden');

    try {
        const response = await fetch('/api/quantum/calculate', {
            method: 'POST',
            headers: {
                'Content-Type': 'application/json',
            },
            body: JSON.stringify({
                smiles: smiles,
                method: method,
                basis: basis
            })
        });

        const data = await response.json();

        if (!response.ok) {
            throw new Error(data.error || '양자 계산에 실패했습니다');
        }

        currentQuantumData = data;
        displayQuantumStructure(data);
        displayMolecularProperties(data.molecular_properties);
        displayQuantumResults(data.quantum_results);
        displayChargeDistribution(data.quantum_results.mulliken_charges);

    } catch (error) {
        showQuantumError(error.message);
    } finally {
        document.getElementById('quantum-loading').classList.add('hidden');
    }
}

// Display quantum structure in 3D viewer
function displayQuantumStructure(data) {
    if (!quantumViewer) {
        initQuantumViewer();
    }

    quantumViewer.clear();

    // Add molecule from MOL block
    quantumViewer.addModel(data.mol_block, "mol");

    // Style molecule
    quantumViewer.setStyle({}, {
        stick: {
            radius: 0.15,
            colorscheme: 'Jmol'
        },
        sphere: {
            radius: 0.3,
            colorscheme: 'Jmol'
        }
    });

    quantumViewer.zoomTo();
    quantumViewer.render();
}

// Display molecular properties
function displayMolecularProperties(props) {
    const propsDiv = document.getElementById('molecular-props');

    if (!props) {
        propsDiv.innerHTML = '<p class="placeholder">분자 특성을 계산할 수 없습니다</p>';
        return;
    }

    propsDiv.innerHTML = `
        <div class="property-item">
            <span class="label">분자량</span>
            <span class="value">${props.molecular_weight.toFixed(2)} g/mol</span>
        </div>
        <div class="property-item">
            <span class="label">LogP (친유성)</span>
            <span class="value">${props.logP.toFixed(2)}</span>
        </div>
        <div class="property-item">
            <span class="label">수소 결합 공여체</span>
            <span class="value">${props.num_h_donors}</span>
        </div>
        <div class="property-item">
            <span class="label">수소 결합 수용체</span>
            <span class="value">${props.num_h_acceptors}</span>
        </div>
        <div class="property-item">
            <span class="label">회전 가능 결합</span>
            <span class="value">${props.num_rotatable_bonds}</span>
        </div>
        <div class="property-item">
            <span class="label">TPSA (극성 표면적)</span>
            <span class="value">${props.tpsa.toFixed(2)} Ų</span>
        </div>
        <div class="property-item">
            <span class="label">총 원자 수</span>
            <span class="value">${props.num_atoms}</span>
        </div>
        <div class="property-item">
            <span class="label">중원자 수</span>
            <span class="value">${props.num_heavy_atoms}</span>
        </div>
        <div class="property-item">
            <span class="label">고리 개수</span>
            <span class="value">${props.num_rings}</span>
        </div>
        <div class="property-item">
            <span class="label">방향족 고리</span>
            <span class="value">${props.num_aromatic_rings}</span>
        </div>
    `;
}

// Display quantum calculation results
function displayQuantumResults(results) {
    if (!results || !results.success) {
        document.getElementById('energy-results').innerHTML = '<p class="placeholder">계산 실패</p>';
        return;
    }

    // Energy results
    const energyDiv = document.getElementById('energy-results');
    energyDiv.innerHTML = `
        <div class="result-item">
            <span class="label">계산 방법</span>
            <span class="value">${results.method} / ${results.basis}</span>
        </div>
        <div class="result-item">
            <span class="label">총 에너지</span>
            <span class="value">${results.total_energy.toFixed(6)} Hartree</span>
        </div>
        <div class="result-item">
            <span class="label">총 에너지 (eV)</span>
            <span class="value">${results.total_energy_eV.toFixed(4)} eV</span>
        </div>
        <div class="result-item">
            <span class="label">전자 수</span>
            <span class="value">${results.num_electrons}</span>
        </div>
    `;

    // Orbital results
    const orbitalDiv = document.getElementById('orbital-results');
    if (results.homo_energy && results.lumo_energy) {
        orbitalDiv.innerHTML = `
            <div class="result-item">
                <span class="label">HOMO 에너지</span>
                <span class="value">${results.homo_energy.toFixed(4)} Hartree</span>
            </div>
            <div class="result-item">
                <span class="label">LUMO 에너지</span>
                <span class="value">${results.lumo_energy.toFixed(4)} Hartree</span>
            </div>
            <div class="result-item">
                <span class="label">HOMO-LUMO 갭</span>
                <span class="value">${results.homo_lumo_gap.toFixed(4)} Hartree</span>
            </div>
            <div class="result-item">
                <span class="label">HOMO-LUMO 갭 (eV)</span>
                <span class="value">${results.homo_lumo_gap_eV.toFixed(4)} eV</span>
            </div>
        `;
    } else {
        orbitalDiv.innerHTML = '<p class="placeholder">오비탈 정보 없음</p>';
    }

    // Electric properties
    const electricDiv = document.getElementById('electric-results');
    electricDiv.innerHTML = `
        <div class="result-item">
            <span class="label">쌍극자 모멘트 (X)</span>
            <span class="value">${results.dipole_moment.x.toFixed(4)} Debye</span>
        </div>
        <div class="result-item">
            <span class="label">쌍극자 모멘트 (Y)</span>
            <span class="value">${results.dipole_moment.y.toFixed(4)} Debye</span>
        </div>
        <div class="result-item">
            <span class="label">쌍극자 모멘트 (Z)</span>
            <span class="value">${results.dipole_moment.z.toFixed(4)} Debye</span>
        </div>
        <div class="result-item">
            <span class="label">쌍극자 모멘트 (크기)</span>
            <span class="value">${results.dipole_moment.magnitude.toFixed(4)} Debye</span>
        </div>
    `;
}

// Display charge distribution
function displayChargeDistribution(charges) {
    const chargeDiv = document.getElementById('charge-list');

    if (!charges || charges.length === 0) {
        chargeDiv.innerHTML = '<p class="placeholder">전하 분포 정보 없음</p>';
        return;
    }

    chargeDiv.innerHTML = '';

    charges.forEach(chargeData => {
        const chargeItem = document.createElement('div');
        chargeItem.className = 'charge-item';

        const charge = chargeData.charge;
        let chargeClass = 'charge-neutral';
        if (charge > 0.1) chargeClass = 'charge-positive';
        else if (charge < -0.1) chargeClass = 'charge-negative';

        chargeItem.innerHTML = `
            <span class="atom-info">${chargeData.atom}${chargeData.index}</span>
            <span class="charge-value ${chargeClass}">${charge.toFixed(4)} e</span>
        `;

        chargeDiv.appendChild(chargeItem);
    });
}

// Reset quantum view
function resetQuantumView() {
    if (quantumViewer && currentQuantumData) {
        quantumViewer.zoomTo();
        quantumViewer.render();
    }
}

// Toggle atom labels
function toggleLabels() {
    if (!quantumViewer || !currentQuantumData) return;

    showingLabels = !showingLabels;

    if (showingLabels) {
        quantumViewer.addPropertyLabels("index", {}, {
            fontColor: 'white',
            fontSize: 14,
            showBackground: true,
            backgroundColor: 'black'
        });
    } else {
        quantumViewer.removeAllLabels();
    }

    quantumViewer.render();
}

// Toggle charge labels
function toggleCharges() {
    if (!quantumViewer || !currentQuantumData) return;

    showingCharges = !showingCharges;

    if (showingCharges && currentQuantumData.quantum_results.mulliken_charges) {
        // Create charge labels
        const charges = currentQuantumData.quantum_results.mulliken_charges;
        quantumViewer.removeAllLabels();

        charges.forEach(chargeData => {
            quantumViewer.addLabel(chargeData.charge.toFixed(2), {
                index: chargeData.index
            }, {
                fontColor: chargeData.charge > 0 ? 'red' : 'blue',
                fontSize: 12,
                showBackground: true,
                backgroundColor: 'white'
            });
        });
    } else {
        quantumViewer.removeAllLabels();
    }

    quantumViewer.render();
}

// Load example molecule
function loadExample(smiles, name) {
    // Switch to quantum tab
    const quantumTab = document.querySelector('.tab-button:nth-child(2)');
    quantumTab.click();

    // Set SMILES input
    document.getElementById('smiles-input').value = smiles;

    // Optional: Auto-calculate
    // calculateQuantum();
}

// Show quantum error
function showQuantumError(message) {
    const errorDiv = document.getElementById('quantum-error');
    errorDiv.textContent = message;
    errorDiv.classList.remove('hidden');

    setTimeout(() => {
        errorDiv.classList.add('hidden');
    }, 5000);
}

// Initialize on page load
document.addEventListener('DOMContentLoaded', () => {
    initViewer();

    // Allow Enter key to load PDB
    document.getElementById('pdb-input').addEventListener('keypress', (e) => {
        if (e.key === 'Enter') {
            loadPDB();
        }
    });

    // Allow Enter key to calculate quantum
    document.getElementById('smiles-input').addEventListener('keypress', (e) => {
        if (e.key === 'Enter') {
            calculateQuantum();
        }
    });
});
