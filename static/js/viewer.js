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

// Tab switching
function switchTab(tabName) {
    // Update tab buttons
    document.querySelectorAll('.tab-btn').forEach(btn => {
        btn.classList.remove('active');
    });
    event.target.classList.add('active');

    // Update tab content
    document.querySelectorAll('.tab-content').forEach(content => {
        content.classList.remove('active');
    });
    document.getElementById(tabName + '-tab').classList.add('active');
}

// DTI/DTA Prediction functions
async function predictAffinity() {
    const smilesInput = document.getElementById('smiles-input').value.trim();
    const proteinInput = document.getElementById('protein-input').value.trim();

    if (!smilesInput || !proteinInput) {
        showPredictError('SMILES와 단백질 서열을 모두 입력해주세요');
        return;
    }

    // Show loading
    document.getElementById('predict-loading').classList.remove('hidden');
    document.getElementById('predict-error').classList.add('hidden');
    document.getElementById('predict-btn').disabled = true;

    try {
        const response = await fetch('/api/predict_affinity', {
            method: 'POST',
            headers: {
                'Content-Type': 'application/json',
            },
            body: JSON.stringify({
                smiles: smilesInput,
                protein_sequence: proteinInput
            })
        });

        const data = await response.json();

        if (!response.ok) {
            throw new Error(data.error || '예측에 실패했습니다');
        }

        displayPredictionResults(data);

    } catch (error) {
        showPredictError(error.message);
    } finally {
        document.getElementById('predict-loading').classList.add('hidden');
        document.getElementById('predict-btn').disabled = false;
    }
}

function displayPredictionResults(data) {
    const resultsDiv = document.getElementById('prediction-results');

    const html = `
        <div class="affinity-display">
            <h3>결합 친화도 예측</h3>
            <div class="affinity-value">${data.affinity}</div>
            <div class="affinity-unit">${data.affinity_unit}</div>
            <div class="binding-strength">${data.binding_strength}</div>
        </div>

        <h3 style="margin-bottom: 15px; color: #495057;">분자 특성</h3>
        <div class="properties-grid">
            <div class="property-card">
                <div class="label">분자량</div>
                <div class="value">${data.molecular_properties.molecular_weight || 'N/A'}</div>
            </div>
            <div class="property-card">
                <div class="label">LogP</div>
                <div class="value">${data.molecular_properties.logp || 'N/A'}</div>
            </div>
            <div class="property-card">
                <div class="label">TPSA</div>
                <div class="value">${data.molecular_properties.tpsa || 'N/A'}</div>
            </div>
            <div class="property-card">
                <div class="label">수소결합 수용체</div>
                <div class="value">${data.molecular_properties.num_hba || 'N/A'}</div>
            </div>
            <div class="property-card">
                <div class="label">수소결합 공여체</div>
                <div class="value">${data.molecular_properties.num_hbd || 'N/A'}</div>
            </div>
            <div class="property-card">
                <div class="label">약물 유사성 (QED)</div>
                <div class="value">${data.molecular_properties.qed || 'N/A'}</div>
            </div>
        </div>

        <div class="notes-section">
            <h4>참고 사항</h4>
            <p><strong>pKd 설명:</strong> ${data.notes.pKd_explanation}</p>
            <p><strong>해석:</strong> ${data.notes.interpretation}</p>
            <p><strong>일반적인 범위:</strong> ${data.notes.typical_range}</p>
        </div>

        <div style="margin-top: 20px; padding: 15px; background: #f8f9fa; border-radius: 8px;">
            <p style="font-size: 0.9em; color: #6c757d; margin-bottom: 8px;">
                <strong>정규화 SMILES:</strong> <code style="background: white; padding: 4px 8px; border-radius: 4px;">${data.canonical_smiles}</code>
            </p>
            <p style="font-size: 0.9em; color: #6c757d;">
                <strong>단백질 길이:</strong> ${data.protein_length} 아미노산
            </p>
        </div>
    `;

    resultsDiv.innerHTML = html;
}

function loadExample() {
    // Example: Aspirin and COX-2 protein sequence (partial)
    const exampleSMILES = 'CC(=O)Oc1ccccc1C(=O)O';  // Aspirin
    const exampleProtein = 'MLARALLLCAVLALSHTANPCCSHPCQNRGVCMSVGFDQYKCDCTRTGFYGENCSTPEFLTRIKLFLKPTPNTVHYILTHFKGFWNVVNNIPFLRNAIMSYVLTSRSHLIDSPPTYNADYGYKSWEAFSNLSYYTRALPPVPDDCPTPLGVKGKKQLPDSNEIVEKLLLRRKFIPD';  // COX-2 partial sequence

    document.getElementById('smiles-input').value = exampleSMILES;
    document.getElementById('protein-input').value = exampleProtein;
}

function showPredictError(message) {
    const errorDiv = document.getElementById('predict-error');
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
});
