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
    // Hide all tabs
    document.querySelectorAll('.tab-content').forEach(tab => {
        tab.classList.remove('active');
    });

    // Remove active class from all buttons
    document.querySelectorAll('.tab-btn').forEach(btn => {
        btn.classList.remove('active');
    });

    // Show selected tab
    document.getElementById(`${tabName}-tab`).classList.add('active');

    // Set active button
    event.target.classList.add('active');
}

// Load example drug
function loadExample(smiles, name) {
    document.getElementById('smiles-input').value = smiles;
    predictMetabolism();
}

// Predict drug metabolism
async function predictMetabolism() {
    const smilesInput = document.getElementById('smiles-input');
    const smiles = smilesInput.value.trim();
    const includePhaseII = document.getElementById('include-phase-ii').checked;

    if (!smiles) {
        showMetabolismError('SMILES 문자열을 입력하세요');
        return;
    }

    // Show loading
    document.getElementById('metabolism-loading').classList.remove('hidden');
    document.getElementById('metabolism-error').classList.add('hidden');

    // Hide all result sections
    hideMetabolismResults();

    try {
        const response = await fetch('/api/predict_metabolism', {
            method: 'POST',
            headers: {
                'Content-Type': 'application/json',
            },
            body: JSON.stringify({
                smiles: smiles,
                include_phase_ii: includePhaseII
            })
        });

        const data = await response.json();

        if (!response.ok) {
            throw new Error(data.error || '대사 예측에 실패했습니다');
        }

        displayMetabolismResults(data);

        // Also predict SOM
        predictSOM(smiles);

    } catch (error) {
        showMetabolismError(error.message);
    } finally {
        document.getElementById('metabolism-loading').classList.add('hidden');
    }
}

// Predict Sites of Metabolism
async function predictSOM(smiles) {
    try {
        const response = await fetch('/api/predict_som', {
            method: 'POST',
            headers: {
                'Content-Type': 'application/json',
            },
            body: JSON.stringify({ smiles: smiles })
        });

        const data = await response.json();

        if (response.ok) {
            displaySOMResults(data);
        }
    } catch (error) {
        console.error('SOM prediction failed:', error);
    }
}

// Display metabolism results
function displayMetabolismResults(data) {
    // Display parent drug
    displayParentDrug(data);

    // Display CYP450 substrates
    displayCYP450Substrates(data.cyp450_substrate);

    // Display metabolic stability
    displayMetabolicStability(data.metabolic_stability);

    // Display Phase I metabolites
    if (data.phase_i_metabolites && data.phase_i_metabolites.length > 0) {
        displayMetabolites(data.phase_i_metabolites, 'phase-i');
    }

    // Display Phase II metabolites
    if (data.phase_ii_metabolites && data.phase_ii_metabolites.length > 0) {
        displayMetabolites(data.phase_ii_metabolites, 'phase-ii');
    }
}

// Display parent drug information
function displayParentDrug(data) {
    document.getElementById('parent-drug').style.display = 'block';
    document.getElementById('parent-image').src = data.parent_image;

    const propertiesDiv = document.getElementById('parent-properties');
    const props = data.molecular_properties;

    propertiesDiv.innerHTML = `
        <div class="property-item">
            <span class="property-label">분자량</span>
            <span class="property-value">${props.molecular_weight} g/mol</span>
        </div>
        <div class="property-item">
            <span class="property-label">LogP</span>
            <span class="property-value">${props.logp}</span>
        </div>
        <div class="property-item">
            <span class="property-label">H-결합 공여체</span>
            <span class="property-value">${props.h_bond_donors}</span>
        </div>
        <div class="property-item">
            <span class="property-label">H-결합 수용체</span>
            <span class="property-value">${props.h_bond_acceptors}</span>
        </div>
        <div class="property-item">
            <span class="property-label">회전 가능 결합</span>
            <span class="property-value">${props.rotatable_bonds}</span>
        </div>
        <div class="property-item">
            <span class="property-label">방향족 고리</span>
            <span class="property-value">${props.aromatic_rings}</span>
        </div>
        <div class="property-item">
            <span class="property-label">TPSA</span>
            <span class="property-value">${props.tpsa} Ų</span>
        </div>
        <div class="property-item">
            <span class="property-label">Fraction Csp3</span>
            <span class="property-value">${props.fraction_csp3}</span>
        </div>
    `;
}

// Display CYP450 substrate predictions
function displayCYP450Substrates(substrates) {
    document.getElementById('cyp450-prediction').style.display = 'block';
    const substratesDiv = document.getElementById('cyp450-substrates');

    substratesDiv.innerHTML = '';

    Object.entries(substrates).forEach(([enzyme, info]) => {
        const card = document.createElement('div');
        card.className = 'substrate-card';

        const preferenceClass = `preference-${info.preference}`;

        card.innerHTML = `
            <h3>${enzyme}</h3>
            <div class="probability-bar">
                <div class="probability-fill" style="width: ${info.probability * 100}%"></div>
            </div>
            <p><strong>${(info.probability * 100).toFixed(0)}%</strong></p>
            <span class="preference-badge ${preferenceClass}">${info.preference.toUpperCase()}</span>
        `;

        substratesDiv.appendChild(card);
    });
}

// Display metabolic stability
function displayMetabolicStability(stability) {
    document.getElementById('stability-prediction').style.display = 'block';
    const stabilityDiv = document.getElementById('stability-info');

    const categoryColors = {
        'high': '#2b8a3e',
        'medium': '#e67700',
        'low': '#c92a2a'
    };

    const color = categoryColors[stability.category];

    stabilityDiv.innerHTML = `
        <div class="stability-score">
            <div class="score-circle" style="border-color: ${color}; color: ${color};">
                ${stability.score}
            </div>
        </div>
        <div class="stability-info">
            <p><strong>안정성 범주:</strong> ${stability.category.toUpperCase()}</p>
            <p><strong>설명:</strong> ${stability.description}</p>
            <p><strong>예상 반감기:</strong> ${stability.predicted_half_life}</p>
        </div>
    `;
}

// Display metabolites
function displayMetabolites(metabolites, phase) {
    const sectionId = `${phase}-section`;
    const metabolitesId = `${phase}-metabolites`;

    document.getElementById(sectionId).style.display = 'block';
    const metabolitesDiv = document.getElementById(metabolitesId);

    metabolitesDiv.innerHTML = '';

    metabolites.forEach((metabolite, index) => {
        const card = document.createElement('div');
        card.className = 'metabolite-card';

        const enzymes = metabolite.enzyme.split(',').map(e => e.trim());
        const enzymeBadges = enzymes.map(e =>
            `<span class="enzyme-badge">${e}</span>`
        ).join('');

        card.innerHTML = `
            <img src="${metabolite.image}" alt="${metabolite.reaction_name}">
            <div class="metabolite-info">
                <h4>${metabolite.reaction_name}</h4>
                <p><strong>효소:</strong> ${enzymeBadges}</p>
                <p><strong>설명:</strong> ${metabolite.description}</p>
                <div class="smiles-text">${metabolite.smiles}</div>
            </div>
        `;

        metabolitesDiv.appendChild(card);
    });
}

// Display SOM results
function displaySOMResults(data) {
    if (!data.som_sites || data.som_sites.length === 0) {
        return;
    }

    document.getElementById('som-section').style.display = 'block';
    document.getElementById('som-image').src = data.highlighted_image;

    const somList = document.getElementById('som-sites');
    somList.innerHTML = '<h3>대사 사이트 상세 정보</h3>';

    data.som_sites.slice(0, 10).forEach((site, index) => {
        const item = document.createElement('div');
        item.className = 'som-item';

        item.innerHTML = `
            <span class="som-score">스코어: ${site.score}</span>
            <strong>${site.reaction_type}</strong>
            <p><strong>효소:</strong> ${site.enzyme}</p>
            <p><strong>설명:</strong> ${site.description}</p>
            <p><strong>원자 인덱스:</strong> ${site.atom_indices.join(', ')}</p>
        `;

        somList.appendChild(item);
    });
}

// Hide all metabolism results
function hideMetabolismResults() {
    document.getElementById('parent-drug').style.display = 'none';
    document.getElementById('cyp450-prediction').style.display = 'none';
    document.getElementById('stability-prediction').style.display = 'none';
    document.getElementById('phase-i-section').style.display = 'none';
    document.getElementById('phase-ii-section').style.display = 'none';
    document.getElementById('som-section').style.display = 'none';
}

// Show metabolism error message
function showMetabolismError(message) {
    const errorDiv = document.getElementById('metabolism-error');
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

    // Allow Enter key to predict metabolism
    document.getElementById('smiles-input').addEventListener('keypress', (e) => {
        if (e.key === 'Enter') {
            predictMetabolism();
        }
    });
});
