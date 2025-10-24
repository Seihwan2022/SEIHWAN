let viewer;
let currentData = null;
let showingSurface = false;
let showingInteractions = false;
let currentLigandIndex = 0;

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
    currentLigandIndex = index;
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

// Predict binding affinity
async function predictAffinity(method = 'hybrid') {
    if (!currentData || !currentData.ligands || currentData.ligands.length === 0) {
        showError('먼저 PDB 구조를 로드하고 리간드를 선택하세요');
        return;
    }

    const pdbId = document.getElementById('pdb-input').value.trim().toUpperCase();
    const predictionLoading = document.getElementById('prediction-loading');
    const predictionResults = document.getElementById('prediction-results');

    predictionLoading.classList.remove('hidden');
    predictionResults.innerHTML = '<p class="placeholder">예측 중...</p>';

    try {
        const response = await fetch('/api/predict_affinity', {
            method: 'POST',
            headers: {
                'Content-Type': 'application/json',
            },
            body: JSON.stringify({
                pdb_id: pdbId,
                ligand_index: currentLigandIndex,
                method: method
            })
        });

        const result = await response.json();

        if (!response.ok) {
            throw new Error(result.error || '예측 실패');
        }

        displayPredictionResults(result, method);

    } catch (error) {
        predictionResults.innerHTML = `<p class="error">오류: ${error.message}</p>`;
    } finally {
        predictionLoading.classList.add('hidden');
    }
}

// Display prediction results
function displayPredictionResults(result, method) {
    const predictionResults = document.getElementById('prediction-results');
    let html = '<div class="prediction-result">';

    if (method === 'consensus') {
        // Display consensus results
        html += `
            <div class="result-card primary">
                <h3>🎯 컨센서스 예측</h3>
                <div class="metric-row">
                    <span class="metric-label">ΔG (결합 자유 에너지):</span>
                    <span class="metric-value">${result.consensus_dG} kcal/mol</span>
                </div>
                <div class="metric-row">
                    <span class="metric-label">Kd (해리 상수):</span>
                    <span class="metric-value">${result.consensus_Kd_nM.toFixed(2)} nM</span>
                </div>
                <div class="metric-row">
                    <span class="metric-label">방법 간 일치도:</span>
                    <span class="metric-value">${result.agreement_score}%</span>
                </div>
            </div>
        `;

        // Show hybrid method details
        const hybrid = result.methods.hybrid;
        html += `
            <div class="result-card">
                <h4>🤖 하이브리드 모델 (FEP + AI)</h4>
                <div class="metric-row">
                    <span class="metric-label">ΔG:</span>
                    <span class="metric-value">${hybrid.hybrid_dG} kcal/mol</span>
                </div>
                <div class="metric-row">
                    <span class="metric-label">Kd:</span>
                    <span class="metric-value">${hybrid.hybrid_Kd_nM.toFixed(2)} nM</span>
                </div>
                <div class="metric-row">
                    <span class="metric-label">pKd:</span>
                    <span class="metric-value">${hybrid.hybrid_pKd}</span>
                </div>
                <div class="metric-row">
                    <span class="metric-label">신뢰도:</span>
                    <span class="metric-value confidence-${getConfidenceClass(hybrid.confidence)}">${hybrid.confidence}%</span>
                </div>
            </div>
        `;

        // Show empirical score
        const empirical = result.methods.empirical;
        html += `
            <div class="result-card">
                <h4>📊 경험적 스코어링</h4>
                <div class="metric-row">
                    <span class="metric-label">ΔG:</span>
                    <span class="metric-value">${empirical.estimated_dG} kcal/mol</span>
                </div>
                <div class="metric-row">
                    <span class="metric-label">Kd:</span>
                    <span class="metric-value">${empirical.estimated_Kd_nM.toFixed(2)} nM</span>
                </div>
            </div>
        `;

    } else if (method === 'hybrid') {
        // Display hybrid results with components
        html += `
            <div class="result-card primary">
                <h3>🤖 하이브리드 예측 (FEP + AI)</h3>
                <div class="metric-row">
                    <span class="metric-label">ΔG (결합 자유 에너지):</span>
                    <span class="metric-value">${result.methods.hybrid.hybrid_dG} kcal/mol</span>
                </div>
                <div class="metric-row">
                    <span class="metric-label">Kd (해리 상수):</span>
                    <span class="metric-value">${result.methods.hybrid.hybrid_Kd_nM.toFixed(2)} nM</span>
                </div>
                <div class="metric-row">
                    <span class="metric-label">pKd:</span>
                    <span class="metric-value">${result.methods.hybrid.hybrid_pKd}</span>
                </div>
                <div class="metric-row">
                    <span class="metric-label">불확실성:</span>
                    <span class="metric-value">±${result.methods.hybrid.uncertainty} kcal/mol</span>
                </div>
                <div class="metric-row">
                    <span class="metric-label">신뢰도:</span>
                    <span class="metric-value confidence-${getConfidenceClass(result.methods.hybrid.confidence)}">${result.methods.hybrid.confidence}%</span>
                </div>
            </div>
        `;

        // Show explanation if available
        if (result.explanation) {
            html += `
                <div class="result-card explanation">
                    <h4>📖 해석</h4>
                    <p><strong>${result.explanation.summary}</strong></p>
                    <p>${result.explanation.details}</p>
                    <p class="confidence-text">${result.explanation.confidence_text}</p>
                    <p>${result.explanation.reliability}</p>
                    ${result.explanation.model_agreement ? `<p>${result.explanation.model_agreement}</p>` : ''}
                </div>
            `;
        }

        // Show component breakdown
        const components = result.methods.hybrid.components;
        if (components) {
            html += `
                <div class="result-card">
                    <h4>🔬 구성 요소 분해</h4>
                    <div class="component-breakdown">
                        <div class="component">
                            <strong>FEP 계산</strong>
                            <div class="metric-row">
                                <span>ΔG: ${components.fep.dG} kcal/mol</span>
                            </div>
                            <div class="metric-row">
                                <span>가중치: ${(components.fep.weight * 100).toFixed(1)}%</span>
                            </div>
                        </div>
                        <div class="component">
                            <strong>AI 예측</strong>
                            <div class="metric-row">
                                <span>ΔG: ${components.ml.dG} kcal/mol</span>
                            </div>
                            <div class="metric-row">
                                <span>가중치: ${(components.ml.weight * 100).toFixed(1)}%</span>
                            </div>
                        </div>
                    </div>
                </div>
            `;

            // Show FEP energy details
            const fepDetails = components.fep.details;
            html += `
                <div class="result-card">
                    <h4>⚡ FEP 에너지 분해</h4>
                    <div class="energy-breakdown">
                        <div class="energy-item">van der Waals: ${fepDetails.E_vdw} kcal/mol</div>
                        <div class="energy-item">정전기: ${fepDetails.E_elec} kcal/mol</div>
                        <div class="energy-item">수소 결합: ${fepDetails.E_hbond} kcal/mol</div>
                        <div class="energy-item">용매화: ${fepDetails.G_solv} kcal/mol</div>
                        <div class="energy-item">입체 엔트로피: ${fepDetails.G_conf} kcal/mol</div>
                    </div>
                </div>
            `;
        }

    } else if (method === 'fep') {
        // Display FEP-only results
        html += `
            <div class="result-card primary">
                <h3>🧪 FEP (MM-GBSA) 예측</h3>
                <div class="metric-row">
                    <span class="metric-label">ΔG:</span>
                    <span class="metric-value">${result.delta_G_bind} kcal/mol</span>
                </div>
                <div class="metric-row">
                    <span class="metric-label">Kd:</span>
                    <span class="metric-value">${result.Kd_nM.toFixed(2)} nM</span>
                </div>
                <div class="metric-row">
                    <span class="metric-label">pKd:</span>
                    <span class="metric-value">${result.pKd}</span>
                </div>
            </div>
        `;

        html += `
            <div class="result-card">
                <h4>⚡ 에너지 분해</h4>
                <div class="energy-breakdown">
                    <div class="energy-item">van der Waals: ${result.delta_E_vdw} kcal/mol</div>
                    <div class="energy-item">정전기: ${result.delta_E_elec} kcal/mol</div>
                    <div class="energy-item">수소 결합: ${result.delta_E_hbond} kcal/mol</div>
                    <div class="energy-item">용매화: ${result.delta_G_solv} kcal/mol</div>
                    <div class="energy-item">입체 엔트로피: ${result.delta_G_conf} kcal/mol</div>
                </div>
            </div>
        `;

    } else if (method === 'ml') {
        // Display ML-only results
        html += `
            <div class="result-card primary">
                <h3>🤖 AI 예측</h3>
                <div class="metric-row">
                    <span class="metric-label">ΔG:</span>
                    <span class="metric-value">${result.hybrid_dG} kcal/mol</span>
                </div>
                <div class="metric-row">
                    <span class="metric-label">Kd:</span>
                    <span class="metric-value">${result.hybrid_Kd_nM.toFixed(2)} nM</span>
                </div>
                <div class="metric-row">
                    <span class="metric-label">pKd:</span>
                    <span class="metric-value">${result.hybrid_pKd}</span>
                </div>
                <div class="metric-row">
                    <span class="metric-label">신뢰도:</span>
                    <span class="metric-value">${result.confidence}%</span>
                </div>
            </div>
        `;
    }

    // Add interaction summary
    if (result.interaction_summary) {
        html += `
            <div class="result-card">
                <h4>🔗 상호작용 요약</h4>
                <div class="interaction-summary">
                    <div>수소 결합: ${result.interaction_summary.n_hbonds}개</div>
                    <div>소수성: ${result.interaction_summary.n_hydrophobic}개</div>
                    <div>π-π 스태킹: ${result.interaction_summary.n_pi_stacking}개</div>
                    <div>염다리: ${result.interaction_summary.n_salt_bridges}개</div>
                    <div>결합 부위 잔기: ${result.interaction_summary.n_binding_residues}개</div>
                </div>
            </div>
        `;
    }

    html += '</div>';
    predictionResults.innerHTML = html;
}

// Analyze energy decomposition
async function analyzeEnergy() {
    if (!currentData || !currentData.ligands || currentData.ligands.length === 0) {
        showError('먼저 PDB 구조를 로드하고 리간드를 선택하세요');
        return;
    }

    const pdbId = document.getElementById('pdb-input').value.trim().toUpperCase();
    const energyResults = document.getElementById('energy-results');

    energyResults.innerHTML = '<p class="placeholder">분석 중...</p>';

    try {
        const response = await fetch('/api/analyze_interactions', {
            method: 'POST',
            headers: {
                'Content-Type': 'application/json',
            },
            body: JSON.stringify({
                pdb_id: pdbId,
                ligand_index: currentLigandIndex
            })
        });

        const result = await response.json();

        if (!response.ok) {
            throw new Error(result.error || '분석 실패');
        }

        displayEnergyResults(result);

    } catch (error) {
        energyResults.innerHTML = `<p class="error">오류: ${error.message}</p>`;
    }
}

// Display energy analysis results
function displayEnergyResults(result) {
    const energyResults = document.getElementById('energy-results');

    let html = '<div class="energy-analysis">';

    html += `
        <div class="result-card">
            <h4>⚡ 에너지 분해 (FEP/MM-GBSA)</h4>
            <div class="energy-breakdown">
                <div class="energy-item ${result.energy_decomposition.van_der_waals < 0 ? 'favorable' : 'unfavorable'}">
                    van der Waals: <strong>${result.energy_decomposition.van_der_waals} kcal/mol</strong>
                </div>
                <div class="energy-item ${result.energy_decomposition.electrostatic < 0 ? 'favorable' : 'unfavorable'}">
                    정전기력: <strong>${result.energy_decomposition.electrostatic} kcal/mol</strong>
                </div>
                <div class="energy-item ${result.energy_decomposition.hydrogen_bonds < 0 ? 'favorable' : 'unfavorable'}">
                    수소 결합: <strong>${result.energy_decomposition.hydrogen_bonds} kcal/mol</strong>
                </div>
                <div class="energy-item ${result.energy_decomposition.solvation < 0 ? 'favorable' : 'unfavorable'}">
                    용매화 에너지: <strong>${result.energy_decomposition.solvation} kcal/mol</strong>
                </div>
                <div class="energy-item unfavorable">
                    입체 엔트로피 (-TΔS): <strong>${result.energy_decomposition.conformational_entropy} kcal/mol</strong>
                </div>
                <hr>
                <div class="energy-item total">
                    <strong>총 ΔG: ${result.energy_decomposition.total} kcal/mol</strong>
                </div>
            </div>
        </div>
    `;

    html += `
        <div class="result-card">
            <h4>📊 경험적 스코어</h4>
            <div class="metric-row">
                <span class="metric-label">추정 ΔG:</span>
                <span class="metric-value">${result.empirical_score.estimated_dG} kcal/mol</span>
            </div>
            <div class="metric-row">
                <span class="metric-label">추정 Kd:</span>
                <span class="metric-value">${result.empirical_score.estimated_Kd_nM.toFixed(2)} nM</span>
            </div>
        </div>
    `;

    html += `
        <div class="result-card">
            <h4>🔗 상호작용 통계</h4>
            <div class="interaction-summary">
                <div>수소 결합: ${result.summary.n_hbonds}개</div>
                <div>소수성 상호작용: ${result.summary.n_hydrophobic}개</div>
                <div>π-π 스태킹: ${result.summary.n_pi_stacking}개</div>
                <div>염다리: ${result.summary.n_salt_bridges}개</div>
                <div>결합 부위 잔기: ${result.summary.n_binding_residues}개</div>
            </div>
        </div>
    `;

    html += '</div>';
    energyResults.innerHTML = html;
}

// Get confidence class for styling
function getConfidenceClass(confidence) {
    if (confidence >= 80) return 'high';
    if (confidence >= 60) return 'medium';
    if (confidence >= 40) return 'low';
    return 'very-low';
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
