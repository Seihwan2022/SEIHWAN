let viewer;
let currentData = null;
let showingSurface = false;
let showingInteractions = false;
let showingImportance = false;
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
            displayXAIAnalysis(data.ligands[0]);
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

// Display XAI analysis results
function displayXAIAnalysis(ligand) {
    if (!ligand.xai_analysis) {
        return;
    }

    const xaiData = ligand.xai_analysis;

    // Display summary statistics
    displayXAISummary(xaiData.summary);

    // Display importance scores
    displayImportanceScores(xaiData.importance_scores);

    // Display explanations
    displayExplanations(xaiData.explanations);
}

// Display XAI summary
function displayXAISummary(summary) {
    const summaryDiv = document.getElementById('xai-summary');

    const html = `
        <div class="xai-summary-grid">
            <div class="xai-stat">
                <div class="stat-label">총 결합 부위 잔기</div>
                <div class="stat-value">${summary.total_residues}</div>
            </div>
            <div class="xai-stat critical">
                <div class="stat-label">핵심 잔기</div>
                <div class="stat-value">${summary.critical_residues}</div>
                <div class="stat-detail">(중요도 > 0.7)</div>
            </div>
            <div class="xai-stat significant">
                <div class="stat-label">주요 잔기</div>
                <div class="stat-value">${summary.significant_residues}</div>
                <div class="stat-detail">(중요도 0.4-0.7)</div>
            </div>
            <div class="xai-stat">
                <div class="stat-label">총 상호작용 수</div>
                <div class="stat-value">${summary.total_interactions}</div>
            </div>
        </div>

        <div class="top-residues">
            <h3>Top 5 핵심 잔기</h3>
            ${summary.top_residues.map((res, idx) => `
                <div class="top-residue-item">
                    <span class="rank">#${idx + 1}</span>
                    <span class="residue-name">${res.residue}</span>
                    <span class="importance-badge" style="background-color: ${getImportanceColor(res.importance)}">
                        ${res.importance.toFixed(3)}
                    </span>
                    <span class="energy-value">ΔE: ${res.energy.toFixed(2)}</span>
                    <span class="interaction-count">${res.interactions}개 상호작용</span>
                </div>
            `).join('')}
        </div>
    `;

    summaryDiv.innerHTML = html;
}

// Display importance scores
function displayImportanceScores(scores) {
    const importanceList = document.getElementById('importance-list');

    if (!scores || scores.length === 0) {
        importanceList.innerHTML = '<p class="placeholder">중요도 점수를 계산할 수 없습니다</p>';
        return;
    }

    // Sort by importance (descending)
    const sortedScores = [...scores].sort((a, b) => b.importance - a.importance);

    const html = `
        <div class="importance-table">
            <div class="table-header">
                <div>잔기</div>
                <div>중요도</div>
                <div>에너지</div>
                <div>거리</div>
                <div>상호작용</div>
            </div>
            ${sortedScores.map(score => `
                <div class="table-row" onclick="highlightResidue('${score.chain}', ${score.resnum})">
                    <div class="residue-cell">
                        <strong>${score.resname}${score.resnum}</strong>
                        <span class="chain-label">${score.chain}</span>
                    </div>
                    <div class="importance-cell">
                        <div class="importance-bar-container">
                            <div class="importance-bar" style="width: ${score.importance * 100}%; background-color: ${getImportanceColor(score.importance)}"></div>
                        </div>
                        <span class="importance-text">${score.importance.toFixed(3)}</span>
                    </div>
                    <div class="energy-cell">${score.energy.toFixed(2)}</div>
                    <div class="distance-cell">${score.distance.toFixed(2)} Å</div>
                    <div class="interaction-cell">${score.n_interactions}</div>
                </div>
            `).join('')}
        </div>
    `;

    importanceList.innerHTML = html;
}

// Display explanations
function displayExplanations(explanations) {
    const explanationList = document.getElementById('explanation-list');

    if (!explanations || explanations.length === 0) {
        explanationList.innerHTML = '<p class="placeholder">설명을 생성할 수 없습니다</p>';
        return;
    }

    // Sort by importance (descending)
    const sortedExplanations = [...explanations].sort((a, b) => b.importance_score - a.importance_score);

    // Show top 10 explanations
    const topExplanations = sortedExplanations.slice(0, 10);

    const html = topExplanations.map(explanation => `
        <div class="explanation-card">
            <div class="explanation-header">
                <h3>${explanation.residue}</h3>
                <span class="importance-badge" style="background-color: ${getImportanceColor(explanation.importance_score)}">
                    ${explanation.importance_score.toFixed(3)}
                </span>
            </div>
            <div class="explanation-summary">
                ${explanation.summary}
            </div>
            <div class="key-factors">
                <h4>주요 요인:</h4>
                <ul>
                    ${explanation.key_factors.map(factor => `<li>${factor}</li>`).join('')}
                </ul>
            </div>
            ${explanation.interactions_detail.length > 0 ? `
                <div class="interaction-details">
                    <h4>상호작용 상세:</h4>
                    ${explanation.interactions_detail.map(detail => `
                        <div class="interaction-detail-item">
                            <span class="interaction-type">${detail.type}</span>
                            <span class="interaction-count">× ${detail.count}</span>
                            <span class="interaction-importance ${detail.importance.toLowerCase()}">${detail.importance}</span>
                        </div>
                    `).join('')}
                </div>
            ` : ''}
            <div class="recommendation">
                <strong>권장사항:</strong> ${explanation.recommendation}
            </div>
        </div>
    `).join('');

    explanationList.innerHTML = html;
}

// Get color based on importance score
function getImportanceColor(importance) {
    if (importance > 0.7) {
        // Critical: Red gradient
        const intensity = Math.min(1, (importance - 0.7) / 0.3);
        return `rgb(${255}, ${Math.floor(69 * (1 - intensity))}, ${Math.floor(58 * (1 - intensity))})`;
    } else if (importance > 0.4) {
        // Significant: Orange gradient
        const intensity = (importance - 0.4) / 0.3;
        return `rgb(255, ${Math.floor(165 + 90 * (1 - intensity))}, 0)`;
    } else {
        // Moderate: Yellow to green gradient
        const intensity = importance / 0.4;
        return `rgb(${Math.floor(255 - 155 * intensity)}, ${Math.floor(200 + 55 * intensity)}, 0)`;
    }
}

// Highlight specific residue
function highlightResidue(chain, resnum) {
    if (!viewer || !currentData) return;

    // Reset all styles
    displayStructure(currentData);

    // Highlight selected residue
    viewer.addStyle({
        chain: chain,
        resi: resnum
    }, {
        stick: {
            color: 'magenta',
            radius: 0.3
        },
        sphere: {
            color: 'magenta',
            radius: 0.5
        }
    });

    // Zoom to residue
    viewer.zoomTo({
        chain: chain,
        resi: resnum
    });

    viewer.render();
}

// Toggle importance visualization
function toggleImportanceVisualization() {
    if (!viewer || !currentData || !currentData.ligands || currentData.ligands.length === 0) return;

    showingImportance = !showingImportance;
    const ligand = currentData.ligands[currentLigandIndex];

    if (showingImportance && ligand.xai_analysis) {
        // Reset structure
        viewer.clear();
        viewer.addModel(currentData.pdb_content, "pdb");

        // Style protein as cartoon
        viewer.setStyle({}, {
            cartoon: {
                color: 'lightgray',
                opacity: 0.3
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

        // Color binding site residues by importance
        const scores = ligand.xai_analysis.importance_scores;
        scores.forEach(score => {
            const color = getImportanceColor(score.importance);
            viewer.addStyle({
                chain: score.chain,
                resi: score.resnum
            }, {
                stick: {
                    color: color,
                    radius: 0.25
                },
                sphere: {
                    color: color,
                    radius: 0.3
                }
            });
        });

        viewer.render();
    } else {
        // Restore normal view
        displayStructure(currentData);
        if (ligand) {
            highlightBindingSite(ligand);
        }
    }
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
