// Peptide Analysis JavaScript

let viewer = null;
let currentStructure = null;
let charts = {};

// Initialize 3DMol viewer
function initViewer() {
    const element = document.getElementById('structure-viewer');
    const config = { backgroundColor: 'black' };
    viewer = $3Dmol.createViewer(element, config);
}

// Tab switching
function switchTab(tabName) {
    // Hide all tabs
    document.querySelectorAll('.tab-content').forEach(tab => {
        tab.classList.remove('active');
    });
    document.querySelectorAll('.tab-btn').forEach(btn => {
        btn.classList.remove('active');
    });

    // Show selected tab
    document.getElementById(`${tabName}-tab`).classList.add('active');
    event.target.classList.add('active');
}

// Fill example sequence
function fillSequence(sequence) {
    document.getElementById('sequence-input').value = sequence;
}

// Main analysis function
async function analyzePeptide() {
    const sequence = document.getElementById('sequence-input').value.trim().toUpperCase();
    const useESM = document.getElementById('use-esm').checked;

    if (!sequence) {
        showError('서열을 입력하세요');
        return;
    }

    // Validate sequence
    const validAA = /^[ACDEFGHIKLMNPQRSTVWY]+$/;
    if (!validAA.test(sequence)) {
        showError('유효하지 않은 아미노산 서열입니다');
        return;
    }

    showLoading(true);
    hideError();

    try {
        const response = await fetch('/api/full_analysis', {
            method: 'POST',
            headers: { 'Content-Type': 'application/json' },
            body: JSON.stringify({
                sequence: sequence,
                use_esm: useESM,
                n_md_steps: 50
            })
        });

        const data = await response.json();

        if (!response.ok) {
            throw new Error(data.error || '분석 실패');
        }

        // Display results
        displayStructure(data.structure_prediction);
        displaySequenceProperties(data.sequence_analysis);
        displayMDResults(data.molecular_dynamics);
        displayMutationSuggestions(data.mutation_suggestions);

        showLoading(false);

    } catch (error) {
        showError(error.message);
        showLoading(false);
    }
}

// Display 3D structure
function displayStructure(structureData) {
    if (!viewer) initViewer();

    viewer.clear();

    if (structureData.pdb_content) {
        viewer.addModel(structureData.pdb_content, 'pdb');

        // Style protein
        viewer.setStyle({}, {
            cartoon: { color: 'spectrum' },
            stick: { radius: 0.2 }
        });

        viewer.zoomTo();
        viewer.render();

        currentStructure = structureData.pdb_content;

        // Update method info
        document.getElementById('prediction-method').textContent =
            `예측 방법: ${structureData.metadata.method} (신뢰도: ${structureData.metadata.confidence})`;
    }
}

// Display sequence properties
function displaySequenceProperties(analysis) {
    const container = document.getElementById('sequence-properties');

    const html = `
        <div class="property-item">
            <strong>서열 길이:</strong> ${analysis.length} 잔기
        </div>
        <div class="property-item">
            <strong>안정성 점수:</strong> ${analysis.stability_score.toFixed(3)}
            <span class="badge ${getScoreBadge(analysis.stability_score)}">
                ${getScoreLabel(analysis.stability_score)}
            </span>
        </div>
        <div class="property-item">
            <strong>소수성 모멘트:</strong> ${analysis.hydrophobic_moment.toFixed(3)}
        </div>
        <div class="property-item">
            <strong>소수성 잔기:</strong> ${analysis.hydrophobic_residues}
            (${(analysis.hydrophobic_residues / analysis.length * 100).toFixed(1)}%)
        </div>
        <div class="property-item">
            <strong>전하 잔기:</strong> ${analysis.charged_residues}
        </div>
        <div class="property-item">
            <strong>순 전하:</strong> ${analysis.net_charge > 0 ? '+' : ''}${analysis.net_charge}
        </div>
        <div class="property-item">
            <strong>예측 2차 구조:</strong> ${analysis.secondary_structure.predicted_structure}
            <br>
            <small>헬릭스 성향: ${analysis.secondary_structure.helix_propensity.toFixed(3)},
            시트 성향: ${analysis.secondary_structure.sheet_propensity.toFixed(3)}</small>
        </div>
        <div class="property-item">
            <strong>응집 위험도:</strong>
            <span class="badge ${analysis.aggregation_propensity.risk === 'high' ? 'low' :
                                analysis.aggregation_propensity.risk === 'low' ? 'high' : 'medium'}">
                ${analysis.aggregation_propensity.risk}
            </span>
            (최대 소수성 클러스터: ${analysis.aggregation_propensity.max_hydrophobic_cluster})
        </div>
        <div class="property-item">
            <strong>세포 투과력:</strong> ${analysis.therapeutic_score.cell_penetration.toFixed(3)}
        </div>
        <div class="property-item">
            <strong>단백질분해 안정성:</strong> ${analysis.therapeutic_score.proteolytic_stability.toFixed(3)}
        </div>
        <div class="property-item">
            <strong>치료 효과 점수:</strong> ${analysis.therapeutic_score.overall.toFixed(3)}
            <span class="badge ${getScoreBadge(analysis.therapeutic_score.overall)}">
                ${getScoreLabel(analysis.therapeutic_score.overall)}
            </span>
        </div>
    `;

    container.innerHTML = html;
}

// Display MD results
function displayMDResults(mdData) {
    // Energy chart
    displayEnergyChart(mdData);

    // Energy stats
    const energyStats = document.getElementById('energy-stats');
    energyStats.innerHTML = `
        <div class="stat-item">
            <strong>초기 에너지:</strong> ${mdData.initial_energy.total} kcal/mol
        </div>
        <div class="stat-item">
            <strong>최소화 후 에너지:</strong> ${mdData.minimized_energy.total} kcal/mol
        </div>
        <div class="stat-item">
            <strong>최종 에너지:</strong> ${mdData.final_energy.total} kcal/mol
        </div>
        <div class="stat-item">
            <strong>에너지 변화:</strong> ${(mdData.final_energy.total - mdData.initial_energy.total).toFixed(2)} kcal/mol
        </div>
    `;

    // Stability metrics
    displayStabilityChart(mdData);

    const stabilityStats = document.getElementById('stability-stats');
    stabilityStats.innerHTML = `
        <div class="stat-item">
            <strong>평균 RMSD:</strong> ${mdData.mean_rmsd} Å
        </div>
        <div class="stat-item">
            <strong>평균 RMSF:</strong> ${mdData.mean_rmsf} Å
        </div>
        <div class="stat-item">
            <strong>평균 회전반경:</strong> ${mdData.mean_rg} Å
        </div>
        <div class="stat-item">
            <strong>시뮬레이션 단계:</strong> ${mdData.n_steps}
        </div>
        <div class="stat-item">
            <strong>온도:</strong> ${mdData.temperature} K
        </div>
    `;

    // RMSF chart
    displayRMSFChart(mdData);
}

// Display energy chart
function displayEnergyChart(mdData) {
    const ctx = document.getElementById('energy-chart').getContext('2d');

    if (charts.energy) charts.energy.destroy();

    const data = {
        labels: mdData.energy_trajectory.map((_, i) => i),
        datasets: [{
            label: 'Total Energy (kcal/mol)',
            data: mdData.energy_trajectory,
            borderColor: 'rgb(102, 126, 234)',
            backgroundColor: 'rgba(102, 126, 234, 0.1)',
            tension: 0.1
        }]
    };

    charts.energy = new Chart(ctx, {
        type: 'line',
        data: data,
        options: {
            responsive: true,
            maintainAspectRatio: true,
            plugins: {
                legend: { display: true },
                title: { display: false }
            },
            scales: {
                y: { title: { display: true, text: 'Energy (kcal/mol)' } },
                x: { title: { display: true, text: 'MD Step' } }
            }
        }
    });
}

// Display stability chart
function displayStabilityChart(mdData) {
    const ctx = document.getElementById('stability-chart').getContext('2d');

    if (charts.stability) charts.stability.destroy();

    const data = {
        labels: mdData.rmsd_trajectory.map((_, i) => i * Math.floor(mdData.n_steps / mdData.rmsd_trajectory.length)),
        datasets: [
            {
                label: 'RMSD (Å)',
                data: mdData.rmsd_trajectory,
                borderColor: 'rgb(255, 99, 132)',
                backgroundColor: 'rgba(255, 99, 132, 0.1)',
                yAxisID: 'y',
            },
            {
                label: 'Radius of Gyration (Å)',
                data: mdData.radius_of_gyration,
                borderColor: 'rgb(75, 192, 192)',
                backgroundColor: 'rgba(75, 192, 192, 0.1)',
                yAxisID: 'y',
            }
        ]
    };

    charts.stability = new Chart(ctx, {
        type: 'line',
        data: data,
        options: {
            responsive: true,
            maintainAspectRatio: true,
            plugins: {
                legend: { display: true },
                title: { display: false }
            },
            scales: {
                y: { title: { display: true, text: 'Distance (Å)' } },
                x: { title: { display: true, text: 'MD Step' } }
            }
        }
    });
}

// Display RMSF chart
function displayRMSFChart(mdData) {
    const ctx = document.getElementById('rmsf-chart').getContext('2d');

    if (charts.rmsf) charts.rmsf.destroy();

    const data = {
        labels: mdData.rmsf_per_residue.map((_, i) => i + 1),
        datasets: [{
            label: 'RMSF (Å)',
            data: mdData.rmsf_per_residue,
            backgroundColor: 'rgba(153, 102, 255, 0.5)',
            borderColor: 'rgb(153, 102, 255)',
            borderWidth: 1
        }]
    };

    charts.rmsf = new Chart(ctx, {
        type: 'bar',
        data: data,
        options: {
            responsive: true,
            maintainAspectRatio: true,
            plugins: {
                legend: { display: true },
                title: { display: false }
            },
            scales: {
                y: { title: { display: true, text: 'RMSF (Å)' } },
                x: { title: { display: true, text: 'Residue Number' } }
            }
        }
    });
}

// Display mutation suggestions
function displayMutationSuggestions(suggestions) {
    const container = document.getElementById('mutation-suggestions');

    if (!suggestions || suggestions.length === 0) {
        container.innerHTML = '<p class="placeholder">최적화 제안이 없습니다</p>';
        return;
    }

    let html = '';
    suggestions.forEach((sug, idx) => {
        html += `
            <div class="suggestion-item">
                <div class="mutation">
                    ${idx + 1}. ${sug.original}${sug.position} → ${sug.mutation}
                </div>
                <div>변이 서열: <code>${sug.mutant_sequence}</code></div>
                <div class="improvement">
                    안정성 향상: ${sug.original_score.toFixed(3)} → ${sug.mutant_score.toFixed(3)}
                    (+${sug.improvement.toFixed(3)})
                </div>
            </div>
        `;
    });

    container.innerHTML = html;
}

// Optimize sequence
async function optimizeSequence() {
    const sequence = document.getElementById('opt-sequence-input').value.trim().toUpperCase();
    const targetProperty = document.getElementById('target-property').value;
    const maxIterations = parseInt(document.getElementById('max-iterations').value);

    if (!sequence) {
        showOptError('서열을 입력하세요');
        return;
    }

    showOptLoading(true);
    hideOptError();

    try {
        const response = await fetch('/api/optimize_peptide', {
            method: 'POST',
            headers: { 'Content-Type': 'application/json' },
            body: JSON.stringify({
                sequence: sequence,
                max_iterations: maxIterations,
                target_property: targetProperty
            })
        });

        const data = await response.json();

        if (!response.ok) {
            throw new Error(data.error || '최적화 실패');
        }

        displayOptimizationResults(data);
        showOptLoading(false);

    } catch (error) {
        showOptError(error.message);
        showOptLoading(false);
    }
}

// Display optimization results
function displayOptimizationResults(data) {
    const container = document.getElementById('optimization-result');

    const html = `
        <div class="sequence-box">
            <strong>원본 서열:</strong><br>
            ${data.original_sequence}
        </div>
        <div class="sequence-box">
            <strong>최적화 서열:</strong><br>
            ${data.optimized_sequence}
        </div>
        <table class="comparison-table">
            <thead>
                <tr>
                    <th>지표</th>
                    <th>원본</th>
                    <th>최적화</th>
                    <th>변화</th>
                </tr>
            </thead>
            <tbody>
                <tr>
                    <td>안정성 점수</td>
                    <td>${data.original_analysis.stability_score.toFixed(3)}</td>
                    <td>${data.final_analysis.stability_score.toFixed(3)}</td>
                    <td style="color: ${data.final_analysis.stability_score > data.original_analysis.stability_score ? 'green' : 'red'}">
                        ${(data.final_analysis.stability_score - data.original_analysis.stability_score).toFixed(3)}
                    </td>
                </tr>
                <tr>
                    <td>치료 효과</td>
                    <td>${data.original_analysis.therapeutic_score.overall.toFixed(3)}</td>
                    <td>${data.final_analysis.therapeutic_score.overall.toFixed(3)}</td>
                    <td style="color: ${data.final_analysis.therapeutic_score.overall > data.original_analysis.therapeutic_score.overall ? 'green' : 'red'}">
                        ${(data.final_analysis.therapeutic_score.overall - data.original_analysis.therapeutic_score.overall).toFixed(3)}
                    </td>
                </tr>
            </tbody>
        </table>
        <div class="property-item">
            <strong>총 반복 횟수:</strong> ${data.total_iterations}
        </div>
    `;

    container.innerHTML = html;

    // Display optimization chart
    displayOptimizationChart(data.optimization_history);
}

// Display optimization chart
function displayOptimizationChart(history) {
    const ctx = document.getElementById('optimization-chart').getContext('2d');

    if (charts.optimization) charts.optimization.destroy();

    const data = {
        labels: history.map(h => h.iteration),
        datasets: [{
            label: 'Optimization Score',
            data: history.map(h => h.score),
            borderColor: 'rgb(76, 175, 80)',
            backgroundColor: 'rgba(76, 175, 80, 0.1)',
            tension: 0.1
        }]
    };

    charts.optimization = new Chart(ctx, {
        type: 'line',
        data: data,
        options: {
            responsive: true,
            maintainAspectRatio: true,
            plugins: {
                legend: { display: true },
                title: { display: false }
            },
            scales: {
                y: { title: { display: true, text: 'Score' } },
                x: { title: { display: true, text: 'Iteration' } }
            }
        }
    });
}

// Design new peptide
async function designPeptide() {
    const length = parseInt(document.getElementById('peptide-length').value);
    const target = document.getElementById('peptide-target').value;

    showDesignLoading(true);
    hideDesignError();

    try {
        const response = await fetch('/api/design_peptide', {
            method: 'POST',
            headers: { 'Content-Type': 'application/json' },
            body: JSON.stringify({
                length: length,
                target: target
            })
        });

        const data = await response.json();

        if (!response.ok) {
            throw new Error(data.error || '설계 실패');
        }

        displayDesignResults(data);
        showDesignLoading(false);

    } catch (error) {
        showDesignError(error.message);
        showDesignLoading(false);
    }
}

// Display design results
function displayDesignResults(data) {
    const seqContainer = document.getElementById('designed-sequence');
    const analysisContainer = document.getElementById('design-analysis');

    seqContainer.innerHTML = `
        <div class="sequence-box">
            <strong>설계된 서열:</strong><br>
            ${data.designed_sequence}
        </div>
        <div class="property-item">
            <strong>설계 목표:</strong> ${data.target}
        </div>
        <div class="property-item">
            <strong>길이:</strong> ${data.length} 잔기
        </div>
        <div class="property-item">
            <strong>설계 점수:</strong> ${data.design_score}
        </div>
    `;

    const analysis = data.analysis;
    analysisContainer.innerHTML = `
        <div class="property-item">
            <strong>안정성 점수:</strong> ${analysis.stability_score.toFixed(3)}
        </div>
        <div class="property-item">
            <strong>순 전하:</strong> ${analysis.net_charge}
        </div>
        <div class="property-item">
            <strong>소수성 모멘트:</strong> ${analysis.hydrophobic_moment.toFixed(3)}
        </div>
        <div class="property-item">
            <strong>치료 효과:</strong> ${analysis.therapeutic_score.overall.toFixed(3)}
        </div>
        <div class="property-item">
            <strong>응집 위험도:</strong> ${analysis.aggregation_propensity.risk}
        </div>
    `;
}

// Viewer controls
function resetStructureView() {
    if (viewer) {
        viewer.zoomTo();
        viewer.render();
    }
}

function toggleStructureSurface() {
    if (viewer) {
        viewer.toggleSurface();
        viewer.render();
    }
}

// Helper functions
function getScoreBadge(score) {
    if (score > 0.6) return 'high';
    if (score > 0.3) return 'medium';
    return 'low';
}

function getScoreLabel(score) {
    if (score > 0.6) return '높음';
    if (score > 0.3) return '중간';
    return '낮음';
}

function showLoading(show) {
    document.getElementById('loading').classList.toggle('hidden', !show);
    document.getElementById('analyze-btn').disabled = show;
}

function showError(message) {
    const errorDiv = document.getElementById('error-message');
    errorDiv.textContent = message;
    errorDiv.classList.remove('hidden');
}

function hideError() {
    document.getElementById('error-message').classList.add('hidden');
}

function showOptLoading(show) {
    document.getElementById('opt-loading').classList.toggle('hidden', !show);
}

function showOptError(message) {
    const errorDiv = document.getElementById('opt-error');
    errorDiv.textContent = message;
    errorDiv.classList.remove('hidden');
}

function hideOptError() {
    document.getElementById('opt-error').classList.add('hidden');
}

function showDesignLoading(show) {
    document.getElementById('design-loading').classList.toggle('hidden', !show);
}

function showDesignError(message) {
    const errorDiv = document.getElementById('design-error');
    errorDiv.textContent = message;
    errorDiv.classList.remove('hidden');
}

function hideDesignError() {
    document.getElementById('design-error').classList.add('hidden');
}

// Initialize on page load
document.addEventListener('DOMContentLoaded', function() {
    initViewer();
});
