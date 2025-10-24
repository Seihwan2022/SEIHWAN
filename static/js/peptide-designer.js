/**
 * Multi-Target Peptide Designer Interface
 */

// Global state
let selectedTargets = [];
let designResults = null;
let optimizationChart = null;

/**
 * Switch between tabs
 */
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

    // Add active class to clicked button
    event.target.classList.add('active');

    // Load data for specific tabs
    if (tabName === 'targets') {
        loadTargets();
    } else if (tabName === 'history') {
        loadDesignSessions();
    }
}

/**
 * Add target to design
 */
function addTargetToDesign() {
    const targetId = document.getElementById('target-id').value.trim();
    const targetName = document.getElementById('target-name').value.trim();
    const weight = parseFloat(document.getElementById('target-weight').value) || 1.0;

    if (!targetId || !targetName) {
        alert('타겟 ID와 이름을 모두 입력해주세요.');
        return;
    }

    // Check if already added
    if (selectedTargets.find(t => t.id === targetId)) {
        alert('이미 추가된 타겟입니다.');
        return;
    }

    selectedTargets.push({
        id: targetId,
        name: targetName,
        weight: weight
    });

    // Clear inputs
    document.getElementById('target-id').value = '';
    document.getElementById('target-name').value = '';
    document.getElementById('target-weight').value = '1.0';

    displaySelectedTargets();
}

/**
 * Display selected targets
 */
function displaySelectedTargets() {
    const container = document.getElementById('selected-targets');

    if (selectedTargets.length === 0) {
        container.innerHTML = '<p class="placeholder">선택된 타겟이 없습니다</p>';
        return;
    }

    let html = '<div class="target-chips">';
    selectedTargets.forEach((target, index) => {
        html += `
            <div class="target-chip">
                <span class="target-chip-text">
                    <strong>${target.id}</strong> - ${target.name}
                    <small>(가중치: ${target.weight})</small>
                </span>
                <button class="remove-btn" onclick="removeTarget(${index})">×</button>
            </div>
        `;
    });
    html += '</div>';

    container.innerHTML = html;
}

/**
 * Remove target from selection
 */
function removeTarget(index) {
    selectedTargets.splice(index, 1);
    displaySelectedTargets();
}

/**
 * Run peptide design
 */
async function runPeptideDesign() {
    if (selectedTargets.length === 0) {
        alert('최소 1개 이상의 타겟을 선택해주세요.');
        return;
    }

    // Show loading
    const loadingDiv = document.getElementById('design-loading');
    const errorDiv = document.getElementById('design-error');
    const resultsSection = document.getElementById('results-section');
    const designBtn = document.getElementById('design-btn');

    loadingDiv.classList.remove('hidden');
    errorDiv.classList.add('hidden');
    resultsSection.style.display = 'none';
    designBtn.disabled = true;

    // Gather parameters
    const params = {
        target_ids: selectedTargets.map(t => t.id),
        weights: selectedTargets.map(t => t.weight),
        num_sequences: parseInt(document.getElementById('num-sequences').value) || 20,
        min_length: parseInt(document.getElementById('min-length').value) || 10,
        max_length: parseInt(document.getElementById('max-length').value) || 30,
        optimize_top: parseInt(document.getElementById('optimize-top').value) || 5,
        session_name: document.getElementById('session-name').value || 'Untitled Session',
        properties: {}
    };

    // Add properties if specified
    const hydrophobicity = document.getElementById('prop-hydrophobicity').value;
    const charge = document.getElementById('prop-charge').value;
    const aromaticity = document.getElementById('prop-aromaticity').value;

    if (hydrophobicity) params.properties.hydrophobicity = parseFloat(hydrophobicity);
    if (charge) params.properties.charge = parseFloat(charge);
    if (aromaticity) params.properties.aromaticity = parseFloat(aromaticity);

    try {
        const response = await fetch('/api/peptide/design', {
            method: 'POST',
            headers: {
                'Content-Type': 'application/json'
            },
            body: JSON.stringify(params)
        });

        const data = await response.json();

        if (!response.ok) {
            throw new Error(data.error || '설계 중 오류가 발생했습니다.');
        }

        designResults = data;
        displayResults(data);

    } catch (error) {
        errorDiv.textContent = error.message;
        errorDiv.classList.remove('hidden');
    } finally {
        loadingDiv.classList.add('hidden');
        designBtn.disabled = false;
    }
}

/**
 * Display design results
 */
function displayResults(data) {
    const resultsSection = document.getElementById('results-section');
    resultsSection.style.display = 'block';

    // Display best peptide
    document.getElementById('best-peptide').innerHTML = `
        <div class="sequence-display">
            <code>${data.best_sequence}</code>
            <button onclick="copyToClipboard('${data.best_sequence}')" class="copy-btn">복사</button>
        </div>
    `;

    // Display best score
    document.getElementById('best-score').innerHTML = `
        <div class="score-value">${(data.best_score * 100).toFixed(1)}%</div>
        <div class="score-label">다중 타겟 결합 점수</div>
    `;

    // Display properties
    const props = data.best_properties;
    document.getElementById('best-properties').innerHTML = `
        <table class="properties-table">
            <tr><td>길이:</td><td>${props.length} aa</td></tr>
            <tr><td>분자량:</td><td>${props.molecular_weight.toFixed(1)} Da</td></tr>
            <tr><td>소수성:</td><td>${(props.hydrophobicity * 100).toFixed(1)}%</td></tr>
            <tr><td>전하:</td><td>${props.charge.toFixed(2)}</td></tr>
            <tr><td>방향족성:</td><td>${(props.aromaticity * 100).toFixed(1)}%</td></tr>
            <tr><td>극성:</td><td>${(props.polarity * 100).toFixed(1)}%</td></tr>
        </table>
    `;

    // Display optimized sequences
    let sequencesHtml = '';
    data.optimized_results.forEach((result, index) => {
        const improvement = ((result.improvement / result.initial_score) * 100).toFixed(1);
        sequencesHtml += `
            <div class="sequence-card">
                <div class="sequence-header">
                    <span class="rank">#${index + 1}</span>
                    <span class="score">${(result.final_score * 100).toFixed(1)}%</span>
                </div>
                <div class="sequence-body">
                    <div class="sequence-text">
                        <strong>최적화 후:</strong><br>
                        <code>${result.optimized_sequence}</code>
                        <button onclick="copyToClipboard('${result.optimized_sequence}')" class="copy-btn-small">복사</button>
                    </div>
                    <div class="sequence-improvement">
                        <small>개선: +${improvement}%</small>
                    </div>
                </div>
            </div>
        `;
    });
    document.getElementById('optimized-sequences').innerHTML = sequencesHtml;

    // Display optimization chart (placeholder - would show actual optimization trajectory)
    displayOptimizationChart(data);
}

/**
 * Display optimization progress chart
 */
function displayOptimizationChart(data) {
    const ctx = document.getElementById('optimization-chart').getContext('2d');

    // Destroy previous chart if exists
    if (optimizationChart) {
        optimizationChart.destroy();
    }

    // Create chart showing score progression
    const datasets = data.optimized_results.slice(0, 5).map((result, index) => {
        // Simulate score history (in production, this would come from backend)
        const history = [];
        const steps = 20;
        for (let i = 0; i <= steps; i++) {
            const progress = i / steps;
            const score = result.initial_score + (result.final_score - result.initial_score) * progress;
            history.push(score);
        }

        return {
            label: `서열 ${index + 1}`,
            data: history,
            borderColor: `hsl(${index * 60}, 70%, 50%)`,
            backgroundColor: `hsla(${index * 60}, 70%, 50%, 0.1)`,
            tension: 0.4
        };
    });

    optimizationChart = new Chart(ctx, {
        type: 'line',
        data: {
            labels: Array.from({length: 21}, (_, i) => i),
            datasets: datasets
        },
        options: {
            responsive: true,
            plugins: {
                title: {
                    display: true,
                    text: '최적화 진행 과정'
                },
                legend: {
                    position: 'bottom'
                }
            },
            scales: {
                y: {
                    beginAtZero: true,
                    max: 1,
                    title: {
                        display: true,
                        text: '결합 점수'
                    }
                },
                x: {
                    title: {
                        display: true,
                        text: '최적화 반복'
                    }
                }
            }
        }
    });
}

/**
 * Copy text to clipboard
 */
function copyToClipboard(text) {
    navigator.clipboard.writeText(text).then(() => {
        alert('클립보드에 복사되었습니다!');
    }).catch(err => {
        console.error('복사 실패:', err);
    });
}

/**
 * Add new target to database
 */
async function addNewTarget() {
    const targetId = document.getElementById('new-target-id').value.trim();
    const name = document.getElementById('new-target-name').value.trim();
    const pdbId = document.getElementById('new-target-pdb').value.trim();
    const sequence = document.getElementById('new-target-sequence').value.trim();
    const description = document.getElementById('new-target-description').value.trim();

    if (!targetId || !name) {
        alert('타겟 ID와 이름은 필수입니다.');
        return;
    }

    const messageDiv = document.getElementById('target-add-message');

    try {
        const response = await fetch('/api/targets/add', {
            method: 'POST',
            headers: {
                'Content-Type': 'application/json'
            },
            body: JSON.stringify({
                target_id: targetId,
                name: name,
                pdb_id: pdbId || null,
                sequence: sequence || null,
                description: description || null
            })
        });

        const data = await response.json();

        if (!response.ok) {
            throw new Error(data.error || '타겟 추가 중 오류가 발생했습니다.');
        }

        messageDiv.textContent = '타겟이 성공적으로 추가되었습니다!';
        messageDiv.className = 'message success';
        messageDiv.classList.remove('hidden');

        // Clear form
        document.getElementById('new-target-id').value = '';
        document.getElementById('new-target-name').value = '';
        document.getElementById('new-target-pdb').value = '';
        document.getElementById('new-target-sequence').value = '';
        document.getElementById('new-target-description').value = '';

        // Reload targets list
        setTimeout(() => {
            messageDiv.classList.add('hidden');
            loadTargets();
        }, 2000);

    } catch (error) {
        messageDiv.textContent = error.message;
        messageDiv.className = 'message error';
        messageDiv.classList.remove('hidden');
    }
}

/**
 * Load and display targets
 */
async function loadTargets() {
    try {
        const response = await fetch('/api/targets');
        const data = await response.json();

        const container = document.getElementById('targets-list');

        if (!data.targets || data.targets.length === 0) {
            container.innerHTML = '<p class="placeholder">등록된 타겟이 없습니다.</p>';
            return;
        }

        let html = '';
        data.targets.forEach(target => {
            html += `
                <div class="target-card">
                    <h4>${target.name}</h4>
                    <p><strong>ID:</strong> ${target.id || 'N/A'}</p>
                    ${target.pdb_id ? `<p><strong>PDB:</strong> ${target.pdb_id}</p>` : ''}
                    ${target.sequence ? `<p><small>서열 길이: ${target.sequence.length} aa</small></p>` : ''}
                </div>
            `;
        });

        container.innerHTML = html;

    } catch (error) {
        console.error('타겟 로딩 실패:', error);
    }
}

/**
 * Load design sessions
 */
async function loadDesignSessions() {
    try {
        const response = await fetch('/api/sessions');
        const data = await response.json();

        const container = document.getElementById('sessions-list');

        if (!data.sessions || data.sessions.length === 0) {
            container.innerHTML = '<p class="placeholder">설계 기록이 없습니다.</p>';
            return;
        }

        let html = '';
        data.sessions.forEach(session => {
            const date = new Date(session.created_at);
            html += `
                <div class="session-card">
                    <h4>${session.session_name}</h4>
                    <p><strong>세션 ID:</strong> ${session.id}</p>
                    <p><strong>타겟 수:</strong> ${session.target_ids ? JSON.parse(session.target_ids).length : 0}</p>
                    ${session.best_sequence ? `
                        <p><strong>최적 서열:</strong><br>
                        <code>${session.best_sequence}</code></p>
                        <p><strong>점수:</strong> ${(session.best_score * 100).toFixed(1)}%</p>
                    ` : ''}
                    <p class="session-date">${date.toLocaleString('ko-KR')}</p>
                </div>
            `;
        });

        container.innerHTML = html;

    } catch (error) {
        console.error('세션 로딩 실패:', error);
    }
}

// Initialize
document.addEventListener('DOMContentLoaded', () => {
    displaySelectedTargets();
});
