// DDI Checker JavaScript Logic

let selectedDrugs = [];
let allDrugs = [];
let searchTimeout = null;

// Tab switching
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
    document.getElementById(tabName + '-tab').classList.add('active');

    // Add active class to clicked button
    event.target.classList.add('active');
}

// Load all drugs on page load
async function loadAllDrugs() {
    try {
        const response = await fetch('/api/drugs/list');
        const data = await response.json();
        allDrugs = data.drugs;
    } catch (error) {
        console.error('Failed to load drugs:', error);
    }
}

// Search drugs
function searchDrugs(query) {
    clearTimeout(searchTimeout);

    if (!query || query.length < 1) {
        hideSearchResults();
        return;
    }

    searchTimeout = setTimeout(async () => {
        const results = allDrugs.filter(drug =>
            drug.name.toLowerCase().includes(query.toLowerCase()) ||
            drug.name_en.toLowerCase().includes(query.toLowerCase()) ||
            drug.category.toLowerCase().includes(query.toLowerCase())
        );

        displaySearchResults(results);
    }, 300);
}

// Display search results
function displaySearchResults(results) {
    const resultsContainer = document.getElementById('search-results');

    if (results.length === 0) {
        resultsContainer.innerHTML = '<div class="no-results">검색 결과 없음</div>';
        resultsContainer.classList.remove('hidden');
        return;
    }

    resultsContainer.innerHTML = '';
    results.slice(0, 10).forEach(drug => {
        const resultItem = document.createElement('div');
        resultItem.className = 'search-result-item';
        resultItem.innerHTML = `
            <div class="drug-name">${drug.name} <span class="drug-name-en">(${drug.name_en})</span></div>
            <div class="drug-category">${drug.category}</div>
        `;
        resultItem.onclick = () => selectDrug(drug);
        resultsContainer.appendChild(resultItem);
    });

    resultsContainer.classList.remove('hidden');
}

// Hide search results
function hideSearchResults() {
    document.getElementById('search-results').classList.add('hidden');
}

// Select drug
function selectDrug(drug) {
    // Check if already selected
    if (selectedDrugs.find(d => d.name === drug.name)) {
        showDDIError('이미 선택된 약물입니다.');
        return;
    }

    selectedDrugs.push(drug);
    updateSelectedDrugs();
    hideSearchResults();
    document.getElementById('drug-search').value = '';
}

// Remove drug
function removeDrug(drugName) {
    selectedDrugs = selectedDrugs.filter(d => d.name !== drugName);
    updateSelectedDrugs();
}

// Update selected drugs display
function updateSelectedDrugs() {
    const container = document.getElementById('selected-drug-list');
    const countSpan = document.getElementById('selected-count');
    const checkBtn = document.getElementById('check-interaction-btn');

    countSpan.textContent = `(${selectedDrugs.length}개)`;

    if (selectedDrugs.length === 0) {
        container.innerHTML = '<p class="placeholder">약물을 검색하여 추가하세요</p>';
        checkBtn.disabled = true;
        return;
    }

    container.innerHTML = '';
    selectedDrugs.forEach(drug => {
        const tag = document.createElement('div');
        tag.className = 'drug-tag';
        tag.innerHTML = `
            ${drug.name} <span class="drug-tag-en">(${drug.name_en})</span>
            <button class="remove-btn" onclick="removeDrug('${drug.name}')">×</button>
        `;
        container.appendChild(tag);
    });

    checkBtn.disabled = selectedDrugs.length < 2;
}

// Check interactions
async function checkInteractions() {
    if (selectedDrugs.length < 2) {
        showDDIError('최소 2개의 약물을 선택해야 합니다.');
        return;
    }

    // Show loading
    document.getElementById('ddi-loading').classList.remove('hidden');
    document.getElementById('ddi-error').classList.add('hidden');
    document.getElementById('ddi-results').classList.add('hidden');

    try {
        const drugNames = selectedDrugs.map(d => d.name);

        const response = await fetch('/api/ddi/predict-multiple', {
            method: 'POST',
            headers: {
                'Content-Type': 'application/json',
            },
            body: JSON.stringify({ drugs: drugNames })
        });

        const data = await response.json();

        if (!response.ok) {
            throw new Error(data.error || 'Failed to check interactions');
        }

        displayResults(data);

    } catch (error) {
        showDDIError(error.message);
    } finally {
        document.getElementById('ddi-loading').classList.add('hidden');
    }
}

// Display DDI results
function displayResults(data) {
    const resultsDiv = document.getElementById('ddi-results');
    const riskBadge = document.getElementById('risk-badge');
    const summaryDiv = document.getElementById('results-summary');
    const cardsContainer = document.getElementById('interaction-cards');
    const recommendationsDiv = document.getElementById('recommendation-list');

    // Risk badge
    const riskLevel = data.risk_level;
    const riskColors = {
        'Critical': '#dc3545',
        'High': '#fd7e14',
        'Moderate': '#ffc107',
        'Low': '#28a745',
        'Minimal': '#6c757d'
    };

    riskBadge.textContent = `위험도: ${riskLevel}`;
    riskBadge.style.backgroundColor = riskColors[riskLevel] || '#6c757d';

    // Summary
    const severityCounts = data.severity_counts;
    summaryDiv.innerHTML = `
        <div class="summary-stat">
            <div class="stat-label">총 상호작용</div>
            <div class="stat-value">${data.total_interactions}개</div>
        </div>
        <div class="summary-stat">
            <div class="stat-label">Critical</div>
            <div class="stat-value" style="color: #dc3545">${severityCounts.Critical}</div>
        </div>
        <div class="summary-stat">
            <div class="stat-label">Major</div>
            <div class="stat-value" style="color: #fd7e14">${severityCounts.Major}</div>
        </div>
        <div class="summary-stat">
            <div class="stat-label">Moderate</div>
            <div class="stat-value" style="color: #ffc107">${severityCounts.Moderate}</div>
        </div>
    `;

    // Interaction cards
    cardsContainer.innerHTML = '';
    if (data.all_interactions.length === 0) {
        cardsContainer.innerHTML = '<p class="placeholder">발견된 상호작용이 없습니다.</p>';
    } else {
        // Group by severity
        const grouped = {
            'Critical': [],
            'Major': [],
            'Moderate': [],
            'Minor': []
        };

        data.all_interactions.forEach(interaction => {
            grouped[interaction.severity].push(interaction);
        });

        // Display in order
        ['Critical', 'Major', 'Moderate', 'Minor'].forEach(severity => {
            if (grouped[severity].length > 0) {
                grouped[severity].forEach(interaction => {
                    const card = createInteractionCard(interaction);
                    cardsContainer.appendChild(card);
                });
            }
        });
    }

    // Recommendations
    recommendationsDiv.innerHTML = '';
    data.recommendations.forEach(rec => {
        const recItem = document.createElement('div');
        recItem.className = `recommendation-item priority-${rec.priority.toLowerCase()}`;
        recItem.innerHTML = `
            <div class="rec-priority">${rec.priority}</div>
            <div class="rec-message">${rec.message}</div>
        `;
        recommendationsDiv.appendChild(recItem);
    });

    resultsDiv.classList.remove('hidden');

    // Scroll to results
    resultsDiv.scrollIntoView({ behavior: 'smooth', block: 'start' });
}

// Create interaction card
function createInteractionCard(interaction) {
    const card = document.createElement('div');
    card.className = `interaction-card severity-${interaction.severity.toLowerCase()}`;

    const severityColors = {
        'Critical': '#dc3545',
        'Major': '#fd7e14',
        'Moderate': '#ffc107',
        'Minor': '#6c757d'
    };

    card.innerHTML = `
        <div class="card-header">
            <div class="drug-pair">
                <span class="drug-name">${interaction.drug1}</span>
                <span class="interaction-icon">⚠️</span>
                <span class="drug-name">${interaction.drug2}</span>
            </div>
            <span class="severity-badge" style="background-color: ${severityColors[interaction.severity]}">
                ${interaction.severity}
            </span>
        </div>
        <div class="card-body">
            <div class="interaction-type">${interaction.type}</div>
            <div class="interaction-mechanism">${interaction.mechanism}</div>

            <div class="effects-section">
                <strong>예상 부작용:</strong>
                <ul>
                    ${interaction.effects.map(effect => `<li>${effect}</li>`).join('')}
                </ul>
            </div>

            <div class="recommendation-section">
                <strong>권장사항:</strong>
                <p>${interaction.recommendation}</p>
            </div>

            <div class="monitoring-section">
                <strong>모니터링:</strong>
                <div class="monitoring-tags">
                    ${interaction.monitoring.map(item => `<span class="monitoring-tag">${item}</span>`).join('')}
                </div>
            </div>
        </div>
    `;

    return card;
}

// Show DDI error
function showDDIError(message) {
    const errorDiv = document.getElementById('ddi-error');
    errorDiv.textContent = message;
    errorDiv.classList.remove('hidden');

    setTimeout(() => {
        errorDiv.classList.add('hidden');
    }, 5000);
}

// Initialize on page load
document.addEventListener('DOMContentLoaded', () => {
    loadAllDrugs();

    // Close search results when clicking outside
    document.addEventListener('click', (e) => {
        const searchContainer = document.querySelector('.drug-search');
        if (searchContainer && !searchContainer.contains(e.target)) {
            hideSearchResults();
        }
    });
});
