/**
 * 질환-타겟 네트워크 분석 JavaScript
 * Disease-Target Network Analysis UI
 */

let cy = null;  // Cytoscape instance
let currentNetworkData = null;

/**
 * 탭 전환 함수
 */
function switchTab(tabName) {
    // Remove active class from all tabs
    document.querySelectorAll('.tab').forEach(tab => {
        tab.classList.remove('active');
    });
    document.querySelectorAll('.tab-content').forEach(content => {
        content.classList.remove('active');
    });

    // Add active class to selected tab
    if (tabName === 'network') {
        document.querySelector('.tabs .tab:first-child').classList.add('active');
        document.getElementById('network-tab').classList.add('active');
    } else if (tabName === 'pdb') {
        document.querySelector('.tabs .tab:last-child').classList.add('active');
        document.getElementById('pdb-tab').classList.add('active');
    }
}

/**
 * 네트워크 분석 실행
 */
async function analyzeNetwork() {
    const diseaseName = document.getElementById('disease-input').value.trim();

    if (!diseaseName) {
        showNetworkError('질환 이름을 입력하세요.');
        return;
    }

    // Show loading
    document.getElementById('network-loading').classList.remove('hidden');
    document.getElementById('network-error').classList.add('hidden');
    document.getElementById('network-results').style.display = 'none';

    try {
        const response = await fetch('/api/analyze_disease_network', {
            method: 'POST',
            headers: {
                'Content-Type': 'application/json'
            },
            body: JSON.stringify({
                disease_name: diseaseName,
                use_sample_data: true,
                top_k: 10
            })
        });

        if (!response.ok) {
            const error = await response.json();
            throw new Error(error.error || '네트워크 분석 실패');
        }

        const data = await response.json();
        currentNetworkData = data;

        // Hide loading
        document.getElementById('network-loading').classList.add('hidden');

        // Display results
        displayNetworkResults(data);

    } catch (error) {
        console.error('Network analysis error:', error);
        showNetworkError(error.message);
        document.getElementById('network-loading').classList.add('hidden');
    }
}

/**
 * 네트워크 분석 결과 표시
 */
function displayNetworkResults(data) {
    document.getElementById('network-results').style.display = 'block';

    // Display network statistics
    displayNetworkStats(data.network_statistics);

    // Initialize Cytoscape network
    initializeCytoscapeNetwork(data.network_visualization);

    // Display target ranking
    displayTargetRanking(data.target_ranking);

    // Display pathway enrichment
    displayPathwayEnrichment(data.pathway_enrichment);
}

/**
 * 네트워크 통계 표시
 */
function displayNetworkStats(stats) {
    const container = document.getElementById('network-stats');

    const statsHTML = `
        <div class="stat-card">
            <h3>총 노드 수</h3>
            <p>${stats.num_nodes}</p>
        </div>
        <div class="stat-card">
            <h3>총 엣지 수</h3>
            <p>${stats.num_edges}</p>
        </div>
        <div class="stat-card">
            <h3>타겟 수</h3>
            <p>${stats.num_targets}</p>
        </div>
        <div class="stat-card">
            <h3>경로 수</h3>
            <p>${stats.num_pathways}</p>
        </div>
        <div class="stat-card">
            <h3>네트워크 밀도</h3>
            <p>${stats.density.toFixed(3)}</p>
        </div>
        <div class="stat-card">
            <h3>평균 연결도</h3>
            <p>${stats.avg_target_degree ? stats.avg_target_degree.toFixed(2) : 'N/A'}</p>
        </div>
    `;

    container.innerHTML = statsHTML;
}

/**
 * Cytoscape 네트워크 초기화
 */
function initializeCytoscapeNetwork(networkData) {
    const container = document.getElementById('network-container');

    // Clear previous instance
    if (cy) {
        cy.destroy();
    }

    // Create Cytoscape instance
    cy = cytoscape({
        container: container,
        elements: networkData,
        style: [
            {
                selector: 'node',
                style: {
                    'background-color': '#667eea',
                    'label': 'data(label)',
                    'color': '#fff',
                    'text-valign': 'center',
                    'text-halign': 'center',
                    'font-size': '10px',
                    'width': 30,
                    'height': 30
                }
            },
            {
                selector: 'node[type="target"]',
                style: {
                    'background-color': '#10b981',
                    'shape': 'ellipse'
                }
            },
            {
                selector: 'node[type="pathway"]',
                style: {
                    'background-color': '#f59e0b',
                    'shape': 'rectangle'
                }
            },
            {
                selector: 'edge',
                style: {
                    'width': 2,
                    'line-color': '#667eea',
                    'target-arrow-color': '#667eea',
                    'curve-style': 'bezier',
                    'opacity': 0.5
                }
            },
            {
                selector: '.highlighted',
                style: {
                    'background-color': '#ef4444',
                    'line-color': '#ef4444',
                    'target-arrow-color': '#ef4444',
                    'width': 4,
                    'z-index': 9999
                }
            },
            {
                selector: '.core-target',
                style: {
                    'background-color': '#10b981',
                    'border-width': 3,
                    'border-color': '#fff'
                }
            },
            {
                selector: '.auxiliary-target',
                style: {
                    'background-color': '#f59e0b',
                    'border-width': 3,
                    'border-color': '#fff'
                }
            }
        ],
        layout: {
            name: 'cose',
            animate: true,
            animationDuration: 1000,
            nodeRepulsion: 8000,
            idealEdgeLength: 100,
            edgeElasticity: 100,
            nestingFactor: 1.2
        },
        wheelSensitivity: 0.2
    });

    // Add click event
    cy.on('tap', 'node', function(evt) {
        const node = evt.target;
        console.log('Clicked node:', node.data());

        // Highlight connected nodes
        cy.elements().removeClass('highlighted');
        node.addClass('highlighted');
        node.neighborhood().addClass('highlighted');
    });
}

/**
 * 타겟 순위 표시
 */
function displayTargetRanking(ranking) {
    const container = document.getElementById('target-ranking-container');

    if (!ranking || !ranking.rankings || ranking.rankings.length === 0) {
        container.innerHTML = '<p>타겟 순위 정보가 없습니다.</p>';
        return;
    }

    let tableHTML = `
        <table class="target-ranking-table">
            <thead>
                <tr>
                    <th>순위</th>
                    <th>타겟 ID</th>
                    <th>유전자</th>
                    <th>이름</th>
                    <th>분류</th>
                    <th>종합 점수</th>
                    <th>GNN 점수</th>
                    <th>중심성</th>
                    <th>약물성</th>
                </tr>
            </thead>
            <tbody>
    `;

    for (const target of ranking.rankings) {
        const classification = target.classification;
        const badgeClass = classification === 'core' ? 'badge-core' :
                           classification === 'auxiliary' ? 'badge-auxiliary' : 'badge-non-target';
        const classificationText = classification === 'core' ? '핵심' :
                                   classification === 'auxiliary' ? '보조' : '비타겟';

        tableHTML += `
            <tr>
                <td>${target.rank}</td>
                <td>${target.id}</td>
                <td><strong>${target.gene_symbol}</strong></td>
                <td>${target.name}</td>
                <td><span class="classification-badge ${badgeClass}">${classificationText}</span></td>
                <td>${target.total_score.toFixed(3)}</td>
                <td>${target.component_scores.gnn_score.toFixed(3)}</td>
                <td>${target.component_scores.centrality.toFixed(3)}</td>
                <td>${target.component_scores.druggability.toFixed(3)}</td>
            </tr>
        `;
    }

    tableHTML += '</tbody></table>';

    // Add summary
    const summaryHTML = `
        <div class="stats-grid" style="margin-bottom: 20px;">
            <div class="stat-card">
                <h3>총 타겟 수</h3>
                <p>${ranking.summary.total_targets}</p>
            </div>
            <div class="stat-card">
                <h3>핵심 타겟</h3>
                <p style="color: #10b981;">${ranking.summary.core_targets}</p>
            </div>
            <div class="stat-card">
                <h3>보조 타겟</h3>
                <p style="color: #f59e0b;">${ranking.summary.auxiliary_targets}</p>
            </div>
            <div class="stat-card">
                <h3>비타겟</h3>
                <p style="color: #6b7280;">${ranking.summary.non_targets}</p>
            </div>
        </div>
    `;

    container.innerHTML = summaryHTML + tableHTML;
}

/**
 * 경로 농축 분석 표시
 */
function displayPathwayEnrichment(pathways) {
    const container = document.getElementById('pathway-enrichment-container');

    if (!pathways || pathways.length === 0) {
        container.innerHTML = '<p>경로 농축 정보가 없습니다.</p>';
        return;
    }

    let tableHTML = `
        <table class="target-ranking-table">
            <thead>
                <tr>
                    <th>순위</th>
                    <th>경로 ID</th>
                    <th>경로 이름</th>
                    <th>소스</th>
                    <th>농축 점수</th>
                </tr>
            </thead>
            <tbody>
    `;

    pathways.forEach((pathway, index) => {
        tableHTML += `
            <tr>
                <td>${index + 1}</td>
                <td>${pathway.pathway_id}</td>
                <td>${pathway.info.name}</td>
                <td>${pathway.info.source}</td>
                <td>${pathway.score.toFixed(3)}</td>
            </tr>
        `;
    });

    tableHTML += '</tbody></table>';
    container.innerHTML = tableHTML;
}

/**
 * 네트워크 뷰 리셋
 */
function resetNetworkView() {
    if (cy) {
        cy.elements().removeClass('highlighted core-target auxiliary-target');
        cy.fit();
    }
}

/**
 * 핵심 타겟 강조
 */
function highlightCoreTargets() {
    if (!cy || !currentNetworkData) return;

    cy.elements().removeClass('highlighted core-target auxiliary-target');

    const coreTargets = currentNetworkData.target_ranking.rankings
        .filter(t => t.classification === 'core')
        .map(t => t.id);

    coreTargets.forEach(targetId => {
        const node = cy.getElementById(targetId);
        if (node) {
            node.addClass('core-target');
        }
    });
}

/**
 * 보조 타겟 강조
 */
function highlightAuxiliaryTargets() {
    if (!cy || !currentNetworkData) return;

    cy.elements().removeClass('highlighted core-target auxiliary-target');

    const auxiliaryTargets = currentNetworkData.target_ranking.rankings
        .filter(t => t.classification === 'auxiliary')
        .map(t => t.id);

    auxiliaryTargets.forEach(targetId => {
        const node = cy.getElementById(targetId);
        if (node) {
            node.addClass('auxiliary-target');
        }
    });
}

/**
 * 경로 표시
 */
function showPathways() {
    if (!cy) return;

    cy.elements().removeClass('highlighted core-target auxiliary-target');

    // Highlight pathway nodes
    cy.nodes('[type="pathway"]').addClass('highlighted');
}

/**
 * 에러 메시지 표시
 */
function showNetworkError(message) {
    const errorDiv = document.getElementById('network-error');
    errorDiv.textContent = message;
    errorDiv.classList.remove('hidden');
}
