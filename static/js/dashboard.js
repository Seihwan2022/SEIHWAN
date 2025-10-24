/**
 * Biomedical No-Code Platform - Dashboard JavaScript
 */

// State management
const appState = {
    currentView: 'query',
    currentDatabase: null,
    selectedPatient: null,
    queryResults: null
};

// Initialize app
document.addEventListener('DOMContentLoaded', () => {
    initializeNavigation();
    initializeQueryInterface();
    initializeLiteratureSearch();
    initializeDatabaseExplorer();
    initializeSpatialOmics();
    checkServerHealth();
});

// Check server health
async function checkServerHealth() {
    try {
        const response = await fetch('/api/health');
        const data = await response.json();
        console.log('Server health:', data);
    } catch (error) {
        console.error('Server health check failed:', error);
    }
}

// Navigation
function initializeNavigation() {
    const navItems = document.querySelectorAll('.nav-item');
    const views = document.querySelectorAll('.view');

    navItems.forEach(item => {
        item.addEventListener('click', (e) => {
            e.preventDefault();

            // Update active nav item
            navItems.forEach(nav => nav.classList.remove('active'));
            item.classList.add('active');

            // Show corresponding view
            const viewName = item.dataset.view;
            views.forEach(view => view.classList.remove('active'));
            document.getElementById(`${viewName}-view`).classList.add('active');

            appState.currentView = viewName;
        });
    });
}

// Natural Language Query Interface
function initializeQueryInterface() {
    const queryInput = document.getElementById('nlp-query');
    const submitButton = document.getElementById('submit-query');
    const exampleChips = document.querySelectorAll('.chip');
    const resultsContainer = document.getElementById('query-results');
    const resultsContent = document.getElementById('query-results-content');

    // Submit query
    submitButton.addEventListener('click', async () => {
        const query = queryInput.value.trim();
        if (!query) return;

        submitButton.disabled = true;
        submitButton.innerHTML = '<i class="fas fa-spinner fa-spin"></i> Processing...';

        try {
            const response = await fetch('/api/query', {
                method: 'POST',
                headers: {
                    'Content-Type': 'application/json'
                },
                body: JSON.stringify({ query })
            });

            const data = await response.json();
            displayQueryResults(data);
            appState.queryResults = data;

        } catch (error) {
            resultsContent.innerHTML = `
                <div class="error-message">
                    <i class="fas fa-exclamation-triangle"></i>
                    <p>Error: ${error.message}</p>
                </div>
            `;
        } finally {
            submitButton.disabled = false;
            submitButton.innerHTML = '<i class="fas fa-paper-plane"></i> Submit Query';
            resultsContainer.style.display = 'block';
        }
    });

    // Example chips
    exampleChips.forEach(chip => {
        chip.addEventListener('click', () => {
            queryInput.value = chip.dataset.query;
            submitButton.click();
        });
    });

    // Enter key to submit
    queryInput.addEventListener('keypress', (e) => {
        if (e.key === 'Enter' && e.ctrlKey) {
            submitButton.click();
        }
    });
}

function displayQueryResults(data) {
    const resultsContent = document.getElementById('query-results-content');

    let html = '<div class="query-result">';

    // Display explanation
    if (data.explanation) {
        html += `
            <div class="explanation-box">
                <h4><i class="fas fa-brain"></i> AI Explanation</h4>
                <p>${data.explanation}</p>
            </div>
        `;
    }

    // Display parsed intent
    if (data.parsed) {
        html += `
            <div class="intent-box">
                <h4><i class="fas fa-bullseye"></i> Detected Intent</h4>
                <p><strong>Action:</strong> ${data.parsed.intent}</p>
            </div>
        `;
    }

    // Display results data
    if (data.results && data.results.data) {
        const resultData = data.results.data;

        // Papers
        if (resultData.papers) {
            html += '<div class="papers-section">';
            html += '<h4><i class="fas fa-book"></i> Found Papers</h4>';
            html += `<p>Total: ${resultData.papers.total_found} papers</p>`;

            if (resultData.papers.papers && resultData.papers.papers.length > 0) {
                html += '<div class="papers-list">';
                resultData.papers.papers.slice(0, 5).forEach(paper => {
                    html += `
                        <div class="paper-item">
                            <div class="paper-title">${paper.title}</div>
                            <div class="paper-meta">
                                ${paper.authors.slice(0, 3).join(', ')}${paper.authors.length > 3 ? ', et al.' : ''}
                                • ${paper.journal} • ${paper.year}
                            </div>
                            ${paper.url ? `<a href="${paper.url}" target="_blank" class="paper-link">View Paper</a>` : ''}
                        </div>
                    `;
                });
                html += '</div>';
            }
            html += '</div>';
        }

        // Database results
        Object.keys(resultData).forEach(key => {
            if (key.includes('_data') && resultData[key]) {
                html += '<div class="db-result-section">';
                html += `<h4><i class="fas fa-database"></i> Database Results</h4>`;
                html += `<pre>${JSON.stringify(resultData[key], null, 2)}</pre>`;
                html += '</div>';
            }
        });

        // Spatial expression
        if (resultData.spatial_expression) {
            html += '<div class="spatial-section">';
            html += '<h4><i class="fas fa-microscope"></i> Spatial Expression</h4>';
            html += `<pre>${JSON.stringify(resultData.spatial_expression, null, 2)}</pre>`;
            html += '</div>';
        }
    }

    html += '</div>';
    resultsContent.innerHTML = html;
}

// Literature Search
function initializeLiteratureSearch() {
    const searchInput = document.getElementById('literature-search');
    const searchButton = document.getElementById('search-literature');
    const resultsContainer = document.getElementById('literature-results');

    searchButton.addEventListener('click', async () => {
        const query = searchInput.value.trim();
        if (!query) return;

        searchButton.disabled = true;
        searchButton.innerHTML = '<i class="fas fa-spinner fa-spin"></i> Searching...';
        resultsContainer.innerHTML = '<p>Searching...</p>';

        try {
            const response = await fetch('/api/literature/search', {
                method: 'POST',
                headers: {
                    'Content-Type': 'application/json'
                },
                body: JSON.stringify({
                    query,
                    limit: 20
                })
            });

            const data = await response.json();
            displayLiteratureResults(data);

        } catch (error) {
            resultsContainer.innerHTML = `<p class="error">Error: ${error.message}</p>`;
        } finally {
            searchButton.disabled = false;
            searchButton.innerHTML = '<i class="fas fa-search"></i> Search';
        }
    });

    // Enter to search
    searchInput.addEventListener('keypress', (e) => {
        if (e.key === 'Enter') {
            searchButton.click();
        }
    });
}

function displayLiteratureResults(data) {
    const resultsContainer = document.getElementById('literature-results');

    if (!data.papers || data.papers.length === 0) {
        resultsContainer.innerHTML = '<p>No papers found.</p>';
        return;
    }

    let html = `<p style="margin-bottom: 1rem;"><strong>${data.total_found} papers found</strong></p>`;
    html += '<div class="papers-list">';

    data.papers.forEach(paper => {
        html += `
            <div class="paper-item">
                <div class="paper-title">${paper.title}</div>
                <div class="paper-meta">
                    ${paper.authors.slice(0, 3).join(', ')}${paper.authors.length > 3 ? ', et al.' : ''}
                    • ${paper.journal || 'Unknown Journal'}
                    • ${paper.year || 'N/A'}
                    ${paper.citations ? `• Citations: ${paper.citations}` : ''}
                </div>
                ${paper.abstract ? `<div class="paper-abstract">${paper.abstract.substring(0, 200)}...</div>` : ''}
                ${paper.url ? `<a href="${paper.url}" target="_blank" class="paper-link">View Paper</a>` : ''}
                <span class="paper-source">${paper.source}</span>
            </div>
        `;
    });

    html += '</div>';
    resultsContainer.innerHTML = html;
}

// Database Explorer
function initializeDatabaseExplorer() {
    const dbCards = document.querySelectorAll('.db-card');
    const querySection = document.getElementById('db-query-section');
    const dbQueryTitle = document.getElementById('db-query-title');
    const dbEntityInput = document.getElementById('db-entity');
    const queryButton = document.getElementById('query-db');
    const resultsContainer = document.getElementById('db-results');

    dbCards.forEach(card => {
        card.addEventListener('click', () => {
            const dbName = card.dataset.db;
            appState.currentDatabase = dbName;

            // Highlight selected card
            dbCards.forEach(c => c.style.borderColor = '');
            card.style.borderColor = 'var(--primary-color)';

            // Show query section
            querySection.style.display = 'block';
            dbQueryTitle.textContent = `Query ${card.querySelector('h3').textContent}`;
            dbEntityInput.focus();
        });
    });

    queryButton.addEventListener('click', async () => {
        const entity = dbEntityInput.value.trim();
        if (!entity || !appState.currentDatabase) return;

        queryButton.disabled = true;
        queryButton.innerHTML = '<i class="fas fa-spinner fa-spin"></i> Querying...';
        resultsContainer.innerHTML = '<p>Querying database...</p>';

        try {
            const response = await fetch(`/api/database/${appState.currentDatabase}/query`, {
                method: 'POST',
                headers: {
                    'Content-Type': 'application/json'
                },
                body: JSON.stringify({ entity })
            });

            const data = await response.json();
            displayDatabaseResults(data);

        } catch (error) {
            resultsContainer.innerHTML = `<p class="error">Error: ${error.message}</p>`;
        } finally {
            queryButton.disabled = false;
            queryButton.innerHTML = '<i class="fas fa-search"></i> Query';
        }
    });

    // Enter to query
    dbEntityInput.addEventListener('keypress', (e) => {
        if (e.key === 'Enter') {
            queryButton.click();
        }
    });
}

function displayDatabaseResults(data) {
    const resultsContainer = document.getElementById('db-results');

    if (data.error) {
        resultsContainer.innerHTML = `<p class="error">${data.error}</p>`;
        return;
    }

    let html = '<div class="db-result">';
    html += `<h4>Results from ${data.database || 'Database'}</h4>`;

    // Format results based on structure
    if (data.accession) {
        html += `<p><strong>Accession:</strong> ${data.accession}</p>`;
    }
    if (data.name || data.gene_name) {
        html += `<p><strong>Name:</strong> ${data.name || data.gene_name}</p>`;
    }
    if (data.protein_name) {
        html += `<p><strong>Protein:</strong> ${data.protein_name}</p>`;
    }
    if (data.gene_names && data.gene_names.length > 0) {
        html += `<p><strong>Genes:</strong> ${data.gene_names.join(', ')}</p>`;
    }
    if (data.organism) {
        html += `<p><strong>Organism:</strong> ${data.organism}</p>`;
    }
    if (data.function) {
        html += `<p><strong>Function:</strong> ${data.function}</p>`;
    }
    if (data.url) {
        html += `<p><a href="${data.url}" target="_blank" class="btn btn-primary">View in Database</a></p>`;
    }

    // Show raw data
    html += '<details style="margin-top: 1rem;">';
    html += '<summary style="cursor: pointer; font-weight: 600;">Show Raw Data</summary>';
    html += `<pre style="background: #f3f4f6; padding: 1rem; border-radius: 8px; overflow-x: auto; margin-top: 0.5rem;">${JSON.stringify(data, null, 2)}</pre>`;
    html += '</details>';

    html += '</div>';
    resultsContainer.innerHTML = html;
}

// Spatial Omics
function initializeSpatialOmics() {
    const cancerTypeFilter = document.getElementById('cancer-type-filter');
    const loadPatientsButton = document.getElementById('load-patients');
    const patientsContainer = document.getElementById('patients-list');

    loadPatientsButton.addEventListener('click', async () => {
        const cancerType = cancerTypeFilter.value;

        loadPatientsButton.disabled = true;
        loadPatientsButton.innerHTML = '<i class="fas fa-spinner fa-spin"></i> Loading...';

        try {
            let url = '/api/spatial/patients';
            if (cancerType) {
                url += `?cancer_type=${cancerType}`;
            }

            const response = await fetch(url);
            const data = await response.json();
            displayPatients(data.patients);

        } catch (error) {
            patientsContainer.innerHTML = `<p class="error">Error: ${error.message}</p>`;
        } finally {
            loadPatientsButton.disabled = false;
            loadPatientsButton.innerHTML = '<i class="fas fa-users"></i> Load Patients';
        }
    });

    // Load patients on page load
    loadPatientsButton.click();
}

function displayPatients(patients) {
    const patientsContainer = document.getElementById('patients-list');

    if (!patients || patients.length === 0) {
        patientsContainer.innerHTML = '<p>No patients found.</p>';
        return;
    }

    let html = '';
    patients.forEach(patient => {
        html += `
            <div class="patient-card" data-patient-id="${patient.patient_id}">
                <div class="patient-id">${patient.patient_id}</div>
                <div class="patient-info">
                    <p><strong>Cancer:</strong> ${patient.cancer_type.replace('_', ' ')}</p>
                    <p><strong>Stage:</strong> ${patient.stage}</p>
                    <p><strong>Age:</strong> ${patient.age} • <strong>Sex:</strong> ${patient.sex}</p>
                    <p><strong>Total Cells:</strong> ${patient.total_cells.toLocaleString()}</p>
                    <p><strong>Modalities:</strong> ${patient.available_modalities.length}</p>
                </div>
            </div>
        `;
    });

    patientsContainer.innerHTML = html;

    // Add click handlers
    document.querySelectorAll('.patient-card').forEach(card => {
        card.addEventListener('click', () => {
            loadPatientDetails(card.dataset.patientId);
        });
    });
}

async function loadPatientDetails(patientId) {
    const detailContainer = document.getElementById('patient-detail');
    const detailTitle = document.getElementById('patient-detail-title');
    const detailContent = document.getElementById('patient-detail-content');

    detailTitle.textContent = `Loading ${patientId}...`;
    detailContent.innerHTML = '<p>Loading patient data...</p>';
    detailContainer.style.display = 'block';

    try {
        const response = await fetch(`/api/spatial/patient/${patientId}`);
        const data = await response.json();

        detailTitle.textContent = `Patient ${patientId} Details`;

        let html = '<div class="patient-details">';

        // Clinical data
        if (data.clinical) {
            html += '<div class="detail-section">';
            html += '<h4><i class="fas fa-notes-medical"></i> Clinical Information</h4>';
            html += `<p><strong>Diagnosis:</strong> ${data.clinical.diagnosis}</p>`;
            html += `<p><strong>Stage:</strong> ${data.clinical.stage}</p>`;
            html += `<p><strong>Treatment:</strong> ${data.clinical.treatment}</p>`;
            html += `<p><strong>Response:</strong> ${data.clinical.response}</p>`;
            html += '</div>';
        }

        // Spatial transcriptomics
        if (data.spatial_transcriptomics) {
            const st = data.spatial_transcriptomics;
            html += '<div class="detail-section">';
            html += '<h4><i class="fas fa-dna"></i> Spatial Transcriptomics</h4>';
            html += `<p><strong>Technology:</strong> ${st.technology}</p>`;
            html += `<p><strong>Spots:</strong> ${st.n_spots} • <strong>Genes:</strong> ${st.n_genes}</p>`;
            html += '<p><strong>Top Expressed Genes:</strong></p>';
            html += '<ul>';
            st.top_genes.forEach(gene => {
                html += `<li>${gene.gene} (${gene.expression.toFixed(1)}) - ${gene.spatial_pattern}</li>`;
            });
            html += '</ul>';
            html += '</div>';
        }

        // Spatial proteomics
        if (data.spatial_proteomics) {
            const sp = data.spatial_proteomics;
            html += '<div class="detail-section">';
            html += '<h4><i class="fas fa-microscope"></i> Spatial Proteomics</h4>';
            html += `<p><strong>Technology:</strong> ${sp.technology}</p>`;
            html += `<p><strong>Cells:</strong> ${sp.n_cells.toLocaleString()} • <strong>Proteins:</strong> ${sp.n_proteins}</p>`;
            html += '<p><strong>Cell Type Composition:</strong></p>';
            html += '<ul>';
            sp.cell_types.forEach(ct => {
                html += `<li>${ct.type}: ${ct.count.toLocaleString()} (${ct.percentage}%)</li>`;
            });
            html += '</ul>';
            html += '</div>';
        }

        html += '</div>';
        detailContent.innerHTML = html;

    } catch (error) {
        detailContent.innerHTML = `<p class="error">Error: ${error.message}</p>`;
    }
}

// Utility functions
function showLoading(element) {
    element.innerHTML = '<i class="fas fa-spinner fa-spin"></i> Loading...';
}

function showError(element, message) {
    element.innerHTML = `
        <div class="error-message">
            <i class="fas fa-exclamation-triangle"></i>
            <p>${message}</p>
        </div>
    `;
}
