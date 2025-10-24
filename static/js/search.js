let jsmeApplet;
let currentSearchResults = null;

// Initialize JSME editor
function initJSME() {
    jsmeApplet = new JSApplet.JSME("jsme-container", "400px", "350px", {
        "options": "query,hydrogens"
    });
}

// Switch between tabs
function switchTab(tabName) {
    // Update tab buttons
    const tabButtons = document.querySelectorAll('.tab-button');
    tabButtons.forEach(btn => btn.classList.remove('active'));
    event.target.classList.add('active');

    // Update tab content
    const searchTab = document.getElementById('search-tab');
    const pdbTab = document.getElementById('pdb-tab');

    if (tabName === 'search') {
        searchTab.classList.add('active');
        pdbTab.classList.remove('active');
    } else {
        searchTab.classList.remove('active');
        pdbTab.classList.add('active');
    }
}

// Update search controls based on selected search type
function updateSearchControls() {
    const searchType = document.querySelector('input[name="search-type"]:checked').value;
    const structureControls = document.getElementById('structure-search-controls');
    const textControls = document.getElementById('text-search-controls');
    const similarityControls = document.getElementById('similarity-controls');

    if (searchType === 'text') {
        structureControls.classList.add('hidden');
        textControls.classList.remove('hidden');
    } else {
        structureControls.classList.remove('hidden');
        textControls.classList.add('hidden');

        if (searchType === 'similarity') {
            similarityControls.classList.remove('hidden');
        } else {
            similarityControls.classList.add('hidden');
        }
    }
}

// Update similarity value display
function updateSimilarity(value) {
    document.getElementById('similarity-value').textContent = value;
}

// Clear structure in JSME
function clearStructure() {
    if (jsmeApplet) {
        jsmeApplet.clear();
    }
}

// Get SMILES from JSME
function getSmiles() {
    if (jsmeApplet) {
        const smiles = jsmeApplet.smiles();
        document.getElementById('smiles-input').value = smiles;
        return smiles;
    }
    return '';
}

// Load structure into JSME from SMILES
function loadStructure() {
    const smiles = document.getElementById('smiles-input').value.trim();
    if (smiles && jsmeApplet) {
        jsmeApplet.readGenericMolecularInput(smiles);
    }
}

// Perform search based on selected type
async function performSearch() {
    const searchType = document.querySelector('input[name="search-type"]:checked').value;
    const maxResults = parseInt(document.getElementById('max-results').value) || 50;

    // Clear previous results
    document.getElementById('search-results').innerHTML = '';
    document.getElementById('search-results-header').classList.add('hidden');
    document.getElementById('search-error').classList.add('hidden');

    try {
        document.getElementById('search-loading').classList.remove('hidden');

        let response;
        if (searchType === 'text') {
            const query = document.getElementById('text-query').value.trim();
            if (!query) {
                throw new Error('검색어를 입력하세요');
            }

            response = await fetch('/api/search/text', {
                method: 'POST',
                headers: {
                    'Content-Type': 'application/json',
                },
                body: JSON.stringify({
                    query: query,
                    max_results: maxResults
                })
            });
        } else {
            // Get SMILES from editor or input
            const smilesInput = document.getElementById('smiles-input').value.trim();
            const editorSmiles = jsmeApplet ? jsmeApplet.smiles() : '';
            const smiles = smilesInput || editorSmiles;

            if (!smiles) {
                throw new Error('화학 구조를 그리거나 SMILES를 입력하세요');
            }

            if (searchType === 'substructure') {
                response = await fetch('/api/search/substructure', {
                    method: 'POST',
                    headers: {
                        'Content-Type': 'application/json',
                    },
                    body: JSON.stringify({
                        smiles: smiles,
                        max_results: maxResults
                    })
                });
            } else if (searchType === 'similarity') {
                const similarity = parseInt(document.getElementById('similarity-slider').value);
                response = await fetch('/api/search/similarity', {
                    method: 'POST',
                    headers: {
                        'Content-Type': 'application/json',
                    },
                    body: JSON.stringify({
                        smiles: smiles,
                        similarity: similarity,
                        max_results: maxResults
                    })
                });
            }
        }

        const data = await response.json();

        if (!response.ok) {
            throw new Error(data.error || '검색에 실패했습니다');
        }

        currentSearchResults = data;
        displaySearchResults(data);

    } catch (error) {
        showSearchError(error.message);
    } finally {
        document.getElementById('search-loading').classList.add('hidden');
    }
}

// Display search results
function displaySearchResults(data) {
    const resultsContainer = document.getElementById('search-results');
    const resultsHeader = document.getElementById('search-results-header');
    const resultsSummary = document.getElementById('results-summary');

    resultsHeader.classList.remove('hidden');

    // Update summary
    let summaryText = `검색 유형: ${getSearchTypeLabel(data.search_type)} | `;
    summaryText += `검색어: ${data.query} | `;
    if (data.similarity_threshold) {
        summaryText += `유사도: ${data.similarity_threshold}% | `;
    }
    summaryText += `결과: ${data.num_results}개`;
    resultsSummary.textContent = summaryText;

    if (data.num_results === 0) {
        resultsContainer.innerHTML = '<p class="no-results">검색 결과가 없습니다</p>';
        return;
    }

    // Display results
    resultsContainer.innerHTML = '';
    data.results.forEach((result, index) => {
        const resultCard = createResultCard(result, index);
        resultsContainer.appendChild(resultCard);
    });
}

// Create result card
function createResultCard(result, index) {
    const card = document.createElement('div');
    card.className = 'result-card';

    // Structure image
    const structureDiv = document.createElement('div');
    structureDiv.className = 'result-structure';

    if (result.smiles) {
        const img = document.createElement('img');
        img.src = `https://www.ebi.ac.uk/chembl/api/data/image/${result.chembl_id}.svg`;
        img.alt = result.chembl_id;
        img.onerror = function() {
            this.src = 'data:image/svg+xml,<svg xmlns="http://www.w3.org/2000/svg" width="200" height="200"><text x="50%" y="50%" text-anchor="middle" fill="gray">No Image</text></svg>';
        };
        structureDiv.appendChild(img);
    } else {
        structureDiv.innerHTML = '<p class="no-structure">구조 정보 없음</p>';
    }

    // Information
    const infoDiv = document.createElement('div');
    infoDiv.className = 'result-info';

    const chemblId = document.createElement('h3');
    chemblId.innerHTML = `<a href="https://www.ebi.ac.uk/chembl/compound_report_card/${result.chembl_id}/" target="_blank">${result.chembl_id}</a>`;
    infoDiv.appendChild(chemblId);

    if (result.pref_name && result.pref_name !== 'N/A') {
        const name = document.createElement('p');
        name.className = 'compound-name';
        name.textContent = result.pref_name;
        infoDiv.appendChild(name);
    }

    const properties = document.createElement('div');
    properties.className = 'compound-properties';

    if (result.molecular_formula) {
        const formula = document.createElement('p');
        formula.innerHTML = `<strong>분자식:</strong> ${result.molecular_formula}`;
        properties.appendChild(formula);
    }

    if (result.molecular_weight) {
        const mw = document.createElement('p');
        mw.innerHTML = `<strong>분자량:</strong> ${parseFloat(result.molecular_weight).toFixed(2)}`;
        properties.appendChild(mw);
    }

    if (result.similarity) {
        const sim = document.createElement('p');
        sim.innerHTML = `<strong>유사도:</strong> ${(result.similarity * 100).toFixed(1)}%`;
        properties.appendChild(sim);
    }

    if (result.max_phase !== undefined) {
        const phase = document.createElement('p');
        phase.innerHTML = `<strong>최대 임상 단계:</strong> ${result.max_phase}`;
        properties.appendChild(phase);
    }

    if (result.smiles) {
        const smiles = document.createElement('p');
        smiles.className = 'smiles-string';
        smiles.innerHTML = `<strong>SMILES:</strong> <code>${result.smiles}</code>`;
        properties.appendChild(smiles);
    }

    infoDiv.appendChild(properties);

    card.appendChild(structureDiv);
    card.appendChild(infoDiv);

    return card;
}

// Get search type label
function getSearchTypeLabel(searchType) {
    const labels = {
        'substructure': '부분구조 검색',
        'similarity': '유사구조 검색',
        'text': '텍스트 검색'
    };
    return labels[searchType] || searchType;
}

// Show search error
function showSearchError(message) {
    const errorDiv = document.getElementById('search-error');
    errorDiv.textContent = message;
    errorDiv.classList.remove('hidden');

    setTimeout(() => {
        errorDiv.classList.add('hidden');
    }, 5000);
}

// Initialize on page load
document.addEventListener('DOMContentLoaded', () => {
    // Initialize JSME after a short delay to ensure the container is ready
    setTimeout(() => {
        try {
            initJSME();
        } catch (error) {
            console.error('Failed to initialize JSME:', error);
        }
    }, 500);

    // Add event listeners for search type radio buttons
    document.querySelectorAll('input[name="search-type"]').forEach(radio => {
        radio.addEventListener('change', updateSearchControls);
    });

    // Initialize controls state
    updateSearchControls();
});
