// Global variables
let alignmentViewer = null;
let searchResults = [];
let selectedPDBs = new Set();
let alignmentData = null;
let structureVisibility = {};
let currentStyle = 'cartoon';
let showingLigands = true;

// Color palette for different structures
const colorPalette = [
    '#3498db', '#e74c3c', '#2ecc71', '#f39c12', '#9b59b6',
    '#1abc9c', '#e91e63', '#00bcd4', '#ff5722', '#607d8b',
    '#8bc34a', '#673ab7', '#03a9f4', '#ff9800', '#795548'
];

// Initialize viewer
function initAlignmentViewer() {
    const element = $('#alignment-viewer');
    if (element.length === 0) return;

    const config = {
        backgroundColor: '#1a1a2e'
    };
    alignmentViewer = $3Dmol.createViewer(element, config);
}

// Search PDB database
async function searchPDB() {
    const targetName = document.getElementById('target-input').value.trim();
    const maxResults = parseInt(document.getElementById('max-results').value) || 20;

    if (!targetName) {
        showError('search-error', '타겟 단백질명을 입력하세요');
        return;
    }

    showLoading('search-loading', true);
    hideError('search-error');

    try {
        const response = await fetch('/api/search_pdb', {
            method: 'POST',
            headers: { 'Content-Type': 'application/json' },
            body: JSON.stringify({ target_name: targetName, max_results: maxResults })
        });

        const data = await response.json();

        if (!response.ok) {
            throw new Error(data.error || 'Search failed');
        }

        searchResults = data.results || [];

        if (searchResults.length === 0) {
            showError('search-error', `"${targetName}"에 대한 Co-crystal 구조를 찾을 수 없습니다`);
            return;
        }

        displaySearchResults(searchResults);
        document.getElementById('step-select').classList.remove('hidden');
        document.getElementById('step-align').classList.remove('hidden');

    } catch (error) {
        showError('search-error', error.message);
    } finally {
        showLoading('search-loading', false);
    }
}

// Display search results
function displaySearchResults(results) {
    const container = document.getElementById('search-results');
    container.innerHTML = '';

    results.forEach((result, index) => {
        const card = document.createElement('div');
        card.className = 'result-card selectable';
        card.dataset.pdbId = result.pdb_id;

        const ligandsList = result.ligands ?
            result.ligands.map(l => `<span class="ligand-tag">${l.comp_id}</span>`).join('') :
            '<span class="no-ligand">N/A</span>';

        card.innerHTML = `
            <div class="card-header">
                <input type="checkbox" class="pdb-checkbox" id="pdb-${result.pdb_id}"
                       onchange="toggleSelection('${result.pdb_id}')">
                <label for="pdb-${result.pdb_id}" class="pdb-id">${result.pdb_id}</label>
                ${result.resolution ? `<span class="resolution">${result.resolution.toFixed(2)} Å</span>` : ''}
            </div>
            <div class="card-body">
                <p class="title">${result.title || 'N/A'}</p>
                <div class="ligands-row">
                    <span class="label">리간드:</span>
                    <div class="ligands-list">${ligandsList}</div>
                </div>
                <p class="date">등록일: ${result.deposit_date ? result.deposit_date.split('T')[0] : 'N/A'}</p>
            </div>
        `;

        card.onclick = (e) => {
            if (e.target.type !== 'checkbox') {
                const checkbox = card.querySelector('.pdb-checkbox');
                checkbox.checked = !checkbox.checked;
                toggleSelection(result.pdb_id);
            }
        };

        container.appendChild(card);
    });

    updateReferenceSelect();
}

// Toggle PDB selection
function toggleSelection(pdbId) {
    const checkbox = document.getElementById(`pdb-${pdbId}`);
    const card = checkbox.closest('.result-card');

    if (checkbox.checked) {
        selectedPDBs.add(pdbId);
        card.classList.add('selected');
    } else {
        selectedPDBs.delete(pdbId);
        card.classList.remove('selected');
    }

    updateSelectedCount();
    updateReferenceSelect();
}

// Select/Deselect all
function selectAll() {
    searchResults.forEach(result => {
        const checkbox = document.getElementById(`pdb-${result.pdb_id}`);
        if (checkbox) {
            checkbox.checked = true;
            selectedPDBs.add(result.pdb_id);
            checkbox.closest('.result-card').classList.add('selected');
        }
    });
    updateSelectedCount();
    updateReferenceSelect();
}

function deselectAll() {
    searchResults.forEach(result => {
        const checkbox = document.getElementById(`pdb-${result.pdb_id}`);
        if (checkbox) {
            checkbox.checked = false;
            checkbox.closest('.result-card').classList.remove('selected');
        }
    });
    selectedPDBs.clear();
    updateSelectedCount();
    updateReferenceSelect();
}

// Update selected count
function updateSelectedCount() {
    document.getElementById('selected-count').textContent = `${selectedPDBs.size}개 선택됨`;
}

// Update reference select
function updateReferenceSelect() {
    const select = document.getElementById('reference-select');
    select.innerHTML = '';

    selectedPDBs.forEach(pdbId => {
        const option = document.createElement('option');
        option.value = pdbId;
        option.textContent = pdbId;
        select.appendChild(option);
    });
}

// Perform structure alignment
async function performAlignment() {
    if (selectedPDBs.size < 2) {
        showError('align-error', '최소 2개의 구조를 선택하세요');
        return;
    }

    const referencePdb = document.getElementById('reference-select').value;
    const pdbIds = Array.from(selectedPDBs);

    showLoading('align-loading', true);
    hideError('align-error');

    try {
        // Perform alignment
        const response = await fetch('/api/align_structures', {
            method: 'POST',
            headers: { 'Content-Type': 'application/json' },
            body: JSON.stringify({ pdb_ids: pdbIds, reference_pdb: referencePdb })
        });

        const data = await response.json();

        if (!response.ok) {
            throw new Error(data.error || 'Alignment failed');
        }

        alignmentData = data;

        // Display results
        displayAlignmentResults(data);
        displayAlignedStructures(data);

        // Get sequence alignment details
        await getSequenceAlignment(pdbIds);

        document.getElementById('step-results').classList.remove('hidden');

        // Scroll to results
        document.getElementById('step-results').scrollIntoView({ behavior: 'smooth' });

    } catch (error) {
        showError('align-error', error.message);
    } finally {
        showLoading('align-loading', false);
    }
}

// Display alignment results
function displayAlignmentResults(data) {
    const container = document.getElementById('alignment-stats');
    container.innerHTML = '';

    const table = document.createElement('table');
    table.className = 'stats-table';
    table.innerHTML = `
        <thead>
            <tr>
                <th>PDB ID</th>
                <th>기준</th>
                <th>서열 길이</th>
                <th>RMSD (Å)</th>
                <th>서열 유사도</th>
            </tr>
        </thead>
        <tbody>
            ${data.alignment_results.map((result, index) => `
                <tr style="border-left: 4px solid ${colorPalette[index % colorPalette.length]}">
                    <td><strong>${result.pdb_id}</strong></td>
                    <td>${result.is_reference ? '<span class="badge reference">기준</span>' : '-'}</td>
                    <td>${result.sequence_length || 'N/A'}</td>
                    <td>${result.rmsd !== null ? result.rmsd.toFixed(3) : 'N/A'}</td>
                    <td>${result.sequence_identity !== undefined ? result.sequence_identity.toFixed(1) + '%' : 'N/A'}</td>
                </tr>
            `).join('')}
        </tbody>
    `;
    container.appendChild(table);

    // Display ligand information
    displayLigandInfo(data.ligands);
}

// Display ligand information
function displayLigandInfo(ligands) {
    const container = document.getElementById('ligand-info');
    container.innerHTML = '';

    if (!ligands || Object.keys(ligands).length === 0) {
        container.innerHTML = '<p class="no-data">리간드 정보가 없습니다</p>';
        return;
    }

    for (const [pdbId, ligandList] of Object.entries(ligands)) {
        const colorIndex = alignmentData.alignment_results.findIndex(r => r.pdb_id === pdbId);
        const color = colorPalette[colorIndex % colorPalette.length];

        const div = document.createElement('div');
        div.className = 'ligand-entry';
        div.style.borderLeftColor = color;
        div.innerHTML = `
            <strong>${pdbId}</strong>:
            ${ligandList.map(l => `<span class="ligand-tag" onclick="focusLigand('${pdbId}', '${l.chain}', ${l.resnum})">${l.resname}</span>`).join('')}
        `;
        container.appendChild(div);
    }
}

// Display aligned structures in 3D viewer
function displayAlignedStructures(data) {
    if (!alignmentViewer) {
        initAlignmentViewer();
    }

    alignmentViewer.clear();
    structureVisibility = {};

    const togglesContainer = document.getElementById('structure-toggles');
    togglesContainer.innerHTML = '<span class="toggles-label">구조 표시:</span>';

    data.alignment_results.forEach((result, index) => {
        const pdbId = result.pdb_id;
        const pdbContent = data.aligned_pdb_contents[pdbId];
        const color = colorPalette[index % colorPalette.length];

        if (pdbContent) {
            // Add structure
            alignmentViewer.addModel(pdbContent, "pdb");

            // Style protein
            alignmentViewer.setStyle(
                { model: index },
                {
                    cartoon: {
                        color: color,
                        opacity: 0.8
                    }
                }
            );

            // Style ligands
            if (data.ligands && data.ligands[pdbId]) {
                data.ligands[pdbId].forEach(ligand => {
                    alignmentViewer.addStyle(
                        {
                            model: index,
                            chain: ligand.chain,
                            resi: ligand.resnum
                        },
                        {
                            stick: {
                                colorscheme: 'greenCarbon',
                                radius: 0.25
                            },
                            sphere: {
                                colorscheme: 'greenCarbon',
                                radius: 0.4
                            }
                        }
                    );
                });
            }

            structureVisibility[index] = true;

            // Create toggle button
            const toggle = document.createElement('button');
            toggle.className = 'structure-toggle active';
            toggle.style.borderColor = color;
            toggle.style.color = color;
            toggle.textContent = pdbId;
            toggle.dataset.modelIndex = index;
            toggle.onclick = () => toggleStructureVisibility(index, toggle, color);
            togglesContainer.appendChild(toggle);
        }
    });

    alignmentViewer.zoomTo();
    alignmentViewer.render();
}

// Toggle structure visibility
function toggleStructureVisibility(modelIndex, button, color) {
    structureVisibility[modelIndex] = !structureVisibility[modelIndex];

    if (structureVisibility[modelIndex]) {
        button.classList.add('active');
        button.style.backgroundColor = '';
        button.style.color = color;
    } else {
        button.classList.remove('active');
        button.style.backgroundColor = '#333';
        button.style.color = '#666';
    }

    updateViewer();
}

// Update viewer based on visibility settings
function updateViewer() {
    if (!alignmentViewer || !alignmentData) return;

    alignmentViewer.clear();

    alignmentData.alignment_results.forEach((result, index) => {
        if (!structureVisibility[index]) return;

        const pdbId = result.pdb_id;
        const pdbContent = alignmentData.aligned_pdb_contents[pdbId];
        const color = colorPalette[index % colorPalette.length];

        if (pdbContent) {
            alignmentViewer.addModel(pdbContent, "pdb");
            const modelCount = alignmentViewer.getModel().getID();

            // Apply current style
            const styleObj = {};
            styleObj[currentStyle] = { color: color, opacity: 0.8 };
            alignmentViewer.setStyle({ model: modelCount }, styleObj);

            // Style ligands if enabled
            if (showingLigands && alignmentData.ligands && alignmentData.ligands[pdbId]) {
                alignmentData.ligands[pdbId].forEach(ligand => {
                    alignmentViewer.addStyle(
                        {
                            model: modelCount,
                            chain: ligand.chain,
                            resi: ligand.resnum
                        },
                        {
                            stick: {
                                colorscheme: 'greenCarbon',
                                radius: 0.25
                            },
                            sphere: {
                                colorscheme: 'greenCarbon',
                                radius: 0.4
                            }
                        }
                    );
                });
            }
        }
    });

    alignmentViewer.render();
}

// Get sequence alignment details
async function getSequenceAlignment(pdbIds) {
    try {
        const response = await fetch('/api/get_sequence_alignment', {
            method: 'POST',
            headers: { 'Content-Type': 'application/json' },
            body: JSON.stringify({ pdb_ids: pdbIds })
        });

        const data = await response.json();

        if (response.ok) {
            displaySequenceAlignment(data);
        }
    } catch (error) {
        console.error('Sequence alignment error:', error);
    }
}

// Display sequence alignment
function displaySequenceAlignment(data) {
    const container = document.getElementById('sequence-alignment');
    container.innerHTML = '';

    if (!data.alignments || data.alignments.length === 0) {
        container.innerHTML = '<p class="no-data">서열 정렬 데이터가 없습니다</p>';
        return;
    }

    data.alignments.forEach(alignment => {
        const div = document.createElement('div');
        div.className = 'alignment-block';

        // Create formatted alignment display
        const seq1 = alignment.aligned_seq1;
        const seq2 = alignment.aligned_seq2;
        const blockSize = 60;

        let alignmentHtml = `
            <div class="alignment-header">
                <strong>${alignment.pdb1}</strong> vs <strong>${alignment.pdb2}</strong>
                <span class="alignment-stats">
                    유사도: ${alignment.identity_percent.toFixed(1)}% |
                    일치: ${alignment.identity}/${alignment.alignment_length}
                </span>
            </div>
            <div class="alignment-sequences">
        `;

        for (let i = 0; i < seq1.length; i += blockSize) {
            const block1 = seq1.substring(i, i + blockSize);
            const block2 = seq2.substring(i, i + blockSize);

            // Create match line
            let matchLine = '';
            for (let j = 0; j < block1.length; j++) {
                if (block1[j] === block2[j] && block1[j] !== '-') {
                    matchLine += '|';
                } else if (block1[j] === '-' || block2[j] === '-') {
                    matchLine += ' ';
                } else {
                    matchLine += '.';
                }
            }

            alignmentHtml += `
                <div class="alignment-row">
                    <span class="seq-label">${alignment.pdb1}</span>
                    <span class="seq-position">${i + 1}</span>
                    <span class="seq-content">${formatSequence(block1, block2)}</span>
                </div>
                <div class="alignment-row match-row">
                    <span class="seq-label"></span>
                    <span class="seq-position"></span>
                    <span class="seq-content match-line">${matchLine}</span>
                </div>
                <div class="alignment-row">
                    <span class="seq-label">${alignment.pdb2}</span>
                    <span class="seq-position">${i + 1}</span>
                    <span class="seq-content">${formatSequence(block2, block1)}</span>
                </div>
                <br>
            `;
        }

        alignmentHtml += '</div>';
        div.innerHTML = alignmentHtml;
        container.appendChild(div);
    });
}

// Format sequence with highlighting
function formatSequence(seq, compareSeq) {
    let result = '';
    for (let i = 0; i < seq.length; i++) {
        const char = seq[i];
        if (char === compareSeq[i] && char !== '-') {
            result += `<span class="match">${char}</span>`;
        } else if (char === '-') {
            result += `<span class="gap">${char}</span>`;
        } else {
            result += `<span class="mismatch">${char}</span>`;
        }
    }
    return result;
}

// Toggle visualization style
function toggleStyle(style) {
    currentStyle = style;
    updateViewer();
}

// Show only ligands
function showLigandsOnly() {
    if (!alignmentViewer || !alignmentData) return;

    alignmentViewer.clear();

    alignmentData.alignment_results.forEach((result, index) => {
        if (!structureVisibility[index]) return;

        const pdbId = result.pdb_id;
        const pdbContent = alignmentData.aligned_pdb_contents[pdbId];
        const color = colorPalette[index % colorPalette.length];

        if (pdbContent && alignmentData.ligands && alignmentData.ligands[pdbId]) {
            alignmentViewer.addModel(pdbContent, "pdb");
            const modelCount = alignmentViewer.getModel().getID();

            // Hide protein, show only ligands
            alignmentViewer.setStyle({ model: modelCount }, {});

            alignmentData.ligands[pdbId].forEach(ligand => {
                alignmentViewer.addStyle(
                    {
                        model: modelCount,
                        chain: ligand.chain,
                        resi: ligand.resnum
                    },
                    {
                        stick: {
                            color: color,
                            radius: 0.3
                        },
                        sphere: {
                            color: color,
                            radius: 0.5
                        }
                    }
                );
            });
        }
    });

    alignmentViewer.zoomTo();
    alignmentViewer.render();
}

// Toggle all ligands
function toggleAllLigands() {
    showingLigands = !showingLigands;
    updateViewer();
}

// Focus on specific ligand
function focusLigand(pdbId, chain, resnum) {
    if (!alignmentViewer) return;

    const modelIndex = alignmentData.alignment_results.findIndex(r => r.pdb_id === pdbId);

    alignmentViewer.zoomTo({
        model: modelIndex,
        chain: chain,
        resi: resnum
    });
    alignmentViewer.render();
}

// Reset alignment view
function resetAlignmentView() {
    if (alignmentViewer) {
        alignmentViewer.zoomTo();
        alignmentViewer.render();
    }
}

// Download aligned structures
async function downloadAligned() {
    if (!alignmentData || !alignmentData.session_id) {
        alert('정렬된 구조가 없습니다');
        return;
    }

    try {
        const response = await fetch('/api/download_aligned', {
            method: 'POST',
            headers: { 'Content-Type': 'application/json' },
            body: JSON.stringify({ session_id: alignmentData.session_id })
        });

        if (!response.ok) {
            throw new Error('Download failed');
        }

        const blob = await response.blob();
        const url = window.URL.createObjectURL(blob);
        const a = document.createElement('a');
        a.href = url;
        a.download = `aligned_structures_${alignmentData.session_id}.zip`;
        document.body.appendChild(a);
        a.click();
        window.URL.revokeObjectURL(url);
        a.remove();

    } catch (error) {
        alert('다운로드 실패: ' + error.message);
    }
}

// Utility functions
function showLoading(elementId, show) {
    const element = document.getElementById(elementId);
    if (show) {
        element.classList.remove('hidden');
    } else {
        element.classList.add('hidden');
    }
}

function showError(elementId, message) {
    const element = document.getElementById(elementId);
    element.textContent = message;
    element.classList.remove('hidden');
}

function hideError(elementId) {
    document.getElementById(elementId).classList.add('hidden');
}

// Initialize on page load
document.addEventListener('DOMContentLoaded', () => {
    initAlignmentViewer();

    // Allow Enter key to search
    document.getElementById('target-input').addEventListener('keypress', (e) => {
        if (e.key === 'Enter') {
            searchPDB();
        }
    });
});
