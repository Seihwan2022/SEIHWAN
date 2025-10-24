/**
 * Molecular Generator Frontend
 * 특허 회피 분자 생성 AI 프론트엔드
 */

// Tab switching
function switchTab(tabName) {
    // Hide all tabs
    document.querySelectorAll('.tab-content').forEach(tab => {
        tab.classList.remove('active');
    });

    // Remove active from all tab buttons
    document.querySelectorAll('.tab-button').forEach(button => {
        button.classList.remove('active');
    });

    // Show selected tab
    if (tabName === 'generator') {
        document.getElementById('generator-tab').classList.add('active');
        document.querySelectorAll('.tab-button')[0].classList.add('active');
    } else if (tabName === 'pdb-viewer') {
        document.getElementById('pdb-viewer-tab').classList.add('active');
        document.querySelectorAll('.tab-button')[1].classList.add('active');
    }
}

// Generate molecules
async function generateMolecules() {
    const templateSmiles = document.getElementById('template-smiles').value.trim();
    const numMolecules = parseInt(document.getElementById('num-molecules').value);
    const similarityThreshold = parseFloat(document.getElementById('similarity-threshold').value);
    const minAdmet = parseFloat(document.getElementById('min-admet').value);
    const optimizeFor = document.getElementById('optimize-for').value;

    // Show loading
    document.getElementById('gen-loading').classList.remove('hidden');
    document.getElementById('gen-error').classList.add('hidden');
    document.getElementById('generate-btn').disabled = true;

    try {
        const response = await fetch('/api/generate_molecules', {
            method: 'POST',
            headers: {
                'Content-Type': 'application/json'
            },
            body: JSON.stringify({
                template_smiles: templateSmiles || null,
                num_molecules: numMolecules,
                similarity_threshold: similarityThreshold,
                min_admet_score: minAdmet,
                optimize_for: optimizeFor
            })
        });

        const data = await response.json();

        if (response.ok && data.success) {
            displayMolecules(data.molecules);
        } else {
            showError(data.error || 'Failed to generate molecules');
        }
    } catch (error) {
        showError('Network error: ' + error.message);
    } finally {
        document.getElementById('gen-loading').classList.add('hidden');
        document.getElementById('generate-btn').disabled = false;
    }
}

// Optimize molecule
async function optimizeMolecule() {
    const smiles = document.getElementById('template-smiles').value.trim();

    if (!smiles) {
        showError('Please enter a SMILES string to optimize');
        return;
    }

    // Show loading
    document.getElementById('gen-loading').classList.remove('hidden');
    document.getElementById('gen-error').classList.add('hidden');
    document.getElementById('optimize-btn').disabled = true;

    try {
        const response = await fetch('/api/optimize_molecule', {
            method: 'POST',
            headers: {
                'Content-Type': 'application/json'
            },
            body: JSON.stringify({
                smiles: smiles,
                num_variants: 50,
                num_final: 5
            })
        });

        const data = await response.json();

        if (response.ok && data.success) {
            displayMolecules(data.optimized_molecules, true);
        } else {
            showError(data.error || 'Failed to optimize molecule');
        }
    } catch (error) {
        showError('Network error: ' + error.message);
    } finally {
        document.getElementById('gen-loading').classList.add('hidden');
        document.getElementById('optimize-btn').disabled = false;
    }
}

// Evaluate molecule
async function evaluateMolecule() {
    const smiles = document.getElementById('template-smiles').value.trim();

    if (!smiles) {
        showError('Please enter a SMILES string to evaluate');
        return;
    }

    // Show loading
    document.getElementById('gen-loading').classList.remove('hidden');
    document.getElementById('gen-error').classList.add('hidden');

    try {
        const response = await fetch('/api/evaluate_molecule', {
            method: 'POST',
            headers: {
                'Content-Type': 'application/json'
            },
            body: JSON.stringify({
                smiles: smiles
            })
        });

        const data = await response.json();

        if (response.ok && data.success) {
            displayEvaluation(data.evaluation);
        } else {
            showError(data.error || 'Failed to evaluate molecule');
        }
    } catch (error) {
        showError('Network error: ' + error.message);
    } finally {
        document.getElementById('gen-loading').classList.add('hidden');
    }
}

// Display molecules
function displayMolecules(molecules, isOptimized = false) {
    const resultsSection = document.getElementById('results-section');
    const moleculeResults = document.getElementById('molecule-results');

    resultsSection.classList.remove('hidden');
    moleculeResults.innerHTML = '';

    if (molecules.length === 0) {
        moleculeResults.innerHTML = '<p class="no-results">No molecules generated. Try adjusting the parameters.</p>';
        return;
    }

    molecules.forEach((mol, index) => {
        const card = createMoleculeCard(mol, index + 1);
        moleculeResults.appendChild(card);
    });
}

// Create molecule card
function createMoleculeCard(mol, rank) {
    const card = document.createElement('div');
    card.className = 'molecule-card';

    // Determine status color
    const patentStatus = mol.is_patent_safe ? 'safe' : 'warning';
    const admetStatus = mol.admet_score >= 0.7 ? 'good' : mol.admet_score >= 0.5 ? 'ok' : 'poor';

    card.innerHTML = `
        <div class="molecule-header">
            <h3>분자 #${rank}</h3>
            <div class="combined-score">
                <span class="score-label">종합 점수:</span>
                <span class="score-value">${(mol.combined_score * 100).toFixed(1)}%</span>
            </div>
        </div>

        <div class="molecule-smiles">
            <strong>SMILES:</strong>
            <code>${mol.smiles}</code>
            <button onclick="copyToClipboard('${mol.smiles}')" class="copy-btn" title="Copy SMILES">📋</button>
        </div>

        <div class="molecule-scores">
            <div class="score-item">
                <span class="score-label">ADMET:</span>
                <div class="score-bar">
                    <div class="score-fill ${admetStatus}" style="width: ${mol.admet_score * 100}%"></div>
                </div>
                <span class="score-value">${(mol.admet_score * 100).toFixed(1)}%</span>
            </div>

            <div class="score-item">
                <span class="score-label">특허 회피:</span>
                <div class="score-bar">
                    <div class="score-fill ${patentStatus}" style="width: ${mol.patent_avoidance_score * 100}%"></div>
                </div>
                <span class="score-value">${(mol.patent_avoidance_score * 100).toFixed(1)}%</span>
            </div>
        </div>

        <div class="molecule-status">
            <span class="status-badge ${patentStatus}">
                ${mol.is_patent_safe ? '✓ 특허 안전' : '⚠ 특허 위험'}
            </span>
        </div>

        <div class="molecule-details">
            <button onclick="showDetails(${rank - 1})" class="details-btn">상세 정보</button>
        </div>
    `;

    // Store molecule data in card
    card.dataset.moleculeData = JSON.stringify(mol);

    return card;
}

// Display evaluation
function displayEvaluation(evaluation) {
    const resultsSection = document.getElementById('results-section');
    const moleculeResults = document.getElementById('molecule-results');

    resultsSection.classList.remove('hidden');
    moleculeResults.innerHTML = '';

    const card = document.createElement('div');
    card.className = 'evaluation-card';

    const admet = evaluation.admet;
    const patent = evaluation.patent;

    card.innerHTML = `
        <h2>분자 평가 결과</h2>

        <div class="eval-smiles">
            <strong>SMILES:</strong> <code>${evaluation.smiles}</code>
        </div>

        <div class="eval-overall">
            <h3>종합 점수: ${(evaluation.combined_score * 100).toFixed(1)}%</h3>
            <p class="recommendation">${evaluation.recommendation}</p>
        </div>

        <div class="eval-section">
            <h3>ADMET 분석 (점수: ${(admet.overall_score * 100).toFixed(1)}%)</h3>

            <div class="eval-category">
                <h4>흡수 (Absorption): ${(admet.absorption.score * 100).toFixed(1)}%</h4>
                <ul>
                    <li>Caco-2 투과성: ${admet.absorption.caco2_permeability.class}</li>
                    <li>생체이용률: ${(admet.absorption.bioavailability.score * 100).toFixed(1)}%</li>
                    <li>용해도: ${admet.absorption.solubility.class} (LogS: ${admet.absorption.solubility.logS})</li>
                    <li>Lipinski 규칙: ${admet.absorption.bioavailability.lipinski_pass ? '통과 ✓' : '실패 ✗'}</li>
                </ul>
            </div>

            <div class="eval-category">
                <h4>분포 (Distribution): ${(admet.distribution.score * 100).toFixed(1)}%</h4>
                <ul>
                    <li>혈장 단백질 결합: ${admet.distribution.plasma_protein_binding.class} (${admet.distribution.plasma_protein_binding.percentage}%)</li>
                    <li>BBB 투과성: ${admet.distribution.bbb_permeability.class}</li>
                    <li>분포 부피: ${admet.distribution.volume_distribution.class}</li>
                </ul>
            </div>

            <div class="eval-category">
                <h4>대사 (Metabolism): ${(admet.metabolism.score * 100).toFixed(1)}%</h4>
                <ul>
                    <li>CYP 저해: ${admet.metabolism.cyp_inhibition.inhibits ? '예 ⚠' : '아니오 ✓'}</li>
                    <li>대사 안정성: ${admet.metabolism.metabolic_stability.class}</li>
                </ul>
            </div>

            <div class="eval-category">
                <h4>배설 (Excretion): ${(admet.excretion.score * 100).toFixed(1)}%</h4>
                <ul>
                    <li>신장 제거: ${admet.excretion.renal_clearance.class}</li>
                    <li>반감기: ${admet.excretion.half_life.class}</li>
                </ul>
            </div>

            <div class="eval-category">
                <h4>독성 (Toxicity): ${(admet.toxicity.score * 100).toFixed(1)}%</h4>
                <ul>
                    <li>독성 등급: ${admet.toxicity.toxicity_class}</li>
                    <li>PAINS: ${admet.toxicity.pains.is_pains ? '검출됨 ⚠' : '없음 ✓'}</li>
                    <li>반응성 그룹: ${admet.toxicity.reactive_groups.count}개</li>
                    <li>돌연변이 유발성: ${admet.toxicity.mutagenicity.predicted ? '예측됨 ⚠' : '없음 ✓'}</li>
                </ul>
            </div>

            <div class="eval-category">
                <h4>약물 유사성: ${(admet.druglikeness.score * 100).toFixed(1)}%</h4>
                <ul>
                    <li>Lipinski 규칙: ${admet.druglikeness.lipinski.pass ? '통과 ✓' : `실패 (위반 ${admet.druglikeness.lipinski.violations}개) ✗`}</li>
                    <li>Veber 규칙: ${admet.druglikeness.veber.pass ? '통과 ✓' : '실패 ✗'}</li>
                    <li>QED: ${admet.druglikeness.qed.toFixed(2)}</li>
                </ul>
            </div>
        </div>

        <div class="eval-section">
            <h3>특허 유사성 분석</h3>
            <p><strong>상태:</strong> ${patent.status}</p>
            <p><strong>최대 유사성:</strong> ${(patent.max_similarity * 100).toFixed(1)}%</p>
            <p><strong>회피 점수:</strong> ${(patent.avoidance_score * 100).toFixed(1)}%</p>

            ${patent.similar_patents && patent.similar_patents.length > 0 ? `
                <h4>유사 특허 (상위 ${Math.min(3, patent.similar_patents.length)}개):</h4>
                <ul>
                    ${patent.similar_patents.slice(0, 3).map(p => `
                        <li>
                            <strong>${p.patent_id}</strong>: ${p.title}
                            <br>유사도: ${(p.similarity * 100).toFixed(1)}%
                            <br>SMILES: <code>${p.smiles}</code>
                        </li>
                    `).join('')}
                </ul>
            ` : '<p>유사한 특허가 발견되지 않았습니다 ✓</p>'}
        </div>
    `;

    moleculeResults.appendChild(card);
}

// Show detailed information
function showDetails(index) {
    const cards = document.querySelectorAll('.molecule-card');
    const card = cards[index];
    const molData = JSON.parse(card.dataset.moleculeData);

    // Create modal or detailed view
    alert(`분자 세부 정보:\n\nSMILES: ${molData.smiles}\n종합 점수: ${molData.combined_score}\nADMET: ${molData.admet_score}\n특허 회피: ${molData.patent_avoidance_score}\n특허 안전: ${molData.is_patent_safe}`);

    // TODO: Implement better modal display
}

// Copy to clipboard
function copyToClipboard(text) {
    navigator.clipboard.writeText(text).then(() => {
        // Show temporary success message
        const btn = event.target;
        const originalText = btn.textContent;
        btn.textContent = '✓';
        setTimeout(() => {
            btn.textContent = originalText;
        }, 1000);
    }).catch(err => {
        console.error('Failed to copy:', err);
    });
}

// Show error
function showError(message) {
    const errorDiv = document.getElementById('gen-error');
    errorDiv.textContent = message;
    errorDiv.classList.remove('hidden');

    // Auto-hide after 5 seconds
    setTimeout(() => {
        errorDiv.classList.add('hidden');
    }, 5000);
}

// Initialize
document.addEventListener('DOMContentLoaded', () => {
    console.log('Molecular Generator Frontend Initialized');
});
