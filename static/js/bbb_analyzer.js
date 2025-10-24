// BBB Analyzer JavaScript

$(document).ready(function() {
    // Example buttons
    $('.example-btn').click(function() {
        const smiles = $(this).data('smiles');
        $('#smilesInput').val(smiles);
    });

    // Predict BBB button
    $('#predictBtn').click(function() {
        const smiles = $('#smilesInput').val().trim();
        if (!smiles) {
            showError('SMILES 문자열을 입력해주세요.');
            return;
        }
        predictBBB(smiles);
    });

    // Optimize button
    $('#optimizeBtn').click(function() {
        const smiles = $('#smilesInput').val().trim();
        if (!smiles) {
            showError('SMILES 문자열을 입력해주세요.');
            return;
        }
        optimizeMolecule(smiles);
    });

    // Compare button
    $('#compareBtn').click(function() {
        const smilesText = $('#compareSmilesInput').val().trim();
        if (!smilesText) {
            showError('비교할 SMILES 문자열들을 입력해주세요.');
            return;
        }
        const smilesList = smilesText.split('\n').filter(s => s.trim());
        if (smilesList.length < 2) {
            showError('최소 2개 이상의 SMILES가 필요합니다.');
            return;
        }
        compareMolecules(smilesList);
    });

    // Enter key support
    $('#smilesInput').keypress(function(e) {
        if (e.which === 13) {
            $('#predictBtn').click();
        }
    });
});

function showLoading() {
    $('#loadingIndicator').show();
    $('#errorDisplay').hide();
}

function hideLoading() {
    $('#loadingIndicator').hide();
}

function showError(message) {
    $('#errorDisplay').html(`<strong>오류:</strong> ${message}`).show();
    hideLoading();
}

function hideError() {
    $('#errorDisplay').hide();
}

function predictBBB(smiles) {
    showLoading();
    hideError();
    $('#resultsSection').hide();
    $('#optimizationSection').hide();

    $.ajax({
        url: '/api/predict_bbb',
        method: 'POST',
        contentType: 'application/json',
        data: JSON.stringify({ smiles: smiles }),
        success: function(data) {
            hideLoading();
            displayResults(data);
        },
        error: function(xhr) {
            const error = xhr.responseJSON?.error || '알 수 없는 오류가 발생했습니다.';
            showError(error);
        }
    });
}

function optimizeMolecule(smiles) {
    showLoading();
    hideError();
    $('#resultsSection').hide();
    $('#optimizationSection').hide();

    $.ajax({
        url: '/api/optimize_molecule',
        method: 'POST',
        contentType: 'application/json',
        data: JSON.stringify({ smiles: smiles }),
        success: function(data) {
            hideLoading();
            displayOptimizationResults(data);
        },
        error: function(xhr) {
            const error = xhr.responseJSON?.error || '알 수 없는 오류가 발생했습니다.';
            showError(error);
        }
    });
}

function compareMolecules(smilesList) {
    showLoading();
    hideError();
    $('#comparisonResults').empty();

    $.ajax({
        url: '/api/compare_molecules',
        method: 'POST',
        contentType: 'application/json',
        data: JSON.stringify({ smiles_list: smilesList }),
        success: function(data) {
            hideLoading();
            displayComparisonResults(data.comparison);
        },
        error: function(xhr) {
            const error = xhr.responseJSON?.error || '알 수 없는 오류가 발생했습니다.';
            showError(error);
        }
    });
}

function displayResults(data) {
    const { descriptors, prediction, smiles } = data;

    // Show results section
    $('#resultsSection').show();

    // Molecule info
    $('#moleculeInfo').html(`
        <p><strong>SMILES:</strong> <code>${smiles}</code></p>
        <p><strong>Canonical SMILES:</strong> <code>${descriptors.Canonical_SMILES}</code></p>
    `);

    // Score display
    const scoreClass = getScoreClass(prediction.classification);
    $('#scoreValue').html(`${prediction.score}%`).attr('class', `score-value ${scoreClass}`);
    $('#classification').html(prediction.classification).attr('class', `classification ${scoreClass.replace('score-', '')}`);

    // BBB+ score
    const bbbPlusClass = prediction.bbb_plus_score > 0.3 ? 'score-excellent' :
                        prediction.bbb_plus_score > 0 ? 'score-moderate' : 'score-poor';
    $('#bbbPlusScore').html(prediction.bbb_plus_score.toFixed(3)).attr('class', `bbb-plus-value ${bbbPlusClass}`);

    const prob = prediction.penetration_probability;
    const probClass = prob.category.toLowerCase();
    $('#penetrationProb').html(`
        ${prob.category} 투과 확률: ${prob.probability}%<br>
        <small>신뢰도: ${prob.confidence}</small>
    `).attr('class', `penetration-prob ${probClass}`);

    // Descriptors table
    displayDescriptors(descriptors);

    // Criteria check
    displayCriteriaCheck(descriptors, prediction);

    // Violations
    displayViolations(prediction.violations, prediction.warnings);

    // Recommendations
    $('#recommendations').html(`
        <div class="recommendation-item">
            <strong>권장사항:</strong><br>
            ${prediction.recommendation}
        </div>
        ${prediction.favorable_properties.length > 0 ? `
            <div style="margin-top: 15px; padding: 15px; background: #d4edda; border-radius: 8px;">
                <strong>양호한 속성:</strong><br>
                <ul style="margin-top: 10px; padding-left: 20px;">
                    ${prediction.favorable_properties.map(p => `<li>${p}</li>`).join('')}
                </ul>
            </div>
        ` : ''}
    `);

    // Scroll to results
    $('html, body').animate({
        scrollTop: $('#resultsSection').offset().top - 20
    }, 500);
}

function displayDescriptors(descriptors) {
    const keyDescriptors = [
        { key: 'MW', label: '분자량 (MW)', unit: 'Da', range: '150-500' },
        { key: 'LogP', label: '친유성 (LogP)', unit: '', range: '1-5' },
        { key: 'TPSA', label: '극성 표면적 (TPSA)', unit: 'Ų', range: '0-90' },
        { key: 'HBD', label: 'H-결합 공여체', unit: '', range: '0-3' },
        { key: 'HBA', label: 'H-결합 수용체', unit: '', range: '0-8' },
        { key: 'RotBonds', label: '회전 가능 결합', unit: '', range: '0-8' },
        { key: 'Aromatic_Rings', label: '방향족 고리', unit: '', range: '1-4' },
        { key: 'MolMR', label: '몰 굴절률', unit: '', range: '' }
    ];

    let html = '';
    keyDescriptors.forEach(desc => {
        const value = descriptors[desc.key];
        if (value !== undefined) {
            html += `
                <div class="descriptor-item">
                    <div class="descriptor-label">${desc.label}</div>
                    <div class="descriptor-value">${value.toFixed(2)} ${desc.unit}</div>
                    ${desc.range ? `<div class="descriptor-range">CNS 기준: ${desc.range}</div>` : ''}
                </div>
            `;
        }
    });

    $('#descriptorsTable').html(html);

    // Create chart
    createDescriptorsChart(descriptors);
}

function createDescriptorsChart(descriptors) {
    const ctx = document.getElementById('descriptorsChart');
    if (!ctx) return;

    // Destroy existing chart if any
    if (window.descriptorsChart) {
        window.descriptorsChart.destroy();
    }

    const data = {
        labels: ['MW (×0.2)', 'LogP (×20)', 'TPSA', 'HBD (×10)', 'HBA (×10)', 'RotBonds (×10)'],
        datasets: [{
            label: '현재 값',
            data: [
                descriptors.MW * 0.2,
                descriptors.LogP * 20,
                descriptors.TPSA,
                descriptors.HBD * 10,
                descriptors.HBA * 10,
                descriptors.RotBonds * 10
            ],
            backgroundColor: 'rgba(102, 126, 234, 0.5)',
            borderColor: 'rgba(102, 126, 234, 1)',
            borderWidth: 2
        }]
    };

    window.descriptorsChart = new Chart(ctx, {
        type: 'radar',
        data: data,
        options: {
            responsive: true,
            maintainAspectRatio: true,
            scales: {
                r: {
                    beginAtZero: true,
                    max: 100
                }
            },
            plugins: {
                legend: {
                    display: false
                }
            }
        }
    });
}

function displayCriteriaCheck(descriptors, prediction) {
    const criteria = [
        { key: 'MW', range: [150, 500], label: '분자량' },
        { key: 'LogP', range: [1, 5], label: '친유성' },
        { key: 'TPSA', range: [0, 90], label: '극성 표면적' },
        { key: 'HBD', range: [0, 3], label: 'H-결합 공여체' },
        { key: 'HBA', range: [0, 8], label: 'H-결합 수용체' },
        { key: 'RotBonds', range: [0, 8], label: '회전 가능 결합' }
    ];

    let html = '<div class="criteria-grid">';

    criteria.forEach(crit => {
        const value = descriptors[crit.key];
        const [min, max] = crit.range;
        const pass = value >= min && value <= max;

        html += `
            <div class="criteria-item ${pass ? 'pass' : 'fail'}">
                <div class="criteria-property">${pass ? '✓' : '✗'} ${crit.label}</div>
                <div class="criteria-details">
                    현재: ${value.toFixed(2)} | 기준: ${min}-${max}
                </div>
            </div>
        `;
    });

    html += '</div>';
    html += `<p style="margin-top: 15px; font-weight: 600;">충족도: ${prediction.meets_criteria}</p>`;

    $('#criteriaCheck').html(html);
}

function displayViolations(violations, warnings) {
    let html = '';

    if (violations.length === 0 && warnings.length === 0) {
        html = '<p style="color: #28a745; font-weight: 600;">모든 CNS 약물 기준을 충족합니다!</p>';
    } else {
        if (violations.length > 0) {
            html += '<h4 style="color: #dc3545; margin-bottom: 10px;">위반 사항:</h4>';
            violations.forEach(v => {
                const severityClass = `violation-${v.severity}`;
                html += `
                    <div class="violation-item ${severityClass}">
                        <div class="violation-header">
                            ${v.property} - ${v.severity === 'high' ? '높음' : v.severity === 'medium' ? '중간' : '낮음'} 심각도
                        </div>
                        <div class="violation-details">
                            현재 값: ${v.value.toFixed(2)} |
                            허용 범위: ${v.range[0]}-${v.range[1]}
                        </div>
                    </div>
                `;
            });
        }

        if (warnings.length > 0) {
            html += '<h4 style="color: #ffc107; margin-top: 20px; margin-bottom: 10px;">경고:</h4>';
            warnings.forEach(w => {
                html += `
                    <div class="violation-item violation-low">
                        <div class="violation-details">${w}</div>
                    </div>
                `;
            });
        }
    }

    $('#violations').html(html);
}

function displayOptimizationResults(data) {
    const { molecule, optimization_targets, suggested_modifications, summary, action_plan } = data;

    // Show optimization section
    $('#optimizationSection').show();
    $('#resultsSection').hide();

    // Summary
    $('#optimizationSummary').html(`
        <div style="background: #e7f3ff; padding: 20px; border-radius: 8px; border-left: 4px solid #007bff;">
            <h4>현재 상태</h4>
            <p><strong>BBB 점수:</strong> ${molecule.current_score}%</p>
            <p><strong>BBB+ 점수:</strong> ${molecule.bbb_plus_score.toFixed(3)}</p>
            <p><strong>분류:</strong> ${molecule.classification}</p>
            <hr style="margin: 15px 0;">
            <p>${summary}</p>
        </div>
    `);

    // Priority targets
    displayOptimizationTargets(optimization_targets);

    // Suggested modifications
    displayModifications(suggested_modifications);

    // Action plan
    if (action_plan && action_plan.length > 0) {
        let planHtml = '<ol>';
        action_plan.forEach(step => {
            planHtml += `<li>${step}</li>`;
        });
        planHtml += '</ol>';
        $('#actionPlan').html(planHtml);
    }

    // Scaffold suggestions
    if (optimization_targets.scaffold_suggestions) {
        displayScaffolds(optimization_targets.scaffold_suggestions);
    }

    // Scroll to optimization section
    $('html, body').animate({
        scrollTop: $('#optimizationSection').offset().top - 20
    }, 500);
}

function displayOptimizationTargets(targets) {
    let html = '';

    if (targets.priority && targets.priority.length > 0) {
        html += '<h4 style="color: #dc3545;">우선순위 (높음):</h4>';
        targets.priority.forEach(target => {
            html += createTargetItem(target, 'high');
        });
    }

    if (targets.secondary && targets.secondary.length > 0) {
        html += '<h4 style="color: #ffc107; margin-top: 20px;">2차 우선순위:</h4>';
        targets.secondary.forEach(target => {
            html += createTargetItem(target, 'medium');
        });
    }

    if (!html) {
        html = '<p style="color: #28a745;">최적화가 필요한 우선순위 대상이 없습니다.</p>';
    }

    $('#priorityTargets').html(html);
}

function createTargetItem(target, priority) {
    return `
        <div class="target-item target-${priority}">
            <div style="font-weight: 600; margin-bottom: 10px;">
                ${target.property}: ${target.current_value.toFixed(2)}
                (목표: ${target.target_range[0]}-${target.target_range[1]})
            </div>
            ${target.strategies && target.strategies.length > 0 ? `
                <div style="margin-top: 10px;">
                    <strong>전략:</strong>
                    <ul class="strategy-list">
                        ${target.strategies.map(s => `<li>${s}</li>`).join('')}
                    </ul>
                </div>
            ` : ''}
        </div>
    `;
}

function displayModifications(modifications) {
    if (!modifications || modifications.length === 0) {
        $('#suggestedModifications').html('<p>제안할 수정사항이 없습니다.</p>');
        return;
    }

    let html = '';
    modifications.forEach((mod, index) => {
        html += `
            <div class="modification-item" style="border-left-color: ${index < 3 ? '#667eea' : '#aaa'};">
                <div style="display: flex; justify-content: space-between; align-items: start;">
                    <div style="flex: 1;">
                        <div style="font-weight: 600; color: #667eea; margin-bottom: 5px;">
                            ${mod.type}
                        </div>
                        <div style="margin-bottom: 8px;">
                            <strong>전략:</strong> ${mod.strategy}
                        </div>
                        <div style="color: #28a745; font-size: 0.9em;">
                            <strong>예상 효과:</strong> ${mod.expected_impact}
                        </div>
                    </div>
                    <div style="text-align: right; margin-left: 20px;">
                        <div style="font-size: 0.85em; color: #666;">
                            난이도: ${mod.difficulty}
                        </div>
                        <div style="font-size: 0.85em; color: #666;">
                            우선순위: ${mod.priority}
                        </div>
                    </div>
                </div>
            </div>
        `;
    });

    $('#suggestedModifications').html(html);
}

function displayScaffolds(scaffolds) {
    if (!scaffolds || scaffolds.length === 0) {
        $('#scaffoldSuggestions').html('<p>스캐폴드 제안이 없습니다.</p>');
        return;
    }

    let html = '';
    scaffolds.forEach(scaffold => {
        html += `
            <div class="scaffold-item">
                <div class="scaffold-info">
                    <div style="font-weight: 600; font-size: 1.1em; margin-bottom: 5px;">
                        ${scaffold.name}
                    </div>
                    <div style="color: #666; font-size: 0.9em; margin-bottom: 5px;">
                        ${scaffold.description}
                    </div>
                    <code style="background: #f8f9fa; padding: 5px 10px; border-radius: 4px; font-size: 0.85em;">
                        ${scaffold.smiles}
                    </code>
                </div>
                <div class="scaffold-score">
                    ${scaffold.bbb_score.toFixed(2)}
                </div>
            </div>
        `;
    });

    $('#scaffoldSuggestions').html(html);
}

function displayComparisonResults(results) {
    if (!results || results.length === 0) {
        $('#comparisonResults').html('<p>비교 결과가 없습니다.</p>');
        return;
    }

    let html = `
        <h3 style="margin-bottom: 15px;">비교 결과 (BBB+ 점수 순)</h3>
        <table class="comparison-table">
            <thead>
                <tr>
                    <th>순위</th>
                    <th>SMILES</th>
                    <th>BBB 점수</th>
                    <th>BBB+ 점수</th>
                    <th>분류</th>
                    <th>투과 확률</th>
                </tr>
            </thead>
            <tbody>
    `;

    results.forEach((result, index) => {
        if (result.error) {
            html += `
                <tr>
                    <td>${index + 1}</td>
                    <td><code>${result.smiles}</code></td>
                    <td colspan="4" style="color: #dc3545;">오류: ${result.error}</td>
                </tr>
            `;
        } else {
            const pred = result.prediction;
            const scoreClass = getScoreClass(pred.classification);

            html += `
                <tr>
                    <td><strong>${index + 1}</strong></td>
                    <td><code style="font-size: 0.85em;">${result.smiles}</code></td>
                    <td><span class="${scoreClass}">${pred.score}%</span></td>
                    <td><strong>${pred.bbb_plus_score.toFixed(3)}</strong></td>
                    <td>${pred.classification}</td>
                    <td>${pred.penetration_probability.probability}% (${pred.penetration_probability.category})</td>
                </tr>
            `;
        }
    });

    html += '</tbody></table>';
    $('#comparisonResults').html(html);
}

function getScoreClass(classification) {
    const lower = classification.toLowerCase();
    if (lower.includes('excellent')) return 'score-excellent';
    if (lower.includes('good')) return 'score-good';
    if (lower.includes('moderate')) return 'score-moderate';
    if (lower.includes('very poor')) return 'score-very-poor';
    if (lower.includes('poor')) return 'score-poor';
    return 'score-moderate';
}
