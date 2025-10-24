// Clinical Trial Prediction JavaScript

let probabilityChart = null;

$(document).ready(function() {
    // Load example data button
    $('#loadExample').click(function() {
        loadExampleData();
    });

    // Form submission
    $('#predictionForm').submit(function(e) {
        e.preventDefault();
        predictClinicalSuccess();
    });
});

function loadExampleData() {
    $.ajax({
        url: '/api/example_data',
        method: 'GET',
        success: function(response) {
            if (response.success) {
                populateFormWithData(response.example_data);
                showMessage('Example data loaded successfully', 'success');
            }
        },
        error: function(xhr) {
            showMessage('Failed to load example data', 'error');
        }
    });
}

function populateFormWithData(data) {
    $('#compoundName').val(data.compound_name || '');

    // Drug properties
    $('#molecularWeight').val(data.drug_properties.molecular_weight);
    $('#logp').val(data.drug_properties.logp);
    $('#hDonors').val(data.drug_properties.h_donors);
    $('#hAcceptors').val(data.drug_properties.h_acceptors);
    $('#tpsa').val(data.drug_properties.tpsa);

    // Efficacy data
    $('#ic50').val(data.efficacy_data.ic50_nm || '');
    $('#selectivity').val(data.efficacy_data.selectivity_ratio);
    $('#inVivoResponse').val(data.efficacy_data.in_vivo_response_percent);
    $('#bioavailability').val(data.efficacy_data.oral_bioavailability_percent);

    // Toxicity data
    $('#therapeuticIndex').val(data.toxicity_data.therapeutic_index);
    $('#herg').val(data.toxicity_data.herg_ic50_um);
    $('#genotoxic').val(data.toxicity_data.genotoxic.toString());
    $('#hepatotoxicity').val(data.toxicity_data.hepatotoxicity_risk);
    $('#noael').val(data.toxicity_data.noael_mg_kg);

    // Disease and target
    $('#diseaseArea').val(data.disease_area);
    $('#targetClass').val(data.target_class);

    // Additional factors
    if (data.additional_factors) {
        $('#novelMechanism').prop('checked', data.additional_factors.novel_mechanism || false);
        $('#biomarker').prop('checked', data.additional_factors.biomarker_available || false);
        $('#priorClinical').prop('checked', data.additional_factors.prior_clinical_data || false);
    }
}

function collectFormData() {
    return {
        compound_name: $('#compoundName').val() || 'Unknown Compound',
        drug_properties: {
            molecular_weight: parseFloat($('#molecularWeight').val()),
            logp: parseFloat($('#logp').val()),
            h_donors: parseInt($('#hDonors').val()),
            h_acceptors: parseInt($('#hAcceptors').val()),
            tpsa: parseFloat($('#tpsa').val())
        },
        efficacy_data: {
            ic50_nm: $('#ic50').val() ? parseFloat($('#ic50').val()) : null,
            selectivity_ratio: parseFloat($('#selectivity').val()),
            in_vivo_response_percent: parseFloat($('#inVivoResponse').val()),
            oral_bioavailability_percent: parseFloat($('#bioavailability').val())
        },
        toxicity_data: {
            therapeutic_index: parseFloat($('#therapeuticIndex').val()),
            herg_ic50_um: parseFloat($('#herg').val()),
            genotoxic: $('#genotoxic').val() === 'true',
            hepatotoxicity_risk: $('#hepatotoxicity').val(),
            noael_mg_kg: parseFloat($('#noael').val())
        },
        disease_area: $('#diseaseArea').val(),
        target_class: $('#targetClass').val(),
        additional_factors: {
            novel_mechanism: $('#novelMechanism').is(':checked'),
            biomarker_available: $('#biomarker').is(':checked'),
            prior_clinical_data: $('#priorClinical').is(':checked')
        }
    };
}

function predictClinicalSuccess() {
    const data = collectFormData();

    // Show loading
    $('#loadingOverlay').fadeIn();

    $.ajax({
        url: '/api/predict_clinical_success',
        method: 'POST',
        contentType: 'application/json',
        data: JSON.stringify(data),
        success: function(response) {
            $('#loadingOverlay').fadeOut();
            if (response.success) {
                displayResults(response);
                $('#resultsSection').slideDown();
                $('html, body').animate({
                    scrollTop: $('#resultsSection').offset().top - 100
                }, 500);
            }
        },
        error: function(xhr) {
            $('#loadingOverlay').fadeOut();
            const error = xhr.responseJSON || {};
            let errorMsg = 'Prediction failed: ' + (error.error || 'Unknown error');
            if (error.details) {
                if (Array.isArray(error.details)) {
                    errorMsg += '\n\n' + error.details.join('\n');
                } else {
                    errorMsg += '\n\n' + error.details;
                }
            }
            alert(errorMsg);
        }
    });
}

function displayResults(response) {
    const { compound_name, predictions, recommendations, development_strategy } = response;

    // Display compound info
    $('#compoundInfo').html(`<strong>Compound:</strong> ${compound_name}`);

    // Display probabilities
    displayProbabilities(predictions);

    // Display component scores
    displayScores(predictions.scores);

    // Display risk factors
    displayRiskFactors(predictions.risk_factors);

    // Display recommendations
    displayRecommendations(recommendations);

    // Display development strategy
    displayTimeline(development_strategy.timeline);
    displayCostEstimates(development_strategy.cost_estimates);
    displayTrialDesign(development_strategy.trial_design);
    displayRiskMitigation(development_strategy.risk_mitigation);
}

function displayProbabilities(predictions) {
    // Phase I
    const p1 = predictions.phase_1;
    $('#phase1Prob').text((p1.probability * 100).toFixed(1) + '%');
    $('#phase1CI').text(`CI: ${(p1.confidence_interval[0] * 100).toFixed(1)}% - ${(p1.confidence_interval[1] * 100).toFixed(1)}%`);
    $('#phase1Bar').css('width', (p1.probability * 100) + '%');

    // Phase II
    const p2 = predictions.phase_2;
    $('#phase2Prob').text((p2.probability * 100).toFixed(1) + '%');
    $('#phase2CI').text(`CI: ${(p2.confidence_interval[0] * 100).toFixed(1)}% - ${(p2.confidence_interval[1] * 100).toFixed(1)}%`);
    $('#phase2Bar').css('width', (p2.probability * 100) + '%');

    // Phase III
    const p3 = predictions.phase_3;
    $('#phase3Prob').text((p3.probability * 100).toFixed(1) + '%');
    $('#phase3CI').text(`CI: ${(p3.confidence_interval[0] * 100).toFixed(1)}% - ${(p3.confidence_interval[1] * 100).toFixed(1)}%`);
    $('#phase3Bar').css('width', (p3.probability * 100) + '%');

    // Overall
    const overall = predictions.overall;
    $('#overallProb').text((overall.probability * 100).toFixed(1) + '%');
    $('#overallCI').text(`CI: ${(overall.confidence_interval[0] * 100).toFixed(1)}% - ${(overall.confidence_interval[1] * 100).toFixed(1)}%`);
    $('#overallBar').css('width', (overall.probability * 100) + '%');

    // Draw chart
    drawProbabilityChart(predictions);
}

function drawProbabilityChart(predictions) {
    const ctx = document.getElementById('probabilityChart').getContext('2d');

    if (probabilityChart) {
        probabilityChart.destroy();
    }

    probabilityChart = new Chart(ctx, {
        type: 'bar',
        data: {
            labels: ['Phase I', 'Phase II', 'Phase III', 'Overall'],
            datasets: [{
                label: 'Success Probability (%)',
                data: [
                    predictions.phase_1.probability * 100,
                    predictions.phase_2.probability * 100,
                    predictions.phase_3.probability * 100,
                    predictions.overall.probability * 100
                ],
                backgroundColor: [
                    'rgba(16, 185, 129, 0.8)',
                    'rgba(59, 130, 246, 0.8)',
                    'rgba(139, 92, 246, 0.8)',
                    'rgba(251, 191, 36, 0.8)'
                ],
                borderColor: [
                    'rgb(16, 185, 129)',
                    'rgb(59, 130, 246)',
                    'rgb(139, 92, 246)',
                    'rgb(251, 191, 36)'
                ],
                borderWidth: 2
            }]
        },
        options: {
            responsive: true,
            maintainAspectRatio: true,
            plugins: {
                legend: {
                    display: false
                },
                title: {
                    display: true,
                    text: 'Clinical Trial Success Probabilities',
                    font: {
                        size: 16
                    }
                }
            },
            scales: {
                y: {
                    beginAtZero: true,
                    max: 100,
                    ticks: {
                        callback: function(value) {
                            return value + '%';
                        }
                    }
                }
            }
        }
    });
}

function displayScores(scores) {
    const scoreLabels = {
        drug_properties: 'Drug Properties',
        efficacy: 'Efficacy',
        toxicity: 'Toxicity/Safety'
    };

    let html = '';
    for (const [key, value] of Object.entries(scores)) {
        html += `
            <div class="score-item">
                <h4>${scoreLabels[key] || key}</h4>
                <div class="score-value">${value.toFixed(2)}</div>
            </div>
        `;
    }
    $('#scoresGrid').html(html);
}

function displayRiskFactors(riskFactors) {
    if (riskFactors.length === 0) {
        $('#riskFactors').html('<p style="color: #10b981; font-weight: 600;">No significant risk factors identified</p>');
        return;
    }

    let html = '';
    riskFactors.forEach(risk => {
        const impactClass = risk.impact.toLowerCase();
        html += `
            <div class="risk-item ${impactClass}">
                <h4>
                    <span class="risk-badge ${impactClass}">${risk.impact}</span>
                    ${risk.risk}
                </h4>
                <p><strong>Category:</strong> ${risk.category}</p>
                <p>${risk.description}</p>
            </div>
        `;
    });
    $('#riskFactors').html(html);
}

function displayRecommendations(recommendations) {
    let html = '';
    recommendations.forEach(rec => {
        const priorityClass = rec.priority.toLowerCase();
        html += `
            <div class="recommendation-item priority-${priorityClass}">
                <div class="priority-badge">${rec.priority} Priority</div>
                <h4>${rec.recommendation}</h4>
                <p>${rec.rationale}</p>
            </div>
        `;
    });
    $('#recommendations').html(html);
}

function displayTimeline(timeline) {
    let html = `
        <div class="timeline-summary">
            <div class="timeline-stat">
                <h4>Total Duration</h4>
                <div class="value">${timeline.total_years} years</div>
            </div>
            <div class="timeline-stat">
                <h4>Preclinical</h4>
                <div class="value">${timeline.preclinical_months} mo</div>
            </div>
            <div class="timeline-stat">
                <h4>Phase I</h4>
                <div class="value">${timeline.phase_1_months} mo</div>
            </div>
            <div class="timeline-stat">
                <h4>Phase II</h4>
                <div class="value">${timeline.phase_2_months} mo</div>
            </div>
            <div class="timeline-stat">
                <h4>Phase III</h4>
                <div class="value">${timeline.phase_3_months} mo</div>
            </div>
            <div class="timeline-stat">
                <h4>Review</h4>
                <div class="value">${timeline.review_months} mo</div>
            </div>
        </div>
        <h4 style="margin-top: 20px; margin-bottom: 15px; color: #667eea;">Key Milestones</h4>
    `;

    timeline.milestones.forEach(milestone => {
        html += `
            <div class="milestone-item">
                <strong>Month ${milestone.month}:</strong> ${milestone.milestone} <em>(${milestone.phase})</em>
            </div>
        `;
    });

    $('#timeline').html(html);
}

function displayCostEstimates(costs) {
    let html = `
        <div class="cost-grid">
            <div class="cost-item">
                <h4>Total (if successful)</h4>
                <div class="cost-value">$${costs.total_cost_if_successful}M</div>
            </div>
            <div class="cost-item">
                <h4>Expected Total</h4>
                <div class="cost-value">$${costs.expected_total_cost}M</div>
            </div>
            <div class="cost-item">
                <h4>Preclinical</h4>
                <div class="cost-value">$${costs.preclinical_cost}M</div>
            </div>
            <div class="cost-item">
                <h4>Phase I</h4>
                <div class="cost-value">$${costs.phase_1_cost}M</div>
            </div>
            <div class="cost-item">
                <h4>Phase II</h4>
                <div class="cost-value">$${costs.phase_2_cost}M</div>
            </div>
            <div class="cost-item">
                <h4>Phase III</h4>
                <div class="cost-value">$${costs.phase_3_cost}M</div>
            </div>
        </div>
        <p style="color: #6b7280; margin-top: 15px;">
            <em>Note: Expected costs account for probability of failure at each phase.
            All costs are estimates in millions USD.</em>
        </p>
    `;

    $('#costEstimates').html(html);
}

function displayTrialDesign(trialDesign) {
    let html = '';

    ['phase_1', 'phase_2', 'phase_3'].forEach(phase => {
        const phaseNum = phase.split('_')[1];
        const recommendations = trialDesign[phase];

        html += `
            <div class="trial-phase">
                <h4>Phase ${phaseNum.toUpperCase()} Recommendations</h4>
                <ul>
        `;

        recommendations.forEach(rec => {
            html += `<li>${rec}</li>`;
        });

        html += `
                </ul>
            </div>
        `;
    });

    $('#trialDesign').html(html);
}

function displayRiskMitigation(mitigationPlans) {
    if (mitigationPlans.length === 0) {
        $('#riskMitigation').html('<p style="color: #10b981;">No specific mitigation plans needed</p>');
        return;
    }

    let html = '';
    mitigationPlans.forEach(plan => {
        html += `
            <div class="mitigation-item">
                <h4>${plan.risk} <span class="risk-badge ${plan.impact.toLowerCase()}">${plan.impact}</span></h4>
                <p style="margin-bottom: 12px;"><strong>Category:</strong> ${plan.category}</p>
                <strong>Mitigation Strategies:</strong>
                <ul>
        `;

        plan.mitigation_strategies.forEach(strategy => {
            html += `<li>${strategy}</li>`;
        });

        html += `
                </ul>
            </div>
        `;
    });

    $('#riskMitigation').html(html);
}

function showMessage(message, type) {
    const alertClass = type === 'success' ? 'alert-success' : 'alert-danger';
    const alertHtml = `
        <div class="alert ${alertClass}" style="position: fixed; top: 20px; right: 20px; z-index: 10000;
             padding: 15px 25px; border-radius: 8px; background: ${type === 'success' ? '#10b981' : '#ef4444'};
             color: white; box-shadow: 0 4px 12px rgba(0,0,0,0.15);">
            ${message}
        </div>
    `;

    $('body').append(alertHtml);
    setTimeout(() => {
        $('.alert').fadeOut(() => $('.alert').remove());
    }, 3000);
}
