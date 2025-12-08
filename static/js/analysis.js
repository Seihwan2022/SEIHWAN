/**
 * Medical Literature & Patent Analysis System
 * Frontend JavaScript
 */

let currentData = null;

$(document).ready(function() {
    console.log('Analysis system loaded');

    // Event Listeners
    $('#analyzeBtn').click(performAnalysis);
    $('#searchQuery').keypress(function(e) {
        if (e.which === 13) {
            performAnalysis();
        }
    });

    // Tab switching
    $('.tab').click(function() {
        const tabName = $(this).data('tab');
        switchTab(tabName);
    });

    // Export buttons
    $('#exportJson').click(exportAsJson);
    $('#exportReport').click(exportReport);
});

/**
 * Perform analysis
 */
function performAnalysis() {
    const query = $('#searchQuery').val().trim();
    const maxLiterature = parseInt($('#maxLiterature').val());
    const maxPatents = parseInt($('#maxPatents').val());

    if (!query) {
        showError('Please enter a search query');
        return;
    }

    // Show loading
    $('#loadingIndicator').show();
    $('#resultsSection').hide();
    $('#errorDisplay').hide();
    $('#analyzeBtn').prop('disabled', true);
    $('.btn-text').hide();
    $('.btn-loading').show();

    // Make API call
    $.ajax({
        url: '/api/analyze',
        method: 'POST',
        contentType: 'application/json',
        data: JSON.stringify({
            query: query,
            max_literature: maxLiterature,
            max_patents: maxPatents
        }),
        timeout: 300000, // 5 minutes
        success: function(data) {
            currentData = data;
            displayResults(data);
            $('#loadingIndicator').hide();
            $('#resultsSection').show();
        },
        error: function(xhr, status, error) {
            console.error('Analysis error:', error);
            let errorMsg = 'Analysis failed. Please try again.';
            if (xhr.responseJSON && xhr.responseJSON.error) {
                errorMsg = xhr.responseJSON.error;
            }
            showError(errorMsg);
            $('#loadingIndicator').hide();
        },
        complete: function() {
            $('#analyzeBtn').prop('disabled', false);
            $('.btn-text').show();
            $('.btn-loading').hide();
        }
    });
}

/**
 * Display analysis results
 */
function displayResults(data) {
    console.log('Displaying results:', data);

    // Update summary cards
    $('#totalArticles').text(data.summary.total_articles);
    $('#totalPatents').text(data.summary.total_patents);
    $('#totalTargets').text(data.summary.total_targets);
    $('#totalPlayers').text(data.competitive_analysis.top_players.length);

    // Display each section
    displayOverview(data);
    displayDrugTargets(data.drug_targets);
    displayClinicalInsights(data.clinical_insights);
    displayCompetitiveAnalysis(data.competitive_analysis);
    displayRecommendations(data.strategic_recommendations);
    displayKeyLiterature(data.key_articles);
    displayKeyPatents(data.key_patents);
}

/**
 * Display overview tab
 */
function displayOverview(data) {
    // Query info
    $('#queryInfo').html(`
        <p><strong>Search Query:</strong> ${data.query}</p>
        <p><strong>Analysis Date:</strong> ${new Date().toLocaleDateString()}</p>
        <p><strong>Articles Analyzed:</strong> ${data.summary.total_articles}</p>
        <p><strong>Patents Analyzed:</strong> ${data.summary.total_patents}</p>
    `);

    // Literature timeline
    if (data.literature_statistics.year_distribution) {
        const years = data.literature_statistics.year_distribution.map(d => d[0]);
        const counts = data.literature_statistics.year_distribution.map(d => d[1]);

        Plotly.newPlot('literatureTimeline', [{
            x: years,
            y: counts,
            type: 'bar',
            marker: { color: '#2563eb' }
        }], {
            title: 'Publications by Year',
            xaxis: { title: 'Year' },
            yaxis: { title: 'Number of Publications' }
        });
    }

    // Patent timeline
    if (data.patent_landscape.year_distribution) {
        const years = data.patent_landscape.year_distribution.map(d => d[0]);
        const counts = data.patent_landscape.year_distribution.map(d => d[1]);

        Plotly.newPlot('patentTimeline', [{
            x: years,
            y: counts,
            type: 'bar',
            marker: { color: '#7c3aed' }
        }], {
            title: 'Patents by Year',
            xaxis: { title: 'Year' },
            yaxis: { title: 'Number of Patents' }
        });
    }

    // Top journals
    if (data.literature_statistics.top_journals) {
        const journals = data.literature_statistics.top_journals.slice(0, 10);
        const names = journals.map(j => j[0]);
        const counts = journals.map(j => j[1]);

        Plotly.newPlot('topJournals', [{
            y: names.reverse(),
            x: counts.reverse(),
            type: 'bar',
            orientation: 'h',
            marker: { color: '#10b981' }
        }], {
            title: 'Top Publishing Journals',
            xaxis: { title: 'Number of Publications' },
            margin: { l: 200 }
        });
    }

    // Technology trends
    if (data.competitive_analysis.technology_trends) {
        const trends = data.competitive_analysis.technology_trends;
        const techs = trends.map(t => t.technology);
        const counts = trends.map(t => t.mention_count);

        Plotly.newPlot('technologyTrends', [{
            labels: techs,
            values: counts,
            type: 'pie',
            marker: {
                colors: ['#2563eb', '#7c3aed', '#10b981', '#f59e0b', '#ef4444', '#8b5cf6']
            }
        }], {
            title: 'Technology Distribution'
        });
    }
}

/**
 * Display drug targets
 */
function displayDrugTargets(targets) {
    if (!targets || targets.length === 0) {
        $('#targetsTable').html('<p>No drug targets identified.</p>');
        return;
    }

    let html = '<table><thead><tr><th>Rank</th><th>Target</th><th>Category</th><th>Mentions</th><th>Confidence</th></tr></thead><tbody>';

    targets.forEach((target, index) => {
        const confidence = (target.confidence * 100).toFixed(0);
        html += `
            <tr>
                <td>${index + 1}</td>
                <td><strong>${target.name}</strong></td>
                <td><span class="badge badge-primary">${target.category}</span></td>
                <td>${target.mention_count}</td>
                <td>
                    <div style="background: #e2e8f0; border-radius: 10px; height: 20px; width: 100px;">
                        <div style="background: #2563eb; height: 100%; width: ${confidence}%; border-radius: 10px;"></div>
                    </div>
                    ${confidence}%
                </td>
            </tr>
        `;
    });

    html += '</tbody></table>';
    $('#targetsTable').html(html);

    // Target categories chart
    const categoryCounts = {};
    targets.forEach(t => {
        categoryCounts[t.category] = (categoryCounts[t.category] || 0) + 1;
    });

    const categories = Object.keys(categoryCounts);
    const counts = Object.values(categoryCounts);

    Plotly.newPlot('targetCategories', [{
        labels: categories,
        values: counts,
        type: 'pie'
    }], {
        title: 'Target Categories Distribution'
    });
}

/**
 * Display clinical insights
 */
function displayClinicalInsights(clinical) {
    // Clinical trials
    let trialsHtml = '';
    if (clinical.clinical_trials && clinical.clinical_trials.length > 0) {
        clinical.clinical_trials.forEach(trial => {
            trialsHtml += `
                <div class="list-item">
                    <h4>${trial.title}</h4>
                    <p>PMID: <a href="https://pubmed.ncbi.nlm.nih.gov/${trial.pmid}/" target="_blank">${trial.pmid}</a></p>
                    <span class="badge badge-primary">${trial.keyword}</span>
                </div>
            `;
        });
    } else {
        trialsHtml = '<p>No clinical trial information found.</p>';
    }
    $('#clinicalTrials').html(trialsHtml);

    // Efficacy data
    let efficacyHtml = '';
    if (clinical.efficacy_data && clinical.efficacy_data.length > 0) {
        clinical.efficacy_data.forEach(data => {
            efficacyHtml += `
                <div class="list-item">
                    <h4>${data.title}</h4>
                    <p>PMID: <a href="https://pubmed.ncbi.nlm.nih.gov/${data.pmid}/" target="_blank">${data.pmid}</a></p>
                    <span class="badge badge-success">${data.keyword}</span>
                </div>
            `;
        });
    } else {
        efficacyHtml = '<p>No efficacy data found.</p>';
    }
    $('#efficacyData').html(efficacyHtml);

    // Safety signals
    let safetyHtml = '';
    if (clinical.safety_signals && clinical.safety_signals.length > 0) {
        clinical.safety_signals.forEach(signal => {
            safetyHtml += `
                <div class="list-item">
                    <h4>${signal.title}</h4>
                    <p>PMID: <a href="https://pubmed.ncbi.nlm.nih.gov/${signal.pmid}/" target="_blank">${signal.pmid}</a></p>
                    <span class="badge badge-warning">${signal.keyword}</span>
                </div>
            `;
        });
    } else {
        safetyHtml = '<p>No safety signals found.</p>';
    }
    $('#safetySignals').html(safetyHtml);

    // Biomarkers
    let biomarkersHtml = '';
    if (clinical.biomarkers && clinical.biomarkers.length > 0) {
        clinical.biomarkers.forEach(biomarker => {
            biomarkersHtml += `
                <div class="list-item">
                    <h4>${biomarker.title}</h4>
                    <p>PMID: <a href="https://pubmed.ncbi.nlm.nih.gov/${biomarker.pmid}/" target="_blank">${biomarker.pmid}</a></p>
                    <span class="badge badge-primary">${biomarker.keyword}</span>
                </div>
            `;
        });
    } else {
        biomarkersHtml = '<p>No biomarker information found.</p>';
    }
    $('#biomarkers').html(biomarkersHtml);
}

/**
 * Display competitive analysis
 */
function displayCompetitiveAnalysis(competitive) {
    // Market concentration
    if (competitive.market_concentration) {
        $('#marketConcentration').html(`
            <p><strong>HHI Index:</strong> ${competitive.market_concentration.hhi}</p>
            <p><strong>Top 3 Market Share:</strong> ${competitive.market_concentration.top3_share}%</p>
            <p><strong>Interpretation:</strong> ${competitive.market_concentration.interpretation}</p>
        `);
    }

    // Top assignees
    if (competitive.top_players && competitive.top_players.length > 0) {
        const companies = competitive.top_players.map(p => p.company);
        const counts = competitive.top_players.map(p => p.patent_count);

        Plotly.newPlot('topAssignees', [{
            y: companies.slice(0, 10).reverse(),
            x: counts.slice(0, 10).reverse(),
            type: 'bar',
            orientation: 'h',
            marker: { color: '#2563eb' }
        }], {
            title: 'Top Patent Holders',
            xaxis: { title: 'Number of Patents' },
            margin: { l: 200 }
        });
    }

    // Research institutions
    if (competitive.research_institutions && competitive.research_institutions.length > 0) {
        const institutions = competitive.research_institutions.map(i => i.name);
        const counts = competitive.research_institutions.map(i => i.publication_count);

        Plotly.newPlot('topInstitutions', [{
            y: institutions.slice(0, 10).reverse(),
            x: counts.slice(0, 10).reverse(),
            type: 'bar',
            orientation: 'h',
            marker: { color: '#10b981' }
        }], {
            title: 'Top Research Institutions',
            xaxis: { title: 'Number of Publications' },
            margin: { l: 200 }
        });
    }
}

/**
 * Display recommendations
 */
function displayRecommendations(recommendations) {
    // High potential targets
    let html = '';
    if (recommendations.high_potential_targets && recommendations.high_potential_targets.length > 0) {
        recommendations.high_potential_targets.forEach(rec => {
            html += `
                <div class="recommendation-item">
                    <h4>${rec.target}</h4>
                    <p>${rec.rationale}</p>
                    <span class="badge badge-success">Confidence: ${(rec.confidence * 100).toFixed(0)}%</span>
                </div>
            `;
        });
    } else {
        html = '<p>No specific target recommendations available.</p>';
    }
    $('#highPotentialTargets').html(html);

    // White space opportunities
    html = '';
    if (recommendations.white_space_opportunities && recommendations.white_space_opportunities.length > 0) {
        recommendations.white_space_opportunities.forEach(opp => {
            html += `
                <div class="recommendation-item">
                    <h4>${opp.area}</h4>
                    <p>${opp.rationale}</p>
                    <span class="badge badge-primary">Opportunity Score: ${(opp.opportunity_score * 100).toFixed(0)}%</span>
                </div>
            `;
        });
    } else {
        html = '<p>No white space opportunities identified.</p>';
    }
    $('#whiteSpaceOpportunities').html(html);

    // Partnership opportunities
    html = '';
    if (recommendations.partnership_opportunities && recommendations.partnership_opportunities.length > 0) {
        recommendations.partnership_opportunities.forEach(partner => {
            html += `
                <div class="recommendation-item">
                    <h4>${partner.organization}</h4>
                    <p>${partner.rationale}</p>
                    <span class="badge badge-primary">${partner.type}</span>
                </div>
            `;
        });
    } else {
        html = '<p>No partnership opportunities identified.</p>';
    }
    $('#partnershipOpportunities').html(html);

    // Risk factors
    html = '';
    if (recommendations.risk_factors && recommendations.risk_factors.length > 0) {
        recommendations.risk_factors.forEach(risk => {
            const badgeClass = risk.severity === 'High' ? 'badge-danger' :
                              risk.severity === 'Medium' ? 'badge-warning' : 'badge-success';
            html += `
                <div class="recommendation-item">
                    <h4>${risk.risk}</h4>
                    <p><strong>Mitigation:</strong> ${risk.mitigation}</p>
                    <span class="badge ${badgeClass}">${risk.severity} Risk</span>
                </div>
            `;
        });
    } else {
        html = '<p>No significant risk factors identified.</p>';
    }
    $('#riskFactors').html(html);

    // Investment priorities
    html = '';
    if (recommendations.investment_priorities && recommendations.investment_priorities.length > 0) {
        recommendations.investment_priorities.forEach(priority => {
            const badgeClass = priority.priority === 'High' ? 'badge-danger' :
                              priority.priority === 'Medium' ? 'badge-warning' : 'badge-success';
            html += `
                <div class="recommendation-item">
                    <h4>${priority.area}</h4>
                    <p>${priority.rationale}</p>
                    <span class="badge ${badgeClass}">${priority.priority} Priority</span>
                </div>
            `;
        });
    } else {
        html = '<p>No investment priorities identified.</p>';
    }
    $('#investmentPriorities').html(html);
}

/**
 * Display key literature
 */
function displayKeyLiterature(articles) {
    let html = '';

    if (articles && articles.length > 0) {
        articles.forEach((article, index) => {
            html += `
                <div class="reference-item">
                    <h4>${index + 1}. ${article.title}</h4>
                    <p><strong>Journal:</strong> ${article.journal}</p>
                    <p><strong>Publication Date:</strong> ${article.publication_date}</p>
                    <p><strong>PMID:</strong> <a href="${article.url}" target="_blank">${article.pmid}</a></p>
                </div>
            `;
        });
    } else {
        html = '<p>No key literature available.</p>';
    }

    $('#keyLiterature').html(html);
}

/**
 * Display key patents
 */
function displayKeyPatents(patents) {
    let html = '';

    if (patents && patents.length > 0) {
        patents.forEach((patent, index) => {
            html += `
                <div class="reference-item">
                    <h4>${index + 1}. ${patent.title}</h4>
                    <p><strong>Patent Number:</strong> <a href="${patent.url}" target="_blank">${patent.patent_number}</a></p>
                    <p><strong>Assignee:</strong> ${patent.assignee}</p>
                    <p><strong>Filing Date:</strong> ${patent.filing_date}</p>
                    <p><strong>Citations:</strong> ${patent.citations}</p>
                </div>
            `;
        });
    } else {
        html = '<p>No key patents available.</p>';
    }

    $('#keyPatents').html(html);
}

/**
 * Switch tabs
 */
function switchTab(tabName) {
    $('.tab').removeClass('active');
    $(`.tab[data-tab="${tabName}"]`).addClass('active');

    $('.tab-pane').removeClass('active');
    $(`#${tabName}-pane`).addClass('active');
}

/**
 * Export as JSON
 */
function exportAsJson() {
    if (!currentData) {
        showError('No data to export');
        return;
    }

    const dataStr = JSON.stringify(currentData, null, 2);
    const dataBlob = new Blob([dataStr], { type: 'application/json' });
    const url = URL.createObjectURL(dataBlob);

    const link = document.createElement('a');
    link.href = url;
    link.download = `analysis_${currentData.query.replace(/\s+/g, '_')}_${Date.now()}.json`;
    link.click();

    URL.revokeObjectURL(url);
}

/**
 * Export report
 */
function exportReport() {
    if (!currentData) {
        showError('No data to export');
        return;
    }

    window.open('/api/generate_report', '_blank');
}

/**
 * Show error message
 */
function showError(message) {
    $('#errorDisplay').html(`<strong>Error:</strong> ${message}`).show();
    setTimeout(() => {
        $('#errorDisplay').fadeOut();
    }, 5000);
}
