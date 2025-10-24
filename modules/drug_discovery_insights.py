"""
Drug Discovery Insights Module
Extracts actionable drug discovery insights from literature and patents
"""
import json
from typing import List, Dict, Optional
from collections import defaultdict, Counter
import numpy as np
from modules.literature_collector import LiteratureCollector
from modules.patent_collector import PatentCollector
from modules.llm_analyzer import LLMAnalyzer
import config


class DrugDiscoveryInsights:
    """Generates comprehensive drug discovery insights"""

    def __init__(self):
        self.literature_collector = LiteratureCollector()
        self.patent_collector = PatentCollector()
        self.llm_analyzer = LLMAnalyzer()

    def analyze_research_area(self, query: str, max_literature: int = 50,
                             max_patents: int = 30) -> Dict:
        """
        Comprehensive analysis of a research area

        Args:
            query: Research query (e.g., "EGFR inhibitor cancer")
            max_literature: Maximum number of articles to analyze
            max_patents: Maximum number of patents to analyze

        Returns:
            Comprehensive insights
        """
        print(f"\n{'='*60}")
        print(f"DRUG DISCOVERY INSIGHTS ANALYSIS")
        print(f"Query: {query}")
        print(f"{'='*60}\n")

        # Step 1: Collect literature
        print("Step 1: Collecting scientific literature...")
        articles = self.literature_collector.search_and_fetch(query, max_literature)
        lit_stats = self.literature_collector.get_statistics(articles)
        print(f"  Collected: {len(articles)} articles")

        # Step 2: Collect patents
        print("\nStep 2: Collecting patents...")
        patents = self.patent_collector.search_google_patents(query, max_patents)
        patent_landscape = self.patent_collector.analyze_patent_landscape(patents)
        print(f"  Collected: {len(patents)} patents")

        # Step 3: Extract drug targets
        print("\nStep 3: Extracting drug targets...")
        targets = self._extract_targets_from_articles(articles)
        print(f"  Identified: {len(targets)} potential targets")

        # Step 4: Identify mechanisms of action
        print("\nStep 4: Analyzing mechanisms of action...")
        mechanisms = self._extract_mechanisms(articles[:10])
        print(f"  Analyzed: {len(mechanisms)} mechanisms")

        # Step 5: Clinical insights
        print("\nStep 5: Extracting clinical insights...")
        clinical = self._extract_clinical_insights(articles[:20])
        print(f"  Extracted clinical data")

        # Step 6: Competitive analysis
        print("\nStep 6: Performing competitive analysis...")
        competitive = self._competitive_analysis(patents, articles)
        print(f"  Analyzed competitive landscape")

        # Step 7: Generate strategic recommendations
        print("\nStep 7: Generating strategic recommendations...")
        recommendations = self._generate_recommendations(
            articles, patents, targets, clinical, competitive
        )
        print(f"  Generated recommendations")

        # Compile results
        results = {
            'query': query,
            'summary': {
                'total_articles': len(articles),
                'total_patents': len(patents),
                'total_targets': len(targets),
                'analysis_timestamp': 'current'
            },
            'literature_statistics': lit_stats,
            'patent_landscape': patent_landscape,
            'drug_targets': targets,
            'mechanisms_of_action': mechanisms,
            'clinical_insights': clinical,
            'competitive_analysis': competitive,
            'strategic_recommendations': recommendations,
            'key_articles': self._select_key_articles(articles, 5),
            'key_patents': self._select_key_patents(patents, 5)
        }

        print(f"\n{'='*60}")
        print("ANALYSIS COMPLETE")
        print(f"{'='*60}\n")

        return results

    def _extract_targets_from_articles(self, articles: List[Dict]) -> List[Dict]:
        """Extract drug targets from articles"""
        targets = []

        # Use simple keyword extraction for demonstration
        # In production, use LLM analysis

        target_keywords = [
            'EGFR', 'VEGFR', 'HER2', 'PD-1', 'PD-L1', 'CTLA-4',
            'BCR-ABL', 'ALK', 'ROS1', 'BRAF', 'MEK', 'mTOR',
            'PI3K', 'AKT', 'JAK', 'STAT', 'CDK4', 'CDK6',
            'PARP', 'HDAC', 'proteasome', 'kinase', 'receptor'
        ]

        target_counts = Counter()

        for article in articles[:30]:
            text = f"{article.get('title', '')} {article.get('abstract', '')}".upper()

            for keyword in target_keywords:
                if keyword.upper() in text:
                    target_counts[keyword] += 1

        # Convert to structured format
        for target, count in target_counts.most_common(15):
            targets.append({
                'name': target,
                'mention_count': count,
                'confidence': min(count / len(articles) * 10, 1.0),
                'category': self._categorize_target(target)
            })

        return targets

    def _categorize_target(self, target: str) -> str:
        """Categorize drug target"""
        target_upper = target.upper()

        if any(k in target_upper for k in ['KINASE', 'EGFR', 'VEGFR', 'ALK', 'ROS1', 'JAK']):
            return 'Kinase'
        elif any(k in target_upper for k in ['PD-1', 'PD-L1', 'CTLA-4']):
            return 'Immune Checkpoint'
        elif any(k in target_upper for k in ['RECEPTOR']):
            return 'Receptor'
        elif any(k in target_upper for k in ['PARP', 'HDAC']):
            return 'Enzyme'
        else:
            return 'Other'

    def _extract_mechanisms(self, articles: List[Dict]) -> List[Dict]:
        """Extract mechanisms of action"""
        mechanisms = []

        # Simplified extraction for demonstration
        mechanism_keywords = {
            'inhibition': ['inhibit', 'block', 'antagonist'],
            'activation': ['activate', 'agonist', 'stimulate'],
            'degradation': ['degrade', 'protac', 'degrader'],
            'modulation': ['modulate', 'regulate']
        }

        for article in articles[:10]:
            text = f"{article.get('title', '')} {article.get('abstract', '')}".lower()

            for mech_type, keywords in mechanism_keywords.items():
                for keyword in keywords:
                    if keyword in text:
                        mechanisms.append({
                            'type': mech_type,
                            'source': article.get('title', ''),
                            'pmid': article.get('pmid', ''),
                            'keyword': keyword
                        })
                        break

        # Remove duplicates and limit
        seen = set()
        unique_mechanisms = []
        for m in mechanisms:
            key = (m['type'], m['source'])
            if key not in seen:
                seen.add(key)
                unique_mechanisms.append(m)

        return unique_mechanisms[:15]

    def _extract_clinical_insights(self, articles: List[Dict]) -> Dict:
        """Extract clinical insights"""
        clinical = {
            'clinical_trials': [],
            'efficacy_data': [],
            'safety_signals': [],
            'biomarkers': []
        }

        # Simple keyword-based extraction
        trial_keywords = ['phase I', 'phase II', 'phase III', 'clinical trial', 'randomized']
        efficacy_keywords = ['efficacy', 'response rate', 'survival', 'progression-free']
        safety_keywords = ['adverse event', 'toxicity', 'side effect', 'safety']
        biomarker_keywords = ['biomarker', 'predictor', 'prognostic', 'diagnostic']

        for article in articles:
            text = f"{article.get('title', '')} {article.get('abstract', '')}".lower()

            # Clinical trials
            for keyword in trial_keywords:
                if keyword in text:
                    clinical['clinical_trials'].append({
                        'title': article.get('title', ''),
                        'pmid': article.get('pmid', ''),
                        'keyword': keyword
                    })
                    break

            # Efficacy
            for keyword in efficacy_keywords:
                if keyword in text:
                    clinical['efficacy_data'].append({
                        'title': article.get('title', ''),
                        'pmid': article.get('pmid', ''),
                        'keyword': keyword
                    })
                    break

            # Safety
            for keyword in safety_keywords:
                if keyword in text:
                    clinical['safety_signals'].append({
                        'title': article.get('title', ''),
                        'pmid': article.get('pmid', ''),
                        'keyword': keyword
                    })
                    break

            # Biomarkers
            for keyword in biomarker_keywords:
                if keyword in text:
                    clinical['biomarkers'].append({
                        'title': article.get('title', ''),
                        'pmid': article.get('pmid', ''),
                        'keyword': keyword
                    })
                    break

        # Limit results
        for key in clinical:
            clinical[key] = clinical[key][:10]

        return clinical

    def _competitive_analysis(self, patents: List[Dict], articles: List[Dict]) -> Dict:
        """Perform competitive analysis"""
        # Analyze patent assignees
        assignee_counts = Counter()
        for patent in patents:
            assignee = patent.get('assignee', 'Unknown')
            assignee_counts[assignee] += 1

        top_players = [
            {'company': company, 'patent_count': count}
            for company, count in assignee_counts.most_common(10)
        ]

        # Analyze publication trends
        author_orgs = Counter()
        for article in articles:
            authors = article.get('authors', [])
            if authors:
                # Simplified - in production, extract actual affiliations
                author_orgs['Academic Institutions'] += 1

        # Technology trends
        tech_trends = self._analyze_technology_trends(patents, articles)

        return {
            'top_players': top_players,
            'research_institutions': [
                {'name': org, 'publication_count': count}
                for org, count in author_orgs.most_common(10)
            ],
            'technology_trends': tech_trends,
            'market_concentration': self._calculate_market_concentration(assignee_counts)
        }

    def _analyze_technology_trends(self, patents: List[Dict], articles: List[Dict]) -> List[Dict]:
        """Analyze technology trends"""
        trends = []

        tech_keywords = {
            'Small Molecules': ['small molecule', 'inhibitor', 'compound'],
            'Antibodies': ['antibody', 'mab', 'immunoglobulin'],
            'Gene Therapy': ['gene therapy', 'viral vector', 'crispr'],
            'Cell Therapy': ['car-t', 'cell therapy', 'adoptive'],
            'RNA Therapeutics': ['rna', 'sirna', 'antisense', 'mrna'],
            'Protein Degraders': ['protac', 'degrader', 'e3 ligase']
        }

        for tech, keywords in tech_keywords.items():
            count = 0
            for patent in patents:
                text = f"{patent.get('title', '')} {patent.get('abstract', '')}".lower()
                if any(kw in text for kw in keywords):
                    count += 1

            for article in articles:
                text = f"{article.get('title', '')} {article.get('abstract', '')}".lower()
                if any(kw in text for kw in keywords):
                    count += 1

            if count > 0:
                trends.append({
                    'technology': tech,
                    'mention_count': count,
                    'trend': 'Growing' if count > 5 else 'Emerging'
                })

        return sorted(trends, key=lambda x: x['mention_count'], reverse=True)

    def _calculate_market_concentration(self, assignee_counts: Counter) -> Dict:
        """Calculate market concentration metrics"""
        total = sum(assignee_counts.values())
        if total == 0:
            return {'hhi': 0, 'top3_share': 0}

        # Herfindahl-Hirschman Index
        hhi = sum((count/total)**2 for count in assignee_counts.values()) * 10000

        # Top 3 market share
        top3 = sum(count for _, count in assignee_counts.most_common(3))
        top3_share = (top3 / total * 100) if total > 0 else 0

        return {
            'hhi': round(hhi, 2),
            'top3_share': round(top3_share, 2),
            'interpretation': self._interpret_hhi(hhi)
        }

    def _interpret_hhi(self, hhi: float) -> str:
        """Interpret HHI value"""
        if hhi < 1500:
            return "Competitive market"
        elif hhi < 2500:
            return "Moderately concentrated"
        else:
            return "Highly concentrated"

    def _generate_recommendations(self, articles: List[Dict], patents: List[Dict],
                                 targets: List[Dict], clinical: Dict,
                                 competitive: Dict) -> Dict:
        """Generate strategic recommendations"""
        recommendations = {
            'high_potential_targets': [],
            'white_space_opportunities': [],
            'partnership_opportunities': [],
            'risk_factors': [],
            'investment_priorities': []
        }

        # High potential targets (high mention count, diverse research)
        for target in targets[:5]:
            if target['confidence'] > 0.5:
                recommendations['high_potential_targets'].append({
                    'target': target['name'],
                    'rationale': f"Mentioned in {target['mention_count']} publications",
                    'confidence': target['confidence']
                })

        # White space opportunities (low patent density, high research activity)
        patent_count = len(patents)
        article_count = len(articles)

        if article_count > patent_count * 2:
            recommendations['white_space_opportunities'].append({
                'area': 'Novel mechanisms',
                'rationale': 'High research activity but lower patent density',
                'opportunity_score': 0.8
            })

        # Partnership opportunities
        top_players = competitive.get('top_players', [])[:3]
        for player in top_players:
            recommendations['partnership_opportunities'].append({
                'organization': player['company'],
                'rationale': f"Leading player with {player['patent_count']} patents",
                'type': 'Licensing or collaboration'
            })

        # Risk factors
        if patent_count > 20:
            recommendations['risk_factors'].append({
                'risk': 'High patent density',
                'severity': 'Medium',
                'mitigation': 'Conduct detailed freedom-to-operate analysis'
            })

        # Investment priorities
        tech_trends = competitive.get('technology_trends', [])
        for trend in tech_trends[:3]:
            recommendations['investment_priorities'].append({
                'area': trend['technology'],
                'priority': 'High' if trend['trend'] == 'Growing' else 'Medium',
                'rationale': f"{trend['trend']} technology with {trend['mention_count']} mentions"
            })

        return recommendations

    def _select_key_articles(self, articles: List[Dict], n: int = 5) -> List[Dict]:
        """Select most relevant articles"""
        # For now, just return first N
        # In production, rank by citations, recency, relevance
        return [
            {
                'pmid': a.get('pmid', ''),
                'title': a.get('title', ''),
                'journal': a.get('journal', ''),
                'publication_date': a.get('publication_date', ''),
                'url': a.get('url', '')
            }
            for a in articles[:n]
        ]

    def _select_key_patents(self, patents: List[Dict], n: int = 5) -> List[Dict]:
        """Select most relevant patents"""
        # Sort by citations
        sorted_patents = sorted(
            patents,
            key=lambda x: x.get('citations_count', 0),
            reverse=True
        )

        return [
            {
                'patent_number': p.get('patent_number', ''),
                'title': p.get('title', ''),
                'assignee': p.get('assignee', ''),
                'filing_date': p.get('filing_date', ''),
                'citations': p.get('citations_count', 0),
                'url': p.get('url', '')
            }
            for p in sorted_patents[:n]
        ]

    def generate_report(self, insights: Dict) -> str:
        """Generate formatted text report"""
        report = f"""
DRUG DISCOVERY INSIGHTS REPORT
{'='*80}

Query: {insights['query']}
Analysis Date: {insights['summary']['analysis_timestamp']}

SUMMARY
{'-'*80}
- Total Articles Analyzed: {insights['summary']['total_articles']}
- Total Patents Analyzed: {insights['summary']['total_patents']}
- Drug Targets Identified: {insights['summary']['total_targets']}

KEY DRUG TARGETS
{'-'*80}
"""

        for i, target in enumerate(insights['drug_targets'][:10], 1):
            report += f"{i}. {target['name']} ({target['category']}) - " \
                     f"Confidence: {target['confidence']:.2f}\n"

        report += f"""
COMPETITIVE LANDSCAPE
{'-'*80}
Top Players:
"""

        for i, player in enumerate(insights['competitive_analysis']['top_players'][:5], 1):
            report += f"{i}. {player['company']} - {player['patent_count']} patents\n"

        report += f"""
STRATEGIC RECOMMENDATIONS
{'-'*80}
High-Potential Targets:
"""

        for i, rec in enumerate(insights['strategic_recommendations']['high_potential_targets'][:5], 1):
            report += f"{i}. {rec['target']}: {rec['rationale']}\n"

        report += f"""
{'-'*80}
End of Report
"""

        return report


if __name__ == "__main__":
    # Test
    print("Drug Discovery Insights System initialized")
    insights = DrugDiscoveryInsights()
    print("Ready for analysis")
