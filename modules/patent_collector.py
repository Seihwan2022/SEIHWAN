"""
Patent Collector Module
Collects and processes pharmaceutical patents from various sources
"""
import requests
import json
import os
from datetime import datetime, timedelta
from typing import List, Dict, Optional
import time
from bs4 import BeautifulSoup
import config


class PatentCollector:
    """Collects pharmaceutical patents from patent databases"""

    def __init__(self):
        self.cache_dir = os.path.join(config.CACHE_DIR, 'patents')
        os.makedirs(self.cache_dir, exist_ok=True)
        self.max_results = config.PATENT_MAX_RESULTS

    def search_google_patents(self, query: str, max_results: Optional[int] = None) -> List[Dict]:
        """
        Search Google Patents (using web scraping as fallback)
        Note: For production, consider using USPTO Bulk Data or EPO OPS API

        Args:
            query: Search query
            max_results: Maximum number of results

        Returns:
            List of patent information
        """
        if max_results is None:
            max_results = self.max_results

        # Check cache
        cache_key = f"patent_search_{hash(query)}_{max_results}.json"
        cache_path = os.path.join(self.cache_dir, cache_key)

        if os.path.exists(cache_path):
            cache_time = datetime.fromtimestamp(os.path.getmtime(cache_path))
            if datetime.now() - cache_time < timedelta(days=config.CACHE_EXPIRY_DAYS):
                with open(cache_path, 'r') as f:
                    return json.load(f)

        # For demonstration, we'll create mock patent data
        # In production, implement actual API calls to USPTO, EPO, or patent databases
        patents = self._generate_mock_patents(query, max_results)

        # Cache results
        with open(cache_path, 'w') as f:
            json.dump(patents, f)

        return patents

    def search_uspto(self, query: str, max_results: Optional[int] = None) -> List[Dict]:
        """
        Search USPTO PatFT database
        Note: Requires proper API access for production use

        Args:
            query: Search query
            max_results: Maximum number of results

        Returns:
            List of patent information
        """
        if max_results is None:
            max_results = self.max_results

        # For now, return mock data
        # TODO: Implement actual USPTO API integration
        return self._generate_mock_patents(query, max_results)

    def _generate_mock_patents(self, query: str, max_results: int) -> List[Dict]:
        """
        Generate mock patent data for demonstration
        Replace this with actual API calls in production
        """
        patents = []

        # Common pharmaceutical patent categories
        categories = [
            "Small molecule drugs",
            "Biologics and antibodies",
            "Drug formulations",
            "Drug delivery systems",
            "Pharmaceutical compositions",
            "Treatment methods",
            "Diagnostic methods",
            "Combination therapies"
        ]

        patent_templates = [
            {
                "title_template": "Novel {compound} for treating {disease}",
                "abstract_template": "The present invention relates to pharmaceutical compositions comprising {compound} and methods of using same for the treatment of {disease}. The invention provides improved therapeutic efficacy and reduced side effects compared to existing treatments.",
            },
            {
                "title_template": "Pharmaceutical composition comprising {compound}",
                "abstract_template": "A pharmaceutical composition comprising {compound} as an active ingredient, together with pharmaceutically acceptable carriers. The composition demonstrates superior bioavailability and stability profiles.",
            },
            {
                "title_template": "Method for synthesizing {compound}",
                "abstract_template": "The invention provides improved methods for synthesizing {compound} with increased yield and purity. The method comprises novel reaction conditions and purification steps.",
            },
            {
                "title_template": "Drug delivery system for {compound}",
                "abstract_template": "A drug delivery system for controlled release of {compound}. The system provides sustained therapeutic levels and improved patient compliance.",
            },
            {
                "title_template": "{compound} combination therapy for {disease}",
                "abstract_template": "The invention relates to combination therapies comprising {compound} and one or more additional therapeutic agents for treating {disease}. The combination shows synergistic effects.",
            }
        ]

        compounds = [
            "kinase inhibitor", "EGFR inhibitor", "checkpoint inhibitor",
            "monoclonal antibody", "protein degrader", "PROTAC compound",
            "antisense oligonucleotide", "small molecule", "peptide mimetic",
            "antiviral compound", "antibacterial agent", "targeted therapy"
        ]

        diseases = [
            "cancer", "diabetes", "cardiovascular disease", "Alzheimer's disease",
            "autoimmune disorders", "infectious diseases", "metabolic disorders",
            "neurodegenerative diseases", "inflammatory conditions", "viral infections"
        ]

        assignees = [
            "Pfizer Inc.", "Merck & Co.", "Johnson & Johnson", "Novartis AG",
            "Roche Holding AG", "GlaxoSmithKline", "AstraZeneca", "Bristol-Myers Squibb",
            "Eli Lilly and Company", "Sanofi", "AbbVie Inc.", "Gilead Sciences",
            "Amgen Inc.", "Biogen Inc.", "Regeneron Pharmaceuticals"
        ]

        import random
        random.seed(hash(query))

        for i in range(min(max_results, 50)):
            template = random.choice(patent_templates)
            compound = random.choice(compounds)
            disease = random.choice(diseases)

            year = random.randint(2015, 2024)
            month = random.randint(1, 12)
            day = random.randint(1, 28)

            patent = {
                "patent_number": f"US{10000000 + i + hash(query) % 1000000}B2",
                "title": template["title_template"].format(compound=compound, disease=disease),
                "abstract": template["abstract_template"].format(compound=compound, disease=disease),
                "inventors": [
                    f"John Smith",
                    f"Jane Doe",
                    f"Robert Johnson"
                ],
                "assignee": random.choice(assignees),
                "filing_date": f"{year}-{month:02d}-{day:02d}",
                "publication_date": f"{year}-{month:02d}-{day:02d}",
                "patent_type": random.choice(categories),
                "claims_count": random.randint(10, 50),
                "citations_count": random.randint(5, 100),
                "url": f"https://patents.google.com/patent/US{10000000 + i}B2",
                "classifications": [
                    "A61K31/00", "A61P35/00", "C07D401/00"
                ],
                "priority_country": "US",
                "legal_status": random.choice(["Active", "Pending", "Granted"]),
                "family_size": random.randint(1, 20)
            }

            patents.append(patent)

        return patents

    def analyze_patent_landscape(self, patents: List[Dict]) -> Dict:
        """
        Analyze patent landscape to identify trends and key players

        Args:
            patents: List of patent information

        Returns:
            Patent landscape analysis
        """
        if not patents:
            return {}

        # Count by assignee
        assignees = {}
        for patent in patents:
            assignee = patent.get('assignee', 'Unknown')
            assignees[assignee] = assignees.get(assignee, 0) + 1

        # Count by year
        years = {}
        for patent in patents:
            filing_date = patent.get('filing_date', '')
            if filing_date:
                year = filing_date.split('-')[0]
                years[year] = years.get(year, 0) + 1

        # Count by type
        types = {}
        for patent in patents:
            patent_type = patent.get('patent_type', 'Unknown')
            types[patent_type] = types.get(patent_type, 0) + 1

        # Legal status distribution
        legal_status = {}
        for patent in patents:
            status = patent.get('legal_status', 'Unknown')
            legal_status[status] = legal_status.get(status, 0) + 1

        # Top patents by citations
        top_patents = sorted(
            patents,
            key=lambda x: x.get('citations_count', 0),
            reverse=True
        )[:10]

        return {
            'total_patents': len(patents),
            'top_assignees': sorted(assignees.items(), key=lambda x: x[1], reverse=True)[:10],
            'year_distribution': sorted(years.items(), key=lambda x: x[0], reverse=True),
            'type_distribution': sorted(types.items(), key=lambda x: x[1], reverse=True),
            'legal_status_distribution': legal_status,
            'top_cited_patents': [
                {
                    'patent_number': p['patent_number'],
                    'title': p['title'],
                    'citations': p['citations_count'],
                    'assignee': p['assignee']
                }
                for p in top_patents
            ],
            'date_range': {
                'earliest': min(years.keys()) if years else None,
                'latest': max(years.keys()) if years else None
            }
        }

    def find_similar_patents(self, patent: Dict, all_patents: List[Dict], top_n: int = 5) -> List[Dict]:
        """
        Find similar patents based on title and abstract similarity

        Args:
            patent: Reference patent
            all_patents: List of all patents to search
            top_n: Number of similar patents to return

        Returns:
            List of similar patents
        """
        # Simple keyword-based similarity
        # In production, use embeddings or more sophisticated NLP techniques

        reference_text = f"{patent.get('title', '')} {patent.get('abstract', '')}".lower()
        reference_words = set(reference_text.split())

        similarities = []
        for other_patent in all_patents:
            if other_patent['patent_number'] == patent['patent_number']:
                continue

            other_text = f"{other_patent.get('title', '')} {other_patent.get('abstract', '')}".lower()
            other_words = set(other_text.split())

            # Jaccard similarity
            intersection = len(reference_words & other_words)
            union = len(reference_words | other_words)
            similarity = intersection / union if union > 0 else 0

            similarities.append((similarity, other_patent))

        # Sort by similarity and return top N
        similarities.sort(key=lambda x: x[0], reverse=True)
        return [patent for _, patent in similarities[:top_n]]

    def extract_key_claims(self, patent: Dict) -> List[str]:
        """
        Extract key claims from patent
        Note: This is a simplified version

        Args:
            patent: Patent information

        Returns:
            List of key claims
        """
        # In a real implementation, this would parse the actual claims section
        # For now, generate representative claims based on title and abstract

        claims = [
            f"A pharmaceutical composition comprising {patent.get('title', '').lower()}",
            f"A method of treatment using the composition of claim 1",
            f"The composition of claim 1 with improved bioavailability",
            f"A process for manufacturing the composition of claim 1"
        ]

        return claims[:patent.get('claims_count', 4)]

    def check_patent_freedom(self, patents: List[Dict], target_area: str) -> Dict:
        """
        Analyze patent freedom to operate in a specific area

        Args:
            patents: List of relevant patents
            target_area: Target technology area

        Returns:
            Freedom to operate analysis
        """
        active_patents = [p for p in patents if p.get('legal_status') == 'Active']
        pending_patents = [p for p in patents if p.get('legal_status') == 'Pending']

        # Identify potential blocking patents
        blocking_patents = []
        for patent in active_patents[:10]:  # Top 10 most relevant
            blocking_patents.append({
                'patent_number': patent['patent_number'],
                'title': patent['title'],
                'assignee': patent['assignee'],
                'expiry_estimate': self._estimate_expiry(patent),
                'risk_level': 'High' if patent.get('citations_count', 0) > 50 else 'Medium'
            })

        return {
            'total_active_patents': len(active_patents),
            'total_pending_patents': len(pending_patents),
            'potential_blocking_patents': blocking_patents,
            'top_competitors': list(set([p['assignee'] for p in active_patents[:20]])),
            'recommendation': self._generate_fto_recommendation(len(blocking_patents))
        }

    def _estimate_expiry(self, patent: Dict) -> str:
        """Estimate patent expiry date (20 years from filing)"""
        filing_date = patent.get('filing_date', '')
        if filing_date:
            try:
                year = int(filing_date.split('-')[0])
                expiry_year = year + 20
                return f"{expiry_year}"
            except:
                pass
        return "Unknown"

    def _generate_fto_recommendation(self, blocking_count: int) -> str:
        """Generate freedom to operate recommendation"""
        if blocking_count == 0:
            return "Low risk: No significant blocking patents identified"
        elif blocking_count <= 3:
            return "Medium risk: Few blocking patents - consider design-around or licensing"
        else:
            return "High risk: Multiple blocking patents - detailed FTO analysis recommended"


if __name__ == "__main__":
    # Test the collector
    collector = PatentCollector()
    patents = collector.search_google_patents("EGFR inhibitor cancer", max_results=20)

    print(f"\nCollected {len(patents)} patents")
    if patents:
        print(f"\nFirst patent:")
        print(f"Number: {patents[0]['patent_number']}")
        print(f"Title: {patents[0]['title']}")
        print(f"Assignee: {patents[0]['assignee']}")

        print("\n\nPatent Landscape Analysis:")
        landscape = collector.analyze_patent_landscape(patents)
        print(f"Total patents: {landscape['total_patents']}")
        print(f"Top assignee: {landscape['top_assignees'][0]}")
