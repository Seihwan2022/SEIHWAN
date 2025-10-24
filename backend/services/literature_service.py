"""
Literature Search Service
Integrates PubMed and Semantic Scholar APIs for searching 26.5M+ papers
"""
import requests
from typing import List, Dict, Any, Optional
from datetime import datetime
import time


class LiteratureService:
    """Service for searching scientific literature"""

    def __init__(self, pubmed_api_key='', semantic_scholar_api_key=''):
        self.pubmed_api_key = pubmed_api_key
        self.semantic_scholar_api_key = semantic_scholar_api_key
        self.pubmed_base = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils'
        self.semantic_scholar_base = 'https://api.semanticscholar.org/graph/v1'

    def search(self, query: str, limit: int = 10, sources: List[str] = None) -> Dict[str, Any]:
        """
        Search scientific literature across multiple sources

        Args:
            query: Search query
            limit: Maximum number of results
            sources: List of sources to search ['pubmed', 'semantic_scholar']

        Returns:
            Dictionary with papers from all sources
        """
        if sources is None:
            sources = ['pubmed', 'semantic_scholar']

        results = {
            'query': query,
            'total_found': 0,
            'papers': [],
            'sources': {}
        }

        if 'pubmed' in sources:
            pubmed_results = self._search_pubmed(query, limit)
            results['sources']['pubmed'] = {
                'count': len(pubmed_results),
                'papers': pubmed_results
            }
            results['papers'].extend(pubmed_results)

        if 'semantic_scholar' in sources:
            semantic_results = self._search_semantic_scholar(query, limit)
            results['sources']['semantic_scholar'] = {
                'count': len(semantic_results),
                'papers': semantic_results
            }
            results['papers'].extend(semantic_results)

        results['total_found'] = len(results['papers'])

        # Remove duplicates by DOI
        results['papers'] = self._deduplicate_papers(results['papers'])
        results['total_found'] = len(results['papers'])

        return results

    def _search_pubmed(self, query: str, limit: int) -> List[Dict[str, Any]]:
        """Search PubMed database"""
        try:
            # Step 1: Search for PMIDs
            search_url = f"{self.pubmed_base}/esearch.fcgi"
            search_params = {
                'db': 'pubmed',
                'term': query,
                'retmax': limit,
                'retmode': 'json',
                'sort': 'relevance'
            }

            if self.pubmed_api_key:
                search_params['api_key'] = self.pubmed_api_key

            response = requests.get(search_url, params=search_params, timeout=10)
            response.raise_for_status()
            search_data = response.json()

            pmids = search_data.get('esearchresult', {}).get('idlist', [])

            if not pmids:
                return []

            # Step 2: Fetch details for PMIDs
            time.sleep(0.34)  # Rate limiting (3 requests/second without API key)

            fetch_url = f"{self.pubmed_base}/esummary.fcgi"
            fetch_params = {
                'db': 'pubmed',
                'id': ','.join(pmids),
                'retmode': 'json'
            }

            if self.pubmed_api_key:
                fetch_params['api_key'] = self.pubmed_api_key

            response = requests.get(fetch_url, params=fetch_params, timeout=10)
            response.raise_for_status()
            fetch_data = response.json()

            papers = []
            for pmid in pmids:
                article = fetch_data.get('result', {}).get(pmid, {})
                if article:
                    papers.append({
                        'pmid': pmid,
                        'title': article.get('title', ''),
                        'authors': [author.get('name', '') for author in article.get('authors', [])],
                        'journal': article.get('fulljournalname', ''),
                        'year': article.get('pubdate', '').split()[0] if article.get('pubdate') else '',
                        'doi': article.get('elocationid', '').replace('doi: ', ''),
                        'abstract': '',  # Would need additional API call
                        'source': 'pubmed',
                        'url': f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/"
                    })

            return papers

        except Exception as e:
            print(f"PubMed search error: {str(e)}")
            return []

    def _search_semantic_scholar(self, query: str, limit: int) -> List[Dict[str, Any]]:
        """Search Semantic Scholar"""
        try:
            url = f"{self.semantic_scholar_base}/paper/search"
            headers = {}

            if self.semantic_scholar_api_key:
                headers['x-api-key'] = self.semantic_scholar_api_key

            params = {
                'query': query,
                'limit': limit,
                'fields': 'paperId,title,abstract,authors,year,citationCount,venue,publicationDate,doi,url'
            }

            response = requests.get(url, headers=headers, params=params, timeout=10)
            response.raise_for_status()
            data = response.json()

            papers = []
            for paper in data.get('data', []):
                papers.append({
                    'paper_id': paper.get('paperId', ''),
                    'title': paper.get('title', ''),
                    'authors': [author.get('name', '') for author in paper.get('authors', [])],
                    'journal': paper.get('venue', ''),
                    'year': str(paper.get('year', '')),
                    'doi': paper.get('doi', ''),
                    'abstract': paper.get('abstract', ''),
                    'citations': paper.get('citationCount', 0),
                    'source': 'semantic_scholar',
                    'url': paper.get('url', '')
                })

            return papers

        except Exception as e:
            print(f"Semantic Scholar search error: {str(e)}")
            return []

    def get_paper_details(self, paper_id: str, source: str = 'pubmed') -> Optional[Dict[str, Any]]:
        """
        Get detailed information about a specific paper

        Args:
            paper_id: PMID for PubMed or paper ID for Semantic Scholar
            source: 'pubmed' or 'semantic_scholar'

        Returns:
            Detailed paper information including abstract
        """
        if source == 'pubmed':
            return self._get_pubmed_details(paper_id)
        elif source == 'semantic_scholar':
            return self._get_semantic_scholar_details(paper_id)
        return None

    def _get_pubmed_details(self, pmid: str) -> Optional[Dict[str, Any]]:
        """Get detailed PubMed article information"""
        try:
            url = f"{self.pubmed_base}/efetch.fcgi"
            params = {
                'db': 'pubmed',
                'id': pmid,
                'retmode': 'xml'
            }

            if self.pubmed_api_key:
                params['api_key'] = self.pubmed_api_key

            response = requests.get(url, params=params, timeout=10)
            response.raise_for_status()

            # Parse XML (simplified - in production use xml.etree or lxml)
            xml_text = response.text

            # Extract abstract (simplified extraction)
            abstract = ''
            if '<AbstractText>' in xml_text:
                start = xml_text.find('<AbstractText>') + 14
                end = xml_text.find('</AbstractText>', start)
                abstract = xml_text[start:end]

            return {
                'pmid': pmid,
                'abstract': abstract,
                'full_text_available': False,
                'url': f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/"
            }

        except Exception as e:
            print(f"Error fetching PubMed details: {str(e)}")
            return None

    def _get_semantic_scholar_details(self, paper_id: str) -> Optional[Dict[str, Any]]:
        """Get detailed Semantic Scholar paper information"""
        try:
            url = f"{self.semantic_scholar_base}/paper/{paper_id}"
            headers = {}

            if self.semantic_scholar_api_key:
                headers['x-api-key'] = self.semantic_scholar_api_key

            params = {
                'fields': 'paperId,title,abstract,authors,year,citationCount,references,citations,venue,publicationDate,doi,url'
            }

            response = requests.get(url, headers=headers, params=params, timeout=10)
            response.raise_for_status()
            paper = response.json()

            return {
                'paper_id': paper.get('paperId', ''),
                'title': paper.get('title', ''),
                'abstract': paper.get('abstract', ''),
                'authors': [author.get('name', '') for author in paper.get('authors', [])],
                'year': paper.get('year', ''),
                'citations': paper.get('citationCount', 0),
                'references_count': len(paper.get('references', [])),
                'venue': paper.get('venue', ''),
                'doi': paper.get('doi', ''),
                'url': paper.get('url', '')
            }

        except Exception as e:
            print(f"Error fetching Semantic Scholar details: {str(e)}")
            return None

    def _deduplicate_papers(self, papers: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
        """Remove duplicate papers based on DOI or title"""
        seen_dois = set()
        seen_titles = set()
        unique_papers = []

        for paper in papers:
            doi = paper.get('doi', '')
            title = paper.get('title', '').lower()

            # Check DOI first (most reliable)
            if doi and doi in seen_dois:
                continue

            # Then check title
            if title in seen_titles:
                continue

            if doi:
                seen_dois.add(doi)
            if title:
                seen_titles.add(title)

            unique_papers.append(paper)

        return unique_papers

    def search_by_gene(self, gene: str, limit: int = 10) -> Dict[str, Any]:
        """Search papers related to a specific gene"""
        query = f"{gene}[Gene] AND (cancer OR tumor OR oncology)"
        return self.search(query, limit, sources=['pubmed'])

    def search_by_disease(self, disease: str, limit: int = 10) -> Dict[str, Any]:
        """Search papers related to a specific disease"""
        query = f"{disease}[Disease] AND (treatment OR therapy OR mechanism)"
        return self.search(query, limit, sources=['pubmed', 'semantic_scholar'])

    def search_by_drug(self, drug: str, limit: int = 10) -> Dict[str, Any]:
        """Search papers related to a specific drug"""
        query = f"{drug}[Drug] AND (mechanism OR efficacy OR clinical trial)"
        return self.search(query, limit, sources=['pubmed'])
