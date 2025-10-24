"""
Literature Collector Module
Collects and processes medical literature from PubMed
"""
import requests
import xml.etree.ElementTree as ET
import json
import os
from datetime import datetime, timedelta
from typing import List, Dict, Optional
import time
import config


class LiteratureCollector:
    """Collects medical literature from PubMed"""

    def __init__(self):
        self.base_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
        self.email = config.PUBMED_EMAIL
        self.api_key = config.PUBMED_API_KEY
        self.max_results = config.PUBMED_MAX_RESULTS
        self.cache_dir = os.path.join(config.CACHE_DIR, 'literature')
        os.makedirs(self.cache_dir, exist_ok=True)

    def search_pubmed(self, query: str, max_results: Optional[int] = None) -> List[str]:
        """
        Search PubMed for articles matching the query

        Args:
            query: Search query (e.g., "cancer drug discovery")
            max_results: Maximum number of results to return

        Returns:
            List of PubMed IDs (PMIDs)
        """
        if max_results is None:
            max_results = self.max_results

        # Check cache
        cache_key = f"search_{hash(query)}_{max_results}.json"
        cache_path = os.path.join(self.cache_dir, cache_key)

        if os.path.exists(cache_path):
            cache_time = datetime.fromtimestamp(os.path.getmtime(cache_path))
            if datetime.now() - cache_time < timedelta(days=config.CACHE_EXPIRY_DAYS):
                with open(cache_path, 'r') as f:
                    return json.load(f)

        # Build URL
        params = {
            'db': 'pubmed',
            'term': query,
            'retmax': max_results,
            'retmode': 'json',
            'email': self.email,
            'sort': 'relevance'
        }

        if self.api_key:
            params['api_key'] = self.api_key

        try:
            response = requests.get(f"{self.base_url}esearch.fcgi", params=params, timeout=30)
            response.raise_for_status()

            data = response.json()
            pmids = data.get('esearchresult', {}).get('idlist', [])

            # Cache results
            with open(cache_path, 'w') as f:
                json.dump(pmids, f)

            return pmids

        except Exception as e:
            print(f"Error searching PubMed: {e}")
            return []

    def fetch_article_details(self, pmids: List[str]) -> List[Dict]:
        """
        Fetch detailed information for a list of PMIDs

        Args:
            pmids: List of PubMed IDs

        Returns:
            List of article details
        """
        if not pmids:
            return []

        articles = []

        # Process in batches of 200 (API limit)
        batch_size = 200
        for i in range(0, len(pmids), batch_size):
            batch_pmids = pmids[i:i+batch_size]

            # Check cache for each article
            cached_articles = []
            uncached_pmids = []

            for pmid in batch_pmids:
                cache_path = os.path.join(self.cache_dir, f"article_{pmid}.json")
                if os.path.exists(cache_path):
                    cache_time = datetime.fromtimestamp(os.path.getmtime(cache_path))
                    if datetime.now() - cache_time < timedelta(days=config.CACHE_EXPIRY_DAYS):
                        with open(cache_path, 'r') as f:
                            cached_articles.append(json.load(f))
                    else:
                        uncached_pmids.append(pmid)
                else:
                    uncached_pmids.append(pmid)

            articles.extend(cached_articles)

            # Fetch uncached articles
            if uncached_pmids:
                params = {
                    'db': 'pubmed',
                    'id': ','.join(uncached_pmids),
                    'retmode': 'xml',
                    'email': self.email
                }

                if self.api_key:
                    params['api_key'] = self.api_key

                try:
                    response = requests.get(f"{self.base_url}efetch.fcgi", params=params, timeout=60)
                    response.raise_for_status()

                    # Parse XML
                    root = ET.fromstring(response.content)

                    for article in root.findall('.//PubmedArticle'):
                        article_data = self._parse_article(article)
                        if article_data:
                            articles.append(article_data)

                            # Cache article
                            cache_path = os.path.join(self.cache_dir, f"article_{article_data['pmid']}.json")
                            with open(cache_path, 'w') as f:
                                json.dump(article_data, f)

                    # Be nice to NCBI servers
                    if self.api_key:
                        time.sleep(0.1)  # 10 requests per second with API key
                    else:
                        time.sleep(0.34)  # 3 requests per second without API key

                except Exception as e:
                    print(f"Error fetching article details: {e}")

        return articles

    def _parse_article(self, article_element) -> Optional[Dict]:
        """Parse PubMed article XML into structured data"""
        try:
            medline = article_element.find('.//MedlineCitation')
            pmid_elem = medline.find('.//PMID')
            pmid = pmid_elem.text if pmid_elem is not None else None

            article_elem = medline.find('.//Article')
            if article_elem is None:
                return None

            # Title
            title_elem = article_elem.find('.//ArticleTitle')
            title = title_elem.text if title_elem is not None else ""

            # Abstract
            abstract_parts = []
            for abstract_text in article_elem.findall('.//AbstractText'):
                label = abstract_text.get('Label', '')
                text = abstract_text.text or ""
                if label:
                    abstract_parts.append(f"{label}: {text}")
                else:
                    abstract_parts.append(text)
            abstract = " ".join(abstract_parts)

            # Authors
            authors = []
            for author in article_elem.findall('.//Author'):
                last_name = author.find('LastName')
                fore_name = author.find('ForeName')
                if last_name is not None and fore_name is not None:
                    authors.append(f"{fore_name.text} {last_name.text}")

            # Journal
            journal_elem = article_elem.find('.//Journal')
            journal = ""
            if journal_elem is not None:
                journal_title = journal_elem.find('.//Title')
                journal = journal_title.text if journal_title is not None else ""

            # Publication Date
            pub_date_elem = article_elem.find('.//PubDate')
            pub_date = ""
            if pub_date_elem is not None:
                year = pub_date_elem.find('Year')
                month = pub_date_elem.find('Month')
                day = pub_date_elem.find('Day')

                parts = []
                if year is not None:
                    parts.append(year.text)
                if month is not None:
                    parts.append(month.text)
                if day is not None:
                    parts.append(day.text)
                pub_date = "-".join(parts)

            # Keywords
            keywords = []
            for keyword in medline.findall('.//Keyword'):
                if keyword.text:
                    keywords.append(keyword.text)

            # MeSH Terms
            mesh_terms = []
            for mesh in medline.findall('.//MeshHeading'):
                descriptor = mesh.find('DescriptorName')
                if descriptor is not None and descriptor.text:
                    mesh_terms.append(descriptor.text)

            # DOI
            doi = ""
            for article_id in article_element.findall('.//ArticleId'):
                if article_id.get('IdType') == 'doi':
                    doi = article_id.text
                    break

            return {
                'pmid': pmid,
                'title': title,
                'abstract': abstract,
                'authors': authors,
                'journal': journal,
                'publication_date': pub_date,
                'keywords': keywords,
                'mesh_terms': mesh_terms,
                'doi': doi,
                'url': f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/" if pmid else ""
            }

        except Exception as e:
            print(f"Error parsing article: {e}")
            return None

    def search_and_fetch(self, query: str, max_results: Optional[int] = None) -> List[Dict]:
        """
        Search PubMed and fetch article details in one call

        Args:
            query: Search query
            max_results: Maximum number of results

        Returns:
            List of article details
        """
        print(f"Searching PubMed for: {query}")
        pmids = self.search_pubmed(query, max_results)
        print(f"Found {len(pmids)} articles")

        if not pmids:
            return []

        print(f"Fetching details for {len(pmids)} articles...")
        articles = self.fetch_article_details(pmids)
        print(f"Retrieved {len(articles)} articles with full details")

        return articles

    def filter_by_date(self, articles: List[Dict], start_date: Optional[str] = None,
                      end_date: Optional[str] = None) -> List[Dict]:
        """
        Filter articles by publication date

        Args:
            articles: List of articles
            start_date: Start date (YYYY-MM-DD format)
            end_date: End date (YYYY-MM-DD format)

        Returns:
            Filtered articles
        """
        filtered = []

        for article in articles:
            pub_date = article.get('publication_date', '')
            if not pub_date:
                continue

            try:
                # Parse date (handle various formats)
                date_parts = pub_date.split('-')
                if len(date_parts) >= 1:
                    year = int(date_parts[0])

                    if start_date:
                        start_year = int(start_date.split('-')[0])
                        if year < start_year:
                            continue

                    if end_date:
                        end_year = int(end_date.split('-')[0])
                        if year > end_year:
                            continue

                    filtered.append(article)
            except:
                continue

        return filtered

    def get_statistics(self, articles: List[Dict]) -> Dict:
        """Generate statistics about collected articles"""
        if not articles:
            return {}

        total = len(articles)
        journals = {}
        years = {}

        for article in articles:
            # Count journals
            journal = article.get('journal', 'Unknown')
            journals[journal] = journals.get(journal, 0) + 1

            # Count years
            pub_date = article.get('publication_date', '')
            if pub_date:
                year = pub_date.split('-')[0]
                years[year] = years.get(year, 0) + 1

        # Top journals
        top_journals = sorted(journals.items(), key=lambda x: x[1], reverse=True)[:10]

        # Year distribution
        year_dist = sorted(years.items(), key=lambda x: x[0], reverse=True)

        return {
            'total_articles': total,
            'top_journals': top_journals,
            'year_distribution': year_dist,
            'date_range': {
                'earliest': min(years.keys()) if years else None,
                'latest': max(years.keys()) if years else None
            }
        }


if __name__ == "__main__":
    # Test the collector
    collector = LiteratureCollector()
    articles = collector.search_and_fetch("SARS-CoV-2 drug discovery", max_results=10)

    print(f"\nCollected {len(articles)} articles")
    if articles:
        print(f"\nFirst article:")
        print(f"Title: {articles[0]['title']}")
        print(f"Abstract: {articles[0]['abstract'][:200]}...")
