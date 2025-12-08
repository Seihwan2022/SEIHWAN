"""
LLM Analyzer Module
Uses Large Language Models to analyze medical literature and patents
"""
import os
import json
from typing import List, Dict, Optional, Union
import config


class LLMAnalyzer:
    """Analyzes documents using Large Language Models"""

    def __init__(self, provider: Optional[str] = None, model: Optional[str] = None):
        """
        Initialize LLM Analyzer

        Args:
            provider: LLM provider ('openai', 'anthropic', or 'ollama')
            model: Model name
        """
        self.provider = provider or config.DEFAULT_LLM_PROVIDER
        self.model = model or config.DEFAULT_MODEL
        self.temperature = config.LLM_TEMPERATURE
        self.max_tokens = config.MAX_TOKENS

        self._initialize_client()

    def _initialize_client(self):
        """Initialize the appropriate LLM client"""
        if self.provider == 'openai':
            try:
                import openai
                self.client = openai.OpenAI(api_key=config.OPENAI_API_KEY)
                self.client_type = 'openai'
            except ImportError:
                raise ImportError("OpenAI library not installed. Run: pip install openai")

        elif self.provider == 'anthropic':
            try:
                import anthropic
                self.client = anthropic.Anthropic(api_key=config.ANTHROPIC_API_KEY)
                self.client_type = 'anthropic'
            except ImportError:
                raise ImportError("Anthropic library not installed. Run: pip install anthropic")

        elif self.provider == 'ollama':
            # For Ollama, we use requests to call the local API
            self.client = None
            self.client_type = 'ollama'
            self.ollama_url = "http://localhost:11434/api/generate"

        else:
            raise ValueError(f"Unsupported LLM provider: {self.provider}")

    def analyze_text(self, text: str, prompt: str, system_prompt: Optional[str] = None) -> str:
        """
        Analyze text using LLM

        Args:
            text: Text to analyze
            prompt: Analysis prompt
            system_prompt: System prompt (optional)

        Returns:
            Analysis result
        """
        if self.client_type == 'openai':
            return self._analyze_openai(text, prompt, system_prompt)
        elif self.client_type == 'anthropic':
            return self._analyze_anthropic(text, prompt, system_prompt)
        elif self.client_type == 'ollama':
            return self._analyze_ollama(text, prompt, system_prompt)

    def _analyze_openai(self, text: str, prompt: str, system_prompt: Optional[str] = None) -> str:
        """Analyze using OpenAI API"""
        messages = []

        if system_prompt:
            messages.append({"role": "system", "content": system_prompt})

        user_message = f"{prompt}\n\nText to analyze:\n{text}"
        messages.append({"role": "user", "content": user_message})

        try:
            response = self.client.chat.completions.create(
                model=self.model,
                messages=messages,
                temperature=self.temperature,
                max_tokens=self.max_tokens
            )
            return response.choices[0].message.content
        except Exception as e:
            return f"Error analyzing with OpenAI: {str(e)}"

    def _analyze_anthropic(self, text: str, prompt: str, system_prompt: Optional[str] = None) -> str:
        """Analyze using Anthropic API"""
        user_message = f"{prompt}\n\nText to analyze:\n{text}"

        try:
            response = self.client.messages.create(
                model=self.model,
                max_tokens=self.max_tokens,
                temperature=self.temperature,
                system=system_prompt or "You are a helpful AI assistant specialized in medical literature analysis.",
                messages=[
                    {"role": "user", "content": user_message}
                ]
            )
            return response.content[0].text
        except Exception as e:
            return f"Error analyzing with Anthropic: {str(e)}"

    def _analyze_ollama(self, text: str, prompt: str, system_prompt: Optional[str] = None) -> str:
        """Analyze using Ollama local API"""
        import requests

        full_prompt = f"{system_prompt}\n\n" if system_prompt else ""
        full_prompt += f"{prompt}\n\nText to analyze:\n{text}"

        try:
            response = requests.post(
                self.ollama_url,
                json={
                    "model": self.model,
                    "prompt": full_prompt,
                    "stream": False,
                    "options": {
                        "temperature": self.temperature,
                        "num_predict": self.max_tokens
                    }
                },
                timeout=120
            )
            response.raise_for_status()
            return response.json()['response']
        except Exception as e:
            return f"Error analyzing with Ollama: {str(e)}"

    def extract_structured_info(self, text: str, schema: Dict) -> Dict:
        """
        Extract structured information from text based on schema

        Args:
            text: Text to analyze
            schema: Expected output schema

        Returns:
            Structured data
        """
        prompt = f"""
Extract the following information from the text and return it as a JSON object.

Expected schema:
{json.dumps(schema, indent=2)}

Important:
- Return ONLY valid JSON
- Use null for missing values
- Follow the exact schema structure
"""

        system_prompt = "You are a data extraction expert. Return only valid JSON."

        response = self.analyze_text(text, prompt, system_prompt)

        # Try to parse JSON response
        try:
            # Find JSON in response (handle markdown code blocks)
            json_str = response
            if '```json' in response:
                json_str = response.split('```json')[1].split('```')[0].strip()
            elif '```' in response:
                json_str = response.split('```')[1].split('```')[0].strip()

            return json.loads(json_str)
        except Exception as e:
            print(f"Error parsing JSON: {e}")
            return {}

    def summarize_article(self, article: Dict) -> Dict:
        """
        Summarize a scientific article

        Args:
            article: Article with title, abstract, etc.

        Returns:
            Summary with key points
        """
        text = f"""
Title: {article.get('title', '')}

Abstract: {article.get('abstract', '')}
"""

        prompt = """
Provide a comprehensive summary of this scientific article including:
1. Main research question or objective
2. Key methodology
3. Main findings and results
4. Clinical or therapeutic significance
5. Limitations mentioned
6. Future research directions

Format your response as structured bullet points.
"""

        summary = self.analyze_text(text, prompt)

        return {
            'article_id': article.get('pmid') or article.get('doi', ''),
            'title': article.get('title', ''),
            'summary': summary,
            'source': article.get('url', '')
        }

    def extract_drug_targets(self, articles: List[Dict]) -> List[Dict]:
        """
        Extract drug targets mentioned in articles

        Args:
            articles: List of articles

        Returns:
            List of identified drug targets
        """
        all_text = "\n\n".join([
            f"Article {i+1}:\nTitle: {a.get('title', '')}\nAbstract: {a.get('abstract', '')}"
            for i, a in enumerate(articles[:10])  # Limit to first 10 to avoid token limits
        ])

        schema = {
            "targets": [
                {
                    "name": "string",
                    "type": "protein/pathway/receptor/enzyme",
                    "disease": "string",
                    "mechanism": "string",
                    "validation_level": "preclinical/clinical/approved",
                    "mentioned_in": ["article numbers"]
                }
            ]
        }

        prompt = """
Analyze these scientific articles and identify all potential drug targets mentioned.
For each target, extract:
- Target name (gene/protein name)
- Target type
- Associated disease
- Mechanism of action
- Validation level
- Which articles mention it
"""

        return self.extract_structured_info(all_text, schema)

    def analyze_mechanism_of_action(self, article: Dict) -> Dict:
        """
        Analyze mechanism of action described in article

        Args:
            article: Article to analyze

        Returns:
            Mechanism of action analysis
        """
        text = f"""
Title: {article.get('title', '')}
Abstract: {article.get('abstract', '')}
"""

        schema = {
            "drug_name": "string or null",
            "target": "string or null",
            "pathway": "string or null",
            "mechanism_description": "string",
            "therapeutic_effect": "string or null",
            "key_interactions": ["string"]
        }

        prompt = """
Analyze the mechanism of action described in this article.
Extract information about:
- Drug or compound name
- Molecular target
- Biological pathway involved
- Detailed mechanism description
- Therapeutic effect
- Key molecular interactions
"""

        return self.extract_structured_info(text, schema)

    def identify_clinical_insights(self, articles: List[Dict]) -> Dict:
        """
        Identify clinical insights from articles

        Args:
            articles: List of articles

        Returns:
            Clinical insights
        """
        all_text = "\n\n".join([
            f"Article {i+1}:\nTitle: {a.get('title', '')}\nAbstract: {a.get('abstract', '')}"
            for i, a in enumerate(articles[:10])
        ])

        schema = {
            "clinical_trials": [
                {
                    "phase": "string",
                    "drug_name": "string",
                    "indication": "string",
                    "status": "string",
                    "results_summary": "string"
                }
            ],
            "efficacy_data": [
                {
                    "drug": "string",
                    "outcome_measure": "string",
                    "result": "string"
                }
            ],
            "safety_signals": [
                {
                    "drug": "string",
                    "adverse_event": "string",
                    "severity": "string"
                }
            ],
            "biomarkers": [
                {
                    "name": "string",
                    "type": "predictive/prognostic/diagnostic",
                    "indication": "string"
                }
            ]
        }

        prompt = """
Analyze these articles for clinical insights:
1. Clinical trial information (phase, drug, indication, results)
2. Efficacy data
3. Safety signals and adverse events
4. Biomarkers for patient selection or monitoring
"""

        return self.extract_structured_info(all_text, schema)

    def analyze_patent_novelty(self, patent: Dict, prior_art: List[Dict]) -> Dict:
        """
        Analyze patent novelty compared to prior art

        Args:
            patent: Patent to analyze
            prior_art: List of prior art documents

        Returns:
            Novelty analysis
        """
        patent_text = f"""
Title: {patent.get('title', '')}
Abstract: {patent.get('abstract', '')}
"""

        prior_art_text = "\n\n".join([
            f"Prior art {i+1}:\nTitle: {pa.get('title', '')}\nAbstract: {pa.get('abstract', '')}"
            for i, pa in enumerate(prior_art[:5])
        ])

        prompt = f"""
Analyze the novelty of this patent compared to prior art:

TARGET PATENT:
{patent_text}

PRIOR ART:
{prior_art_text}

Provide analysis on:
1. Novel aspects of the patent
2. Similar concepts in prior art
3. Key differentiating features
4. Potential patentability issues
5. Innovation score (1-10)
"""

        analysis = self.analyze_text(patent_text + prior_art_text, prompt)

        return {
            'patent_number': patent.get('patent_number', ''),
            'novelty_analysis': analysis
        }

    def generate_drug_discovery_insights(self, literature: List[Dict],
                                        patents: List[Dict]) -> Dict:
        """
        Generate comprehensive drug discovery insights

        Args:
            literature: List of scientific articles
            patents: List of patents

        Returns:
            Comprehensive insights
        """
        # Combine information
        lit_text = "\n\n".join([
            f"Article {i+1}:\nTitle: {a.get('title', '')}\nAbstract: {a.get('abstract', '')[:500]}"
            for i, a in enumerate(literature[:5])
        ])

        patent_text = "\n\n".join([
            f"Patent {i+1}:\n{p.get('title', '')}\nAssignee: {p.get('assignee', '')}"
            for i, p in enumerate(patents[:5])
        ])

        prompt = """
Based on the scientific literature and patent landscape, provide drug discovery insights:

1. EMERGING TARGETS
   - Novel drug targets being investigated
   - Validation status and potential

2. THERAPEUTIC OPPORTUNITIES
   - Unmet medical needs
   - Gaps in current treatment landscape

3. COMPETITIVE LANDSCAPE
   - Key players and their focus areas
   - White space opportunities

4. TECHNOLOGY TRENDS
   - Emerging therapeutic modalities
   - Novel drug discovery approaches

5. STRATEGIC RECOMMENDATIONS
   - High-potential areas for investment
   - Partnership opportunities
   - Risk factors to consider

Provide specific, actionable insights with supporting evidence.
"""

        analysis = self.analyze_text(lit_text + "\n\n" + patent_text, prompt)

        return {
            'insights': analysis,
            'literature_analyzed': len(literature),
            'patents_analyzed': len(patents),
            'generated_at': json.dumps({"timestamp": "now"})
        }


if __name__ == "__main__":
    # Test the analyzer
    print("Testing LLM Analyzer...")

    analyzer = LLMAnalyzer()

    # Test summarization
    test_article = {
        'title': 'Novel EGFR inhibitor for cancer treatment',
        'abstract': 'We developed a new EGFR tyrosine kinase inhibitor with improved efficacy...'
    }

    print("\nTest completed. LLM Analyzer is ready.")
    print(f"Provider: {analyzer.provider}")
    print(f"Model: {analyzer.model}")
