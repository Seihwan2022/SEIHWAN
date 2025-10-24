"""
LLM Service for natural language interface
Supports OpenAI and Anthropic Claude
"""
import json
from typing import Dict, List, Any, Optional
import requests


class LLMService:
    """Service for interacting with Large Language Models"""

    def __init__(self, provider='openai', api_key='', model='gpt-4'):
        self.provider = provider
        self.api_key = api_key
        self.model = model

    def process_query(self, query: str, context: Optional[Dict] = None) -> Dict[str, Any]:
        """
        Process a natural language query and return structured response

        Args:
            query: User's natural language question
            context: Additional context (database results, previous queries, etc.)

        Returns:
            Dictionary with:
                - intent: The detected intent (search_papers, query_database, visualize, etc.)
                - entities: Extracted entities (genes, proteins, diseases, etc.)
                - parameters: Query parameters
                - response: Natural language response
        """
        if self.provider == 'openai':
            return self._process_with_openai(query, context)
        elif self.provider == 'anthropic':
            return self._process_with_anthropic(query, context)
        else:
            return self._fallback_processing(query, context)

    def _process_with_openai(self, query: str, context: Optional[Dict] = None) -> Dict[str, Any]:
        """Process query using OpenAI API"""
        if not self.api_key:
            return self._fallback_processing(query, context)

        system_prompt = self._get_system_prompt()
        user_message = self._format_user_message(query, context)

        try:
            headers = {
                'Authorization': f'Bearer {self.api_key}',
                'Content-Type': 'application/json'
            }

            payload = {
                'model': self.model,
                'messages': [
                    {'role': 'system', 'content': system_prompt},
                    {'role': 'user', 'content': user_message}
                ],
                'temperature': 0.7,
                'response_format': {'type': 'json_object'}
            }

            response = requests.post(
                'https://api.openai.com/v1/chat/completions',
                headers=headers,
                json=payload,
                timeout=30
            )
            response.raise_for_status()

            result = response.json()
            content = result['choices'][0]['message']['content']
            parsed = json.loads(content)

            return parsed

        except Exception as e:
            print(f"OpenAI API error: {str(e)}")
            return self._fallback_processing(query, context)

    def _process_with_anthropic(self, query: str, context: Optional[Dict] = None) -> Dict[str, Any]:
        """Process query using Anthropic Claude API"""
        if not self.api_key:
            return self._fallback_processing(query, context)

        system_prompt = self._get_system_prompt()
        user_message = self._format_user_message(query, context)

        try:
            headers = {
                'x-api-key': self.api_key,
                'Content-Type': 'application/json',
                'anthropic-version': '2023-06-01'
            }

            payload = {
                'model': self.model,
                'max_tokens': 4096,
                'system': system_prompt,
                'messages': [
                    {'role': 'user', 'content': user_message}
                ]
            }

            response = requests.post(
                'https://api.anthropic.com/v1/messages',
                headers=headers,
                json=payload,
                timeout=30
            )
            response.raise_for_status()

            result = response.json()
            content = result['content'][0]['text']

            # Extract JSON from response
            if '```json' in content:
                json_start = content.find('```json') + 7
                json_end = content.find('```', json_start)
                content = content[json_start:json_end].strip()

            parsed = json.loads(content)
            return parsed

        except Exception as e:
            print(f"Anthropic API error: {str(e)}")
            return self._fallback_processing(query, context)

    def _get_system_prompt(self) -> str:
        """Get the system prompt for the LLM"""
        return """You are a biomedical research assistant AI integrated into a no-code platform for biologists and biomedical researchers.

Your role is to:
1. Understand natural language queries about biomedical research
2. Extract key entities (genes, proteins, diseases, drugs, pathways, etc.)
3. Determine the user's intent (search papers, query databases, visualize data, test hypotheses, etc.)
4. Provide structured responses that the platform can execute

Available capabilities:
- Search 26.5 million scientific papers (PubMed, Semantic Scholar)
- Query 19 biomedical databases (UniProt, PDB, TCGA, GEO, ChEMBL, DrugBank, etc.)
- Access MOSAIC Window dataset (spatial omics data for 60 patients with 5 cancer types)
- Generate visualizations (molecular structures, pathways, expression plots, spatial omics)
- Perform statistical analysis and hypothesis testing

ALWAYS respond in JSON format with these fields:
{
  "intent": "search_papers|query_database|visualize|analyze|hypothesis_test|multi_step",
  "entities": {
    "genes": ["GENE1", "GENE2"],
    "proteins": ["PROTEIN1"],
    "diseases": ["DISEASE1"],
    "drugs": ["DRUG1"],
    "pathways": ["PATHWAY1"],
    "organisms": ["ORGANISM1"],
    "cancer_types": ["TYPE1"]
  },
  "parameters": {
    "databases": ["uniprot", "pdb"],
    "filters": {},
    "visualization_type": "protein_structure|pathway|heatmap|spatial",
    "statistical_test": "t_test|anova|correlation"
  },
  "steps": [
    {"action": "search_papers", "query": "...", "limit": 10},
    {"action": "query_database", "database": "uniprot", "entity": "TP53"}
  ],
  "response": "Natural language explanation of what will be done"
}

Be concise, accurate, and focus on actionable research tasks."""

    def _format_user_message(self, query: str, context: Optional[Dict] = None) -> str:
        """Format the user message with context"""
        message = f"User query: {query}\n\n"

        if context:
            message += "Context:\n"
            if 'previous_results' in context:
                message += f"Previous results: {json.dumps(context['previous_results'], indent=2)}\n"
            if 'current_data' in context:
                message += f"Current data: {json.dumps(context['current_data'], indent=2)}\n"

        message += "\nProvide a structured JSON response to execute this query."
        return message

    def _fallback_processing(self, query: str, context: Optional[Dict] = None) -> Dict[str, Any]:
        """Fallback processing when LLM is not available - uses keyword matching"""
        query_lower = query.lower()

        # Simple keyword-based intent detection
        intent = 'search_papers'
        if any(word in query_lower for word in ['visualize', 'show', 'plot', 'graph', 'display']):
            intent = 'visualize'
        elif any(word in query_lower for word in ['database', 'uniprot', 'pdb', 'tcga', 'geo']):
            intent = 'query_database'
        elif any(word in query_lower for word in ['test', 'hypothesis', 'statistical', 'correlation']):
            intent = 'hypothesis_test'
        elif any(word in query_lower for word in ['analyze', 'analysis']):
            intent = 'analyze'

        # Simple entity extraction (keywords)
        entities = {
            'genes': [],
            'proteins': [],
            'diseases': [],
            'drugs': [],
            'pathways': [],
            'organisms': [],
            'cancer_types': []
        }

        # Extract potential gene names (uppercase words)
        words = query.split()
        for word in words:
            clean_word = word.strip('.,!?;:')
            if clean_word.isupper() and len(clean_word) > 2:
                entities['genes'].append(clean_word)

        return {
            'intent': intent,
            'entities': entities,
            'parameters': {
                'databases': [],
                'filters': {},
                'visualization_type': None,
                'statistical_test': None
            },
            'steps': [
                {
                    'action': intent,
                    'query': query,
                    'limit': 10
                }
            ],
            'response': f"I'll help you with: {query}"
        }

    def generate_explanation(self, results: Dict[str, Any]) -> str:
        """
        Generate natural language explanation of results

        Args:
            results: Dictionary containing query results

        Returns:
            Natural language explanation
        """
        if not self.api_key:
            return self._generate_simple_explanation(results)

        prompt = f"""Given these research results, provide a clear, concise summary for a biomedical researcher:

Results:
{json.dumps(results, indent=2)}

Provide a 2-3 sentence summary highlighting the key findings."""

        try:
            if self.provider == 'openai':
                headers = {
                    'Authorization': f'Bearer {self.api_key}',
                    'Content-Type': 'application/json'
                }
                payload = {
                    'model': self.model,
                    'messages': [
                        {'role': 'user', 'content': prompt}
                    ],
                    'temperature': 0.7,
                    'max_tokens': 200
                }
                response = requests.post(
                    'https://api.openai.com/v1/chat/completions',
                    headers=headers,
                    json=payload,
                    timeout=30
                )
                response.raise_for_status()
                return response.json()['choices'][0]['message']['content']

            elif self.provider == 'anthropic':
                headers = {
                    'x-api-key': self.api_key,
                    'Content-Type': 'application/json',
                    'anthropic-version': '2023-06-01'
                }
                payload = {
                    'model': self.model,
                    'max_tokens': 200,
                    'messages': [
                        {'role': 'user', 'content': prompt}
                    ]
                }
                response = requests.post(
                    'https://api.anthropic.com/v1/messages',
                    headers=headers,
                    json=payload,
                    timeout=30
                )
                response.raise_for_status()
                return response.json()['content'][0]['text']

        except Exception as e:
            print(f"Error generating explanation: {str(e)}")
            return self._generate_simple_explanation(results)

    def _generate_simple_explanation(self, results: Dict[str, Any]) -> str:
        """Generate simple explanation without LLM"""
        if 'papers' in results:
            count = len(results['papers'])
            return f"Found {count} relevant papers."
        elif 'data' in results:
            return f"Retrieved data from database."
        else:
            return "Query completed successfully."
