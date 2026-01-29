"""LLM-based API routes for AI assistant functionality."""

from fastapi import APIRouter, HTTPException
from pydantic import BaseModel
from typing import Optional
import os

router = APIRouter()


class QueryRequest(BaseModel):
    query: str
    context: Optional[dict] = None


class AnalyzeRequest(BaseModel):
    smiles: str
    analysis_type: str = "general"


# System prompt for molecular analysis
SYSTEM_PROMPT = """You are MolTBot, an expert AI assistant for molecular analysis and drug discovery.
You have deep knowledge of:
- Medicinal chemistry and drug design
- ADMET properties and their importance
- Drug-target interactions
- Structure-activity relationships (SAR)
- Peptide chemistry and cell-penetrating peptides
- Pharmacokinetics and pharmacodynamics

When analyzing molecules:
1. Provide clear, scientific explanations
2. Highlight potential concerns (toxicity, poor ADMET, etc.)
3. Suggest improvements when relevant
4. Reference relevant drug-likeness rules (Lipinski, Veber, etc.)
5. Be concise but thorough

If a SMILES string is provided in context, analyze it specifically.
Always be helpful and educational in your responses."""


@router.post("/query")
async def query_llm(request: QueryRequest):
    """Query the LLM assistant with optional molecular context."""
    try:
        # Get API key from environment or context
        api_key = os.environ.get("ANTHROPIC_API_KEY")

        if not api_key:
            # Return a mock response if no API key
            return {
                "success": True,
                "data": {
                    "response": generate_mock_response(request.query, request.context),
                    "references": []
                }
            }

        # Import anthropic only if we have API key
        try:
            import anthropic
        except ImportError:
            return {
                "success": True,
                "data": {
                    "response": generate_mock_response(request.query, request.context),
                    "references": []
                }
            }

        # Build messages
        messages = []

        # Add conversation history if provided
        if request.context and request.context.get("history"):
            for msg in request.context["history"]:
                messages.append({
                    "role": msg["role"],
                    "content": msg["content"]
                })

        # Add context about current molecule
        user_content = request.query
        if request.context:
            if request.context.get("smiles"):
                user_content = f"[Current molecule SMILES: {request.context['smiles']}]\n\n{request.query}"
            elif request.context.get("peptide"):
                user_content = f"[Current peptide sequence: {request.context['peptide']}]\n\n{request.query}"

        messages.append({
            "role": "user",
            "content": user_content
        })

        # Call Claude API
        client = anthropic.Anthropic(api_key=api_key)

        response = client.messages.create(
            model="claude-3-5-sonnet-20241022",
            max_tokens=2048,
            system=SYSTEM_PROMPT,
            messages=messages
        )

        assistant_response = response.content[0].text

        return {
            "success": True,
            "data": {
                "response": assistant_response,
                "references": []  # Could be populated with literature references
            }
        }

    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))


@router.post("/analyze")
async def analyze_with_llm(request: AnalyzeRequest):
    """Analyze a molecule using LLM with specific analysis type."""
    try:
        analysis_prompts = {
            "general": f"Analyze this molecule (SMILES: {request.smiles}). Provide a comprehensive overview including potential therapeutic applications, drug-likeness assessment, and any notable structural features.",
            "comparison": f"Compare this molecule (SMILES: {request.smiles}) to similar known drugs. What structural motifs does it share with approved medications?",
            "optimization": f"Suggest structural modifications to optimize this molecule (SMILES: {request.smiles}) for better drug-like properties. Consider ADMET improvements and synthetic feasibility.",
        }

        prompt = analysis_prompts.get(request.analysis_type, analysis_prompts["general"])

        # Reuse query endpoint
        query_request = QueryRequest(
            query=prompt,
            context={"smiles": request.smiles}
        )

        response = await query_llm(query_request)

        if response["success"]:
            return {
                "success": True,
                "data": {
                    "analysis": response["data"]["response"],
                    "suggestions": []  # Could parse suggestions from response
                }
            }
        else:
            return response

    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))


def generate_mock_response(query: str, context: Optional[dict] = None) -> str:
    """Generate a mock response when API key is not available."""
    query_lower = query.lower()

    if context and context.get("smiles"):
        smiles = context["smiles"]
        return f"""Based on the provided molecule (SMILES: {smiles}), here's my analysis:

**Structural Overview:**
The molecule appears to contain common drug-like features. To provide specific properties, please ensure the backend prediction services are running.

**Drug-likeness Assessment:**
I recommend checking the Properties and ADMET panels for detailed predictions including:
- Lipinski's Rule of Five compliance
- ADMET property predictions
- QED score

**Recommendations:**
1. Review the physicochemical properties panel for detailed molecular descriptors
2. Check ADMET predictions for absorption, distribution, metabolism, excretion, and toxicity data
3. Use the Target Interaction panel to explore potential biological targets

*Note: For full AI-powered analysis, please configure your Anthropic API key in Settings.*"""

    if "property" in query_lower or "properties" in query_lower:
        return """To analyze molecular properties:

1. **Input your molecule** using the SMILES input field
2. **Navigate to Properties** panel to see:
   - Molecular weight, LogP, TPSA
   - Hydrogen bond donors/acceptors
   - Rotatable bonds, aromatic rings
   - Drug-likeness scores (Lipinski, Veber, QED)

3. **Check ADMET** for pharmacokinetic predictions

*For AI-powered insights, configure your API key in Settings.*"""

    if "admet" in query_lower:
        return """ADMET prediction provides insights into:

**Absorption:**
- Caco-2 permeability
- Human intestinal absorption
- P-glycoprotein interactions

**Distribution:**
- Blood-brain barrier penetration
- Plasma protein binding
- Volume of distribution

**Metabolism:**
- CYP450 enzyme interactions
- Metabolic stability

**Excretion:**
- Clearance rate
- Half-life

**Toxicity:**
- hERG inhibition (cardiac)
- Hepatotoxicity
- Mutagenicity

Load a molecule and navigate to the ADMET panel to see predictions.

*For AI-powered analysis, configure your API key in Settings.*"""

    if "peptide" in query_lower or "cpp" in query_lower:
        return """For peptide analysis:

1. **Input your sequence** in one-letter amino acid codes
2. **Properties calculated:**
   - Molecular weight
   - Isoelectric point (pI)
   - Net charge at pH 7
   - GRAVY (hydropathy)
   - Instability index

3. **CPP Prediction:**
   - Cell-penetrating probability
   - Structural features analysis

4. **Structure Prediction:**
   - 3D structure (ESMFold integration planned)

*For AI-powered insights, configure your API key in Settings.*"""

    return """I'm MolTBot, your AI molecular analysis assistant. I can help with:

- **Molecular Analysis**: Properties, drug-likeness, structure visualization
- **ADMET Predictions**: Absorption, distribution, metabolism, excretion, toxicity
- **Target Interactions**: Drug-target binding predictions
- **Peptide Analysis**: Sequence properties, CPP prediction, structure
- **Database Search**: PubChem, ChEMBL integration

**Getting Started:**
1. Enter a SMILES string or draw a structure
2. Explore different analysis panels
3. Ask me specific questions about your molecules

*For full AI capabilities, please configure your Anthropic API key in Settings.*"""
