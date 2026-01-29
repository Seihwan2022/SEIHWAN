import axios, { AxiosInstance, AxiosError } from 'axios';
import { API_BASE_URL, API_ENDPOINTS } from '@shared/constants';
import type {
  Molecule,
  PhysicochemicalProperties,
  ADMETResults,
  DrugLikenessScores,
  TargetPrediction,
  Peptide,
  SearchResult,
  BatchPredictionResult,
  APIResponse,
} from '@shared/types';

// Create axios instance
const api: AxiosInstance = axios.create({
  baseURL: API_BASE_URL,
  timeout: 60000, // 60 seconds
  headers: {
    'Content-Type': 'application/json',
  },
});

// Request interceptor
api.interceptors.request.use(
  (config) => {
    // Add timestamp to prevent caching
    config.params = { ...config.params, _t: Date.now() };
    return config;
  },
  (error) => Promise.reject(error)
);

// Response interceptor
api.interceptors.response.use(
  (response) => response,
  (error: AxiosError) => {
    if (error.response) {
      console.error('API Error:', error.response.status, error.response.data);
    } else if (error.request) {
      console.error('Network Error:', error.message);
    }
    return Promise.reject(error);
  }
);

// Health check
export const checkBackendHealth = async (): Promise<boolean> => {
  try {
    const response = await api.get('/health');
    return response.status === 200;
  } catch {
    return false;
  }
};

// Molecule operations
export const convertMolecule = async (
  input: string,
  inputFormat: string,
  outputFormat: string
): Promise<APIResponse<{ result: string }>> => {
  const response = await api.post(API_ENDPOINTS.CONVERT_MOLECULE, {
    input,
    input_format: inputFormat,
    output_format: outputFormat,
  });
  return response.data;
};

export const getMolecule2DImage = async (
  smiles: string,
  width = 300,
  height = 300
): Promise<string> => {
  const response = await api.post(
    API_ENDPOINTS.GET_2D_IMAGE,
    { smiles, width, height },
    { responseType: 'blob' }
  );
  return URL.createObjectURL(response.data);
};

export const getMolecule3DStructure = async (
  smiles: string
): Promise<APIResponse<{ mol_block: string; coordinates: number[][] }>> => {
  const response = await api.post(API_ENDPOINTS.GET_3D_STRUCTURE, { smiles });
  return response.data;
};

// Property predictions
export const predictProperties = async (
  smiles: string
): Promise<APIResponse<PhysicochemicalProperties>> => {
  const response = await api.post(API_ENDPOINTS.PREDICT_PROPERTIES, { smiles });
  return response.data;
};

export const predictADMET = async (
  smiles: string
): Promise<APIResponse<ADMETResults>> => {
  const response = await api.post(API_ENDPOINTS.PREDICT_ADMET, { smiles });
  return response.data;
};

export const predictDrugLikeness = async (
  smiles: string
): Promise<APIResponse<DrugLikenessScores>> => {
  const response = await api.post(API_ENDPOINTS.PREDICT_DRUGLIKENESS, { smiles });
  return response.data;
};

// Target predictions
export const predictDTI = async (
  smiles: string,
  targetIds?: string[]
): Promise<APIResponse<TargetPrediction[]>> => {
  const response = await api.post(API_ENDPOINTS.PREDICT_DTI, {
    smiles,
    target_ids: targetIds,
  });
  return response.data;
};

export const predictDTA = async (
  smiles: string,
  targetSequence: string
): Promise<APIResponse<{ affinity: number; unit: string }>> => {
  const response = await api.post(API_ENDPOINTS.PREDICT_DTA, {
    smiles,
    target_sequence: targetSequence,
  });
  return response.data;
};

export const getTargetInfo = async (
  uniprotId: string
): Promise<APIResponse<{
  id: string;
  name: string;
  gene: string;
  organism: string;
  sequence: string;
  pathways: string[];
}>> => {
  const response = await api.get(`${API_ENDPOINTS.TARGET_INFO}/${uniprotId}`);
  return response.data;
};

// Peptide operations
export const analyzePeptide = async (
  sequence: string
): Promise<APIResponse<Peptide>> => {
  const response = await api.post(API_ENDPOINTS.ANALYZE_PEPTIDE, { sequence });
  return response.data;
};

export const predictCPP = async (
  sequence: string
): Promise<APIResponse<{ probability: number; classification: string; features: Record<string, number> }>> => {
  const response = await api.post(API_ENDPOINTS.PREDICT_CPP, { sequence });
  return response.data;
};

export const predictPeptideStructure = async (
  sequence: string
): Promise<APIResponse<{ pdb: string; confidence: number }>> => {
  const response = await api.post(API_ENDPOINTS.PREDICT_STRUCTURE, { sequence });
  return response.data;
};

// Database search
export const searchPubChem = async (
  query: string,
  searchType: 'name' | 'smiles' | 'similarity' = 'name',
  limit = 20
): Promise<APIResponse<SearchResult[]>> => {
  const response = await api.get(API_ENDPOINTS.SEARCH_PUBCHEM, {
    params: { query, search_type: searchType, limit },
  });
  return response.data;
};

export const searchChEMBL = async (
  query: string,
  searchType: 'name' | 'smiles' | 'similarity' = 'name',
  limit = 20
): Promise<APIResponse<SearchResult[]>> => {
  const response = await api.get(API_ENDPOINTS.SEARCH_CHEMBL, {
    params: { query, search_type: searchType, limit },
  });
  return response.data;
};

export const fetchPDB = async (
  pdbId: string
): Promise<APIResponse<{ pdb_content: string; ligands: unknown[] }>> => {
  const response = await api.get(`${API_ENDPOINTS.FETCH_PDB}/${pdbId}`);
  return response.data;
};

// Similarity search
export const similaritySearch = async (
  smiles: string,
  threshold = 0.7,
  limit = 50,
  databases = ['local', 'pubchem']
): Promise<APIResponse<SearchResult[]>> => {
  const response = await api.post(API_ENDPOINTS.SIMILARITY_SEARCH, {
    smiles,
    threshold,
    limit,
    databases,
  });
  return response.data;
};

export const substructureSearch = async (
  smarts: string,
  limit = 100
): Promise<APIResponse<SearchResult[]>> => {
  const response = await api.post(API_ENDPOINTS.SUBSTRUCTURE_SEARCH, {
    smarts,
    limit,
  });
  return response.data;
};

// LLM operations
export const queryLLM = async (
  query: string,
  context?: { smiles?: string; peptide?: string; history?: Array<{ role: string; content: string }> }
): Promise<APIResponse<{ response: string; references?: string[] }>> => {
  const response = await api.post(API_ENDPOINTS.LLM_QUERY, {
    query,
    context,
  });
  return response.data;
};

export const analyzeMoleculeWithLLM = async (
  smiles: string,
  analysisType: 'general' | 'comparison' | 'optimization' = 'general'
): Promise<APIResponse<{ analysis: string; suggestions?: string[] }>> => {
  const response = await api.post(API_ENDPOINTS.LLM_ANALYZE, {
    smiles,
    analysis_type: analysisType,
  });
  return response.data;
};

// Batch operations
export const submitBatchJob = async (
  molecules: Array<{ smiles: string; name?: string }>,
  predictionTypes: string[]
): Promise<APIResponse<{ job_id: string }>> => {
  const response = await api.post(API_ENDPOINTS.BATCH_SUBMIT, {
    molecules,
    prediction_types: predictionTypes,
  });
  return response.data;
};

export const getBatchStatus = async (
  jobId: string
): Promise<APIResponse<BatchPredictionResult>> => {
  const response = await api.get(`${API_ENDPOINTS.BATCH_STATUS}/${jobId}`);
  return response.data;
};

export const getBatchResults = async (
  jobId: string
): Promise<APIResponse<BatchPredictionResult>> => {
  const response = await api.get(`${API_ENDPOINTS.BATCH_RESULTS}/${jobId}`);
  return response.data;
};

export default api;
