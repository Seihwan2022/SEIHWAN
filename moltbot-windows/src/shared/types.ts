// Molecule types
export interface Molecule {
  id: string;
  smiles: string;
  name?: string;
  formula?: string;
  inchi?: string;
  inchiKey?: string;
  properties?: PhysicochemicalProperties;
  admet?: ADMETResults;
  targets?: TargetPrediction[];
  drugLikeness?: DrugLikenessScores;
  created_at?: string;
  updated_at?: string;
  tags?: string[];
}

export interface PhysicochemicalProperties {
  mw: number; // Molecular Weight
  logP: number; // Partition coefficient
  tpsa: number; // Topological Polar Surface Area
  hbd: number; // Hydrogen Bond Donors
  hba: number; // Hydrogen Bond Acceptors
  rotatable_bonds: number;
  heavy_atoms: number;
  aromatic_rings: number;
  fraction_csp3: number;
  molar_refractivity: number;
}

export interface ADMETResults {
  absorption: AbsorptionPredictions;
  distribution: DistributionPredictions;
  metabolism: MetabolismPredictions;
  excretion: ExcretionPredictions;
  toxicity: ToxicityPredictions;
}

export interface AbsorptionPredictions {
  caco2_permeability: { value: number; unit: string; classification: string };
  hia: { value: number; probability: number; classification: string }; // Human Intestinal Absorption
  pgp_substrate: { probability: number; classification: string };
  pgp_inhibitor: { probability: number; classification: string };
  bioavailability_score: number;
}

export interface DistributionPredictions {
  bbb_permeability: { probability: number; classification: string }; // Blood-Brain Barrier
  ppb: { value: number; unit: string }; // Plasma Protein Binding
  vdss: { value: number; unit: string }; // Volume of Distribution
  cns_penetration: { probability: number; classification: string };
}

export interface MetabolismPredictions {
  cyp1a2_inhibitor: { probability: number; classification: string };
  cyp2c9_inhibitor: { probability: number; classification: string };
  cyp2c19_inhibitor: { probability: number; classification: string };
  cyp2d6_inhibitor: { probability: number; classification: string };
  cyp3a4_inhibitor: { probability: number; classification: string };
  cyp2d6_substrate: { probability: number; classification: string };
  cyp3a4_substrate: { probability: number; classification: string };
}

export interface ExcretionPredictions {
  clearance: { value: number; unit: string; classification: string };
  half_life: { value: number; unit: string; classification: string };
}

export interface ToxicityPredictions {
  herg_inhibition: { probability: number; classification: string };
  ames_mutagenicity: { probability: number; classification: string };
  hepatotoxicity: { probability: number; classification: string };
  skin_sensitization: { probability: number; classification: string };
  carcinogenicity: { probability: number; classification: string };
  ld50: { value: number; unit: string; classification: string };
}

export interface DrugLikenessScores {
  lipinski: { passed: boolean; violations: number; details: string[] };
  veber: { passed: boolean; details: string[] };
  ghose: { passed: boolean; violations: number; details: string[] };
  egan: { passed: boolean; details: string[] };
  muegge: { passed: boolean; violations: number; details: string[] };
  pains_alerts: string[];
  brenk_alerts: string[];
  qed: number; // Quantitative Estimate of Drug-likeness
  synthetic_accessibility: number;
}

// Target prediction types
export interface TargetPrediction {
  target_id: string;
  target_name: string;
  gene_name: string;
  uniprot_id: string;
  organism: string;
  binding_probability: number;
  binding_affinity?: number; // pKd, pKi, or pIC50
  affinity_unit?: string;
  interaction_type: string;
  confidence_score: number;
  pathway?: string;
}

// Peptide types
export interface Peptide {
  id: string;
  sequence: string;
  name?: string;
  length: number;
  mw: number;
  pI: number; // Isoelectric point
  charge: number;
  gravy: number; // Grand Average of Hydropathy
  instability_index: number;
  aromaticity: number;
  cpp_probability?: number;
  cpp_classification?: string;
  structure_pdb?: string;
  secondary_structure?: {
    helix: number;
    sheet: number;
    coil: number;
  };
  source?: string;
  created_at?: string;
}

// API response types
export interface APIResponse<T> {
  success: boolean;
  data?: T;
  error?: string;
  message?: string;
}

export interface PredictionRequest {
  smiles: string;
  prediction_types?: string[];
}

export interface BatchPredictionRequest {
  molecules: Array<{ smiles: string; name?: string }>;
  prediction_types: string[];
}

export interface BatchPredictionResult {
  job_id: string;
  status: 'pending' | 'processing' | 'completed' | 'failed';
  progress: number;
  results?: Array<{
    smiles: string;
    name?: string;
    predictions: Partial<ADMETResults>;
    error?: string;
  }>;
}

// Chat types
export interface ChatMessage {
  id: string;
  role: 'user' | 'assistant' | 'system';
  content: string;
  timestamp: string;
  molecule_context?: string;
  references?: string[];
}

export interface ChatSession {
  id: string;
  title: string;
  messages: ChatMessage[];
  created_at: string;
  updated_at: string;
}

// Database search types
export interface SearchResult {
  source: 'local' | 'pubchem' | 'chembl' | 'drugbank';
  id: string;
  smiles: string;
  name: string;
  similarity?: number;
  properties?: Partial<PhysicochemicalProperties>;
}

export interface SimilaritySearchRequest {
  smiles: string;
  threshold: number;
  limit: number;
  databases: string[];
}

// UI State types
export interface AppSettings {
  theme: 'light' | 'dark' | 'system';
  language: 'en' | 'ko';
  apiKeys: {
    anthropic?: string;
  };
  visualization: {
    defaultStyle: '2d' | '3d';
    showHydrogens: boolean;
    colorScheme: string;
  };
  predictions: {
    autoPredict: boolean;
    defaultPredictions: string[];
  };
}

export interface ViewerState {
  currentMolecule: Molecule | null;
  viewMode: '2d' | '3d';
  showLabels: boolean;
  showSurface: boolean;
  selectedAtoms: number[];
  highlightedSubstructure: string | null;
}

// Export/Import types
export interface ExportOptions {
  format: 'csv' | 'xlsx' | 'sdf' | 'pdf' | 'json';
  includeProperties: boolean;
  includeADMET: boolean;
  includeTargets: boolean;
}

export interface ImportResult {
  success: number;
  failed: number;
  errors: Array<{ row: number; error: string }>;
  molecules: Molecule[];
}

// Job/Queue types
export interface Job {
  id: string;
  type: 'prediction' | 'batch' | 'similarity' | 'export';
  status: 'queued' | 'running' | 'completed' | 'failed';
  progress: number;
  created_at: string;
  completed_at?: string;
  result?: unknown;
  error?: string;
}
