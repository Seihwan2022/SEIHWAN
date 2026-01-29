// API endpoints
export const API_BASE_URL = 'http://127.0.0.1:8000';

export const API_ENDPOINTS = {
  // Molecule operations
  CONVERT_MOLECULE: '/api/molecule/convert',
  SIMILARITY_SEARCH: '/api/molecule/similarity',
  SUBSTRUCTURE_SEARCH: '/api/molecule/substructure',
  GET_2D_IMAGE: '/api/molecule/image2d',
  GET_3D_STRUCTURE: '/api/molecule/structure3d',

  // Property predictions
  PREDICT_PROPERTIES: '/api/predict/properties',
  PREDICT_ADMET: '/api/predict/admet',
  PREDICT_DRUGLIKENESS: '/api/predict/druglikeness',

  // Target predictions
  PREDICT_DTI: '/api/predict/dti',
  PREDICT_DTA: '/api/predict/dta',
  TARGET_INFO: '/api/target/info',

  // Peptide operations
  ANALYZE_PEPTIDE: '/api/peptide/analyze',
  PREDICT_CPP: '/api/peptide/cpp',
  PREDICT_STRUCTURE: '/api/peptide/structure',

  // Database operations
  SEARCH_PUBCHEM: '/api/database/pubchem',
  SEARCH_CHEMBL: '/api/database/chembl',
  FETCH_PDB: '/api/database/pdb',

  // LLM operations
  LLM_QUERY: '/api/llm/query',
  LLM_ANALYZE: '/api/llm/analyze',

  // Batch operations
  BATCH_SUBMIT: '/api/batch/submit',
  BATCH_STATUS: '/api/batch/status',
  BATCH_RESULTS: '/api/batch/results',
};

// Standard amino acids
export const AMINO_ACIDS = {
  A: { name: 'Alanine', code3: 'Ala', mw: 89.09 },
  R: { name: 'Arginine', code3: 'Arg', mw: 174.20 },
  N: { name: 'Asparagine', code3: 'Asn', mw: 132.12 },
  D: { name: 'Aspartic acid', code3: 'Asp', mw: 133.10 },
  C: { name: 'Cysteine', code3: 'Cys', mw: 121.16 },
  E: { name: 'Glutamic acid', code3: 'Glu', mw: 147.13 },
  Q: { name: 'Glutamine', code3: 'Gln', mw: 146.15 },
  G: { name: 'Glycine', code3: 'Gly', mw: 75.07 },
  H: { name: 'Histidine', code3: 'His', mw: 155.16 },
  I: { name: 'Isoleucine', code3: 'Ile', mw: 131.18 },
  L: { name: 'Leucine', code3: 'Leu', mw: 131.18 },
  K: { name: 'Lysine', code3: 'Lys', mw: 146.19 },
  M: { name: 'Methionine', code3: 'Met', mw: 149.21 },
  F: { name: 'Phenylalanine', code3: 'Phe', mw: 165.19 },
  P: { name: 'Proline', code3: 'Pro', mw: 115.13 },
  S: { name: 'Serine', code3: 'Ser', mw: 105.09 },
  T: { name: 'Threonine', code3: 'Thr', mw: 119.12 },
  W: { name: 'Tryptophan', code3: 'Trp', mw: 204.23 },
  Y: { name: 'Tyrosine', code3: 'Tyr', mw: 181.19 },
  V: { name: 'Valine', code3: 'Val', mw: 117.15 },
};

// Drug-likeness rules thresholds
export const LIPINSKI_RULES = {
  mw: { max: 500, name: 'Molecular Weight ≤ 500' },
  logP: { max: 5, name: 'LogP ≤ 5' },
  hbd: { max: 5, name: 'H-bond donors ≤ 5' },
  hba: { max: 10, name: 'H-bond acceptors ≤ 10' },
};

export const VEBER_RULES = {
  rotatable_bonds: { max: 10, name: 'Rotatable bonds ≤ 10' },
  tpsa: { max: 140, name: 'TPSA ≤ 140 Å²' },
};

// ADMET classifications
export const ADMET_CLASSIFICATIONS = {
  caco2: {
    high: { min: -5.15, label: 'High' },
    medium: { min: -6, label: 'Medium' },
    low: { max: -6, label: 'Low' },
  },
  bbb: {
    permeable: { min: 0.5, label: 'BBB+' },
    nonPermeable: { max: 0.5, label: 'BBB-' },
  },
  hia: {
    high: { min: 0.7, label: 'High' },
    low: { max: 0.3, label: 'Low' },
  },
};

// Toxicity classifications
export const TOXICITY_CLASSES = {
  ld50: [
    { max: 5, label: 'Class I - Fatal', color: '#dc2626' },
    { max: 50, label: 'Class II - Fatal', color: '#ea580c' },
    { max: 300, label: 'Class III - Toxic', color: '#f59e0b' },
    { max: 2000, label: 'Class IV - Harmful', color: '#eab308' },
    { max: 5000, label: 'Class V - May be harmful', color: '#84cc16' },
    { min: 5000, label: 'Class VI - Non-toxic', color: '#22c55e' },
  ],
};

// Visualization colors
export const MOLECULE_COLORS = {
  carbon: '#404040',
  hydrogen: '#ffffff',
  oxygen: '#ff0000',
  nitrogen: '#0000ff',
  sulfur: '#ffff00',
  phosphorus: '#ff8000',
  fluorine: '#00ff00',
  chlorine: '#00ff00',
  bromine: '#a52a2a',
  iodine: '#940094',
};

// Keyboard shortcuts
export const KEYBOARD_SHORTCUTS = {
  'Ctrl+N': 'New Analysis',
  'Ctrl+O': 'Open File',
  'Ctrl+S': 'Save Results',
  'Ctrl+Shift+E': 'Export',
  'Ctrl+,': 'Settings',
  'Ctrl+Shift+D': 'Toggle Dark Mode',
  'Ctrl+1': 'Molecule Input',
  'Ctrl+2': 'Properties',
  'Ctrl+3': 'ADMET',
  'Ctrl+4': 'Targets',
  'Ctrl+5': 'Peptides',
  'Ctrl+6': 'Chat',
  'Ctrl+7': 'Database',
};

// File extensions
export const SUPPORTED_FILE_EXTENSIONS = {
  molecules: ['.sdf', '.mol', '.mol2', '.pdb', '.smiles', '.smi'],
  peptides: ['.fasta', '.fa', '.pdb'],
  data: ['.csv', '.xlsx', '.json'],
  images: ['.png', '.svg'],
};

// Module IDs for navigation
export const MODULE_IDS = {
  INPUT: 'input',
  PROPERTIES: 'properties',
  ADMET: 'admet',
  DTI: 'dti',
  PEPTIDE: 'peptide',
  CHAT: 'chat',
  DATABASE: 'database',
  SETTINGS: 'settings',
};
