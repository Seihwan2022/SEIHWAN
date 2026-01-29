import React, { useState, useCallback } from 'react';
import { useAppStore } from '../../store/appStore';
import { analyzePeptide, predictCPP, predictPeptideStructure } from '../../services/api';
import {
  Dna,
  Search,
  Loader2,
  Copy,
  Check,
  RefreshCw,
  Download,
  Sparkles,
  AlertCircle,
} from 'lucide-react';
import { clsx } from 'clsx';
import { v4 as uuidv4 } from 'uuid';
import type { Peptide } from '@shared/types';
import { AMINO_ACIDS } from '@shared/constants';

export const PeptidePanel: React.FC = () => {
  const { currentPeptide, setCurrentPeptide, addPeptide, peptides, addToast } = useAppStore();
  const [sequenceInput, setSequenceInput] = useState('');
  const [nameInput, setNameInput] = useState('');
  const [isAnalyzing, setIsAnalyzing] = useState(false);
  const [isPredictingCPP, setIsPredictingCPP] = useState(false);
  const [isPredictingStructure, setIsPredictingStructure] = useState(false);
  const [cppResult, setCppResult] = useState<{
    probability: number;
    classification: string;
    features: Record<string, number>;
  } | null>(null);
  const [copied, setCopied] = useState(false);

  const validateSequence = (seq: string): boolean => {
    const cleanSeq = seq.toUpperCase().replace(/\s/g, '');
    return /^[ACDEFGHIKLMNPQRSTVWY]+$/.test(cleanSeq);
  };

  const handleAnalyze = async () => {
    if (!sequenceInput.trim()) return;

    const cleanSequence = sequenceInput.toUpperCase().replace(/\s/g, '');

    if (!validateSequence(cleanSequence)) {
      addToast({ type: 'error', message: 'Invalid amino acid sequence' });
      return;
    }

    setIsAnalyzing(true);
    try {
      const response = await analyzePeptide(cleanSequence);
      if (response.success && response.data) {
        const peptide: Peptide = {
          ...response.data,
          id: uuidv4(),
          name: nameInput.trim() || undefined,
          created_at: new Date().toISOString(),
        };
        setCurrentPeptide(peptide);
        addPeptide(peptide);
        setCppResult(null);
        addToast({ type: 'success', message: 'Peptide analyzed successfully' });
      } else {
        addToast({ type: 'error', message: response.error || 'Analysis failed' });
      }
    } catch (error) {
      addToast({ type: 'error', message: 'Failed to analyze peptide' });
    } finally {
      setIsAnalyzing(false);
    }
  };

  const handlePredictCPP = async () => {
    if (!currentPeptide?.sequence) return;

    setIsPredictingCPP(true);
    try {
      const response = await predictCPP(currentPeptide.sequence);
      if (response.success && response.data) {
        setCppResult(response.data);
        addToast({ type: 'success', message: 'CPP prediction completed' });
      }
    } catch (error) {
      addToast({ type: 'error', message: 'CPP prediction failed' });
    } finally {
      setIsPredictingCPP(false);
    }
  };

  const handlePredictStructure = async () => {
    if (!currentPeptide?.sequence) return;

    setIsPredictingStructure(true);
    try {
      const response = await predictPeptideStructure(currentPeptide.sequence);
      if (response.success && response.data) {
        setCurrentPeptide({
          ...currentPeptide,
          structure_pdb: response.data.pdb,
        });
        addToast({ type: 'success', message: 'Structure prediction completed' });
      }
    } catch (error) {
      addToast({ type: 'error', message: 'Structure prediction failed' });
    } finally {
      setIsPredictingStructure(false);
    }
  };

  const copySequence = async () => {
    if (currentPeptide?.sequence) {
      await navigator.clipboard.writeText(currentPeptide.sequence);
      setCopied(true);
      setTimeout(() => setCopied(false), 2000);
    }
  };

  const examplePeptides = [
    { name: 'TAT (CPP)', sequence: 'GRKKRRQRRRPPQ' },
    { name: 'Penetratin', sequence: 'RQIKIWFQNRRMKWKK' },
    { name: 'Insulin B', sequence: 'FVNQHLCGSHLVEALYLVCGERGFFYTPKT' },
  ];

  return (
    <div className="space-y-4">
      {/* Input Section */}
      <div className="card">
        <div className="card-header">
          <h2 className="font-medium">Peptide Sequence Input</h2>
        </div>
        <div className="card-body space-y-3">
          <div className="flex gap-2">
            <div className="flex-1">
              <textarea
                value={sequenceInput}
                onChange={(e) => setSequenceInput(e.target.value)}
                placeholder="Enter peptide sequence (one-letter amino acid codes)"
                className="input font-mono h-24 resize-none"
                disabled={isAnalyzing}
              />
            </div>
            <div className="flex flex-col gap-2">
              <input
                type="text"
                value={nameInput}
                onChange={(e) => setNameInput(e.target.value)}
                placeholder="Name (optional)"
                className="input"
              />
              <button
                onClick={handleAnalyze}
                disabled={!sequenceInput.trim() || isAnalyzing}
                className="btn btn-primary flex-1"
              >
                {isAnalyzing ? (
                  <Loader2 size={18} className="animate-spin" />
                ) : (
                  <Sparkles size={18} />
                )}
                Analyze
              </button>
            </div>
          </div>

          {/* Examples */}
          <div className="flex items-center gap-2 flex-wrap">
            <span className="text-xs text-dark-500">Examples:</span>
            {examplePeptides.map((pep) => (
              <button
                key={pep.name}
                onClick={() => {
                  setSequenceInput(pep.sequence);
                  setNameInput(pep.name);
                }}
                className="px-2 py-0.5 text-xs bg-dark-800 hover:bg-dark-700 rounded-full text-dark-300"
              >
                {pep.name}
              </button>
            ))}
          </div>
        </div>
      </div>

      {currentPeptide && (
        <>
          {/* Basic Properties */}
          <div className="card">
            <div className="card-header flex items-center justify-between">
              <h2 className="font-medium">
                {currentPeptide.name || 'Peptide'} Properties
              </h2>
              <button onClick={copySequence} className="btn btn-ghost btn-sm">
                {copied ? <Check size={14} className="text-green-400" /> : <Copy size={14} />}
              </button>
            </div>
            <div className="card-body">
              {/* Sequence Display */}
              <div className="mb-4 p-3 bg-dark-800 rounded-lg">
                <div className="font-mono text-sm break-all leading-relaxed">
                  {currentPeptide.sequence.split('').map((aa, i) => (
                    <span
                      key={i}
                      className={clsx(
                        'inline-block w-5 text-center',
                        ['K', 'R', 'H'].includes(aa) && 'text-blue-400', // Basic
                        ['D', 'E'].includes(aa) && 'text-red-400', // Acidic
                        ['S', 'T', 'N', 'Q'].includes(aa) && 'text-green-400', // Polar
                        ['A', 'V', 'L', 'I', 'M', 'F', 'W', 'P'].includes(aa) && 'text-yellow-400', // Hydrophobic
                        ['C', 'G', 'Y'].includes(aa) && 'text-purple-400' // Special
                      )}
                      title={AMINO_ACIDS[aa as keyof typeof AMINO_ACIDS]?.name || aa}
                    >
                      {aa}
                    </span>
                  ))}
                </div>
                <div className="mt-2 text-xs text-dark-500">
                  Length: {currentPeptide.length} amino acids
                </div>
              </div>

              {/* Property Grid */}
              <div className="grid grid-cols-2 md:grid-cols-4 gap-4">
                <PropertyBox label="Molecular Weight" value={`${currentPeptide.mw.toFixed(2)} Da`} />
                <PropertyBox label="Isoelectric Point (pI)" value={currentPeptide.pI.toFixed(2)} />
                <PropertyBox
                  label="Net Charge (pH 7)"
                  value={currentPeptide.charge > 0 ? `+${currentPeptide.charge.toFixed(1)}` : currentPeptide.charge.toFixed(1)}
                />
                <PropertyBox label="GRAVY" value={currentPeptide.gravy.toFixed(3)} />
                <PropertyBox
                  label="Instability Index"
                  value={currentPeptide.instability_index.toFixed(2)}
                  status={currentPeptide.instability_index < 40 ? 'good' : 'warning'}
                />
                <PropertyBox label="Aromaticity" value={`${(currentPeptide.aromaticity * 100).toFixed(1)}%`} />
              </div>
            </div>
          </div>

          {/* CPP Prediction */}
          <div className="card">
            <div className="card-header flex items-center justify-between">
              <div>
                <h2 className="font-medium">Cell-Penetrating Peptide (CPP) Prediction</h2>
                <p className="text-xs text-dark-500 mt-0.5">
                  Predict cell membrane penetration capability
                </p>
              </div>
              <button
                onClick={handlePredictCPP}
                disabled={isPredictingCPP}
                className="btn btn-secondary btn-sm"
              >
                {isPredictingCPP ? (
                  <Loader2 size={14} className="animate-spin" />
                ) : (
                  <RefreshCw size={14} />
                )}
                Predict
              </button>
            </div>
            <div className="card-body">
              {cppResult ? (
                <div className="space-y-4">
                  <div className="flex items-center justify-between">
                    <div>
                      <span className="text-sm text-dark-400">CPP Probability</span>
                      <div
                        className={clsx(
                          'text-3xl font-bold',
                          cppResult.probability > 0.7
                            ? 'text-green-400'
                            : cppResult.probability > 0.4
                            ? 'text-yellow-400'
                            : 'text-red-400'
                        )}
                      >
                        {(cppResult.probability * 100).toFixed(1)}%
                      </div>
                    </div>
                    <span
                      className={clsx(
                        'px-4 py-2 rounded-lg text-lg font-medium',
                        cppResult.classification === 'CPP'
                          ? 'bg-green-500/20 text-green-400'
                          : 'bg-red-500/20 text-red-400'
                      )}
                    >
                      {cppResult.classification}
                    </span>
                  </div>

                  {/* Feature breakdown */}
                  {Object.keys(cppResult.features).length > 0 && (
                    <div className="pt-4 border-t border-dark-700">
                      <h3 className="text-sm font-medium mb-2">Feature Analysis</h3>
                      <div className="grid grid-cols-2 md:grid-cols-3 gap-2">
                        {Object.entries(cppResult.features).map(([key, value]) => (
                          <div
                            key={key}
                            className="px-3 py-2 bg-dark-800 rounded-lg text-sm"
                          >
                            <span className="text-dark-400">{key}:</span>
                            <span className="ml-2 font-mono">{value.toFixed(3)}</span>
                          </div>
                        ))}
                      </div>
                    </div>
                  )}
                </div>
              ) : (
                <div className="text-center py-4 text-dark-500">
                  <p>Click "Predict" to analyze CPP properties</p>
                </div>
              )}
            </div>
          </div>

          {/* Structure Prediction */}
          <div className="card">
            <div className="card-header flex items-center justify-between">
              <div>
                <h2 className="font-medium">3D Structure Prediction</h2>
                <p className="text-xs text-dark-500 mt-0.5">
                  Predict peptide structure using ESMFold/AlphaFold
                </p>
              </div>
              <button
                onClick={handlePredictStructure}
                disabled={isPredictingStructure}
                className="btn btn-secondary btn-sm"
              >
                {isPredictingStructure ? (
                  <Loader2 size={14} className="animate-spin" />
                ) : (
                  <Dna size={14} />
                )}
                Predict Structure
              </button>
            </div>
            <div className="card-body">
              {currentPeptide.structure_pdb ? (
                <div className="space-y-3">
                  <div className="h-64 bg-black rounded-lg flex items-center justify-center">
                    <p className="text-dark-500">3D structure viewer (3Dmol.js)</p>
                  </div>
                  <button className="btn btn-secondary btn-sm">
                    <Download size={14} />
                    Download PDB
                  </button>
                </div>
              ) : (
                <div className="text-center py-8 text-dark-500">
                  <Dna size={32} className="mx-auto mb-2 opacity-50" />
                  <p>No structure predicted yet</p>
                  <p className="text-xs mt-1">Click "Predict Structure" to generate</p>
                </div>
              )}
            </div>
          </div>
        </>
      )}

      {!currentPeptide && (
        <div className="card h-64 flex items-center justify-center text-dark-500">
          <div className="text-center">
            <Dna size={48} className="mx-auto mb-4 opacity-50" />
            <p>No peptide loaded</p>
            <p className="text-sm mt-1">Enter a sequence above to analyze</p>
          </div>
        </div>
      )}
    </div>
  );
};

interface PropertyBoxProps {
  label: string;
  value: string;
  status?: 'good' | 'warning' | 'bad';
}

const PropertyBox: React.FC<PropertyBoxProps> = ({ label, value, status }) => {
  return (
    <div className="p-3 bg-dark-800 rounded-lg">
      <div className="text-xs text-dark-500 mb-1">{label}</div>
      <div
        className={clsx(
          'text-lg font-semibold',
          status === 'good' && 'text-green-400',
          status === 'warning' && 'text-yellow-400',
          status === 'bad' && 'text-red-400',
          !status && 'text-dark-100'
        )}
      >
        {value}
      </div>
    </div>
  );
};
