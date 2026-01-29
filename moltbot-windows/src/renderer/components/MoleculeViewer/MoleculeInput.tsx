import React, { useState, useCallback } from 'react';
import { useDropzone } from 'react-dropzone';
import { useAppStore } from '../../store/appStore';
import { useMolecule } from '../../hooks/useMolecule';
import { Search, Upload, Loader2, Sparkles, History, X } from 'lucide-react';
import { clsx } from 'clsx';

export const MoleculeInput: React.FC = () => {
  const [smilesInput, setSmilesInput] = useState('');
  const [nameInput, setNameInput] = useState('');
  const { molecules, currentMolecule, setCurrentMolecule } = useAppStore();
  const { loadMolecule, isAnalyzing } = useMolecule(currentMolecule?.smiles);

  const handleSubmit = async (e: React.FormEvent) => {
    e.preventDefault();
    if (!smilesInput.trim()) return;

    await loadMolecule(smilesInput.trim(), nameInput.trim() || undefined);
    setSmilesInput('');
    setNameInput('');
  };

  const onDrop = useCallback(
    async (acceptedFiles: File[]) => {
      for (const file of acceptedFiles) {
        const content = await file.text();

        // Simple SMILES file parsing (one SMILES per line)
        if (file.name.endsWith('.smi') || file.name.endsWith('.smiles')) {
          const lines = content.split('\n').filter((l) => l.trim());
          for (const line of lines) {
            const parts = line.split(/\s+/);
            const smiles = parts[0];
            const name = parts[1] || file.name;
            await loadMolecule(smiles, name);
          }
        }
        // SDF file parsing
        else if (file.name.endsWith('.sdf') || file.name.endsWith('.mol')) {
          // TODO: Parse SDF/MOL files
          console.log('SDF/MOL file parsing not yet implemented');
        }
      }
    },
    [loadMolecule]
  );

  const { getRootProps, getInputProps, isDragActive } = useDropzone({
    onDrop,
    accept: {
      'chemical/x-daylight-smiles': ['.smi', '.smiles'],
      'chemical/x-mdl-sdfile': ['.sdf'],
      'chemical/x-mdl-molfile': ['.mol'],
    },
    noClick: true,
  });

  const exampleMolecules = [
    { name: 'Aspirin', smiles: 'CC(=O)OC1=CC=CC=C1C(=O)O' },
    { name: 'Caffeine', smiles: 'CN1C=NC2=C1C(=O)N(C(=O)N2C)C' },
    { name: 'Ibuprofen', smiles: 'CC(C)CC1=CC=C(C=C1)C(C)C(=O)O' },
    { name: 'Penicillin G', smiles: 'CC1(C(N2C(S1)C(C2=O)NC(=O)CC3=CC=CC=C3)C(=O)O)C' },
  ];

  return (
    <div className="card" {...getRootProps()}>
      <input {...getInputProps()} />
      <div
        className={clsx(
          'p-4 transition-colors',
          isDragActive && 'bg-primary-500/10 border-2 border-dashed border-primary-500 rounded-xl'
        )}
      >
        {/* SMILES Input Form */}
        <form onSubmit={handleSubmit} className="space-y-3">
          <div className="flex gap-2">
            <div className="flex-1">
              <input
                type="text"
                value={smilesInput}
                onChange={(e) => setSmilesInput(e.target.value)}
                placeholder="Enter SMILES (e.g., CCO for ethanol)"
                className="input font-mono"
                disabled={isAnalyzing}
              />
            </div>
            <div className="w-48">
              <input
                type="text"
                value={nameInput}
                onChange={(e) => setNameInput(e.target.value)}
                placeholder="Name (optional)"
                className="input"
                disabled={isAnalyzing}
              />
            </div>
            <button
              type="submit"
              disabled={!smilesInput.trim() || isAnalyzing}
              className="btn btn-primary"
            >
              {isAnalyzing ? (
                <Loader2 size={18} className="animate-spin" />
              ) : (
                <Sparkles size={18} />
              )}
              Analyze
            </button>
          </div>

          {/* Quick Examples */}
          <div className="flex items-center gap-2 flex-wrap">
            <span className="text-xs text-dark-500">Examples:</span>
            {exampleMolecules.map((mol) => (
              <button
                key={mol.name}
                type="button"
                onClick={() => {
                  setSmilesInput(mol.smiles);
                  setNameInput(mol.name);
                }}
                className="px-2 py-0.5 text-xs bg-dark-800 hover:bg-dark-700 rounded-full text-dark-300 transition-colors"
              >
                {mol.name}
              </button>
            ))}
          </div>
        </form>

        {/* Drop Zone Indicator */}
        {isDragActive && (
          <div className="mt-4 py-8 text-center">
            <Upload size={32} className="mx-auto text-primary-400 mb-2" />
            <p className="text-primary-400">Drop molecule files here</p>
            <p className="text-xs text-dark-500 mt-1">Supports .smi, .smiles, .sdf, .mol</p>
          </div>
        )}

        {/* Recent Molecules */}
        {molecules.length > 0 && !isDragActive && (
          <div className="mt-4 pt-4 border-t border-dark-700">
            <div className="flex items-center gap-2 mb-2">
              <History size={14} className="text-dark-500" />
              <span className="text-xs text-dark-500">Recent molecules</span>
            </div>
            <div className="flex gap-2 flex-wrap">
              {molecules.slice(0, 5).map((mol) => (
                <button
                  key={mol.id}
                  onClick={() => setCurrentMolecule(mol)}
                  className={clsx(
                    'group flex items-center gap-2 px-3 py-1.5 text-sm rounded-lg transition-colors',
                    currentMolecule?.id === mol.id
                      ? 'bg-primary-600/20 text-primary-400 border border-primary-500/30'
                      : 'bg-dark-800 text-dark-300 hover:bg-dark-700'
                  )}
                >
                  <span className="truncate max-w-[120px]">
                    {mol.name || mol.smiles.slice(0, 15) + '...'}
                  </span>
                </button>
              ))}
            </div>
          </div>
        )}
      </div>
    </div>
  );
};
