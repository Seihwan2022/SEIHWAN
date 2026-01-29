import React, { useState } from 'react';
import { useAppStore } from '../../store/appStore';
import { useMolecule } from '../../hooks/useMolecule';
import {
  Target,
  Search,
  Loader2,
  RefreshCw,
  ExternalLink,
  ChevronDown,
  ChevronUp,
  Filter,
} from 'lucide-react';
import { clsx } from 'clsx';
import type { TargetPrediction } from '@shared/types';

export const TargetPanel: React.FC = () => {
  const { currentMolecule } = useAppStore();
  const { targets, isLoading, runFullAnalysis } = useMolecule(currentMolecule?.smiles);
  const [expandedTarget, setExpandedTarget] = useState<string | null>(null);
  const [confidenceFilter, setConfidenceFilter] = useState(0.5);
  const [searchQuery, setSearchQuery] = useState('');

  if (!currentMolecule) {
    return (
      <div className="h-full flex items-center justify-center text-dark-500">
        <div className="text-center">
          <Target size={48} className="mx-auto mb-4 opacity-50" />
          <p>No molecule selected</p>
          <p className="text-sm mt-1">Load a molecule to predict drug-target interactions</p>
        </div>
      </div>
    );
  }

  if (isLoading && !targets) {
    return (
      <div className="h-full flex items-center justify-center">
        <div className="text-center">
          <Loader2 size={48} className="mx-auto animate-spin text-primary-500 mb-4" />
          <p className="text-dark-400">Predicting target interactions...</p>
          <p className="text-xs text-dark-500 mt-1">Analyzing potential binding sites</p>
        </div>
      </div>
    );
  }

  if (!targets || targets.length === 0) {
    return (
      <div className="h-full flex flex-col items-center justify-center text-dark-500">
        <Target size={48} className="mb-4 opacity-50" />
        <p>No target predictions available</p>
        <button onClick={runFullAnalysis} className="btn btn-primary mt-4">
          <RefreshCw size={16} />
          Run DTI Prediction
        </button>
      </div>
    );
  }

  const filteredTargets = targets
    .filter((t) => t.confidence_score >= confidenceFilter)
    .filter(
      (t) =>
        !searchQuery ||
        t.target_name.toLowerCase().includes(searchQuery.toLowerCase()) ||
        t.gene_name.toLowerCase().includes(searchQuery.toLowerCase())
    );

  return (
    <div className="space-y-4">
      {/* Header */}
      <div className="flex items-center justify-between">
        <div>
          <h1 className="text-xl font-semibold">Target Interaction Predictions</h1>
          <p className="text-sm text-dark-400 mt-1">
            {targets.length} potential targets identified
          </p>
        </div>
        <button
          onClick={runFullAnalysis}
          disabled={isLoading}
          className="btn btn-secondary"
        >
          {isLoading ? <Loader2 size={16} className="animate-spin" /> : <RefreshCw size={16} />}
          Refresh
        </button>
      </div>

      {/* Filters */}
      <div className="card">
        <div className="card-body flex flex-wrap items-center gap-4">
          {/* Search */}
          <div className="flex-1 min-w-[200px]">
            <div className="relative">
              <Search
                size={16}
                className="absolute left-3 top-1/2 -translate-y-1/2 text-dark-500"
              />
              <input
                type="text"
                value={searchQuery}
                onChange={(e) => setSearchQuery(e.target.value)}
                placeholder="Search targets..."
                className="input pl-9"
              />
            </div>
          </div>

          {/* Confidence Filter */}
          <div className="flex items-center gap-2">
            <Filter size={16} className="text-dark-500" />
            <span className="text-sm text-dark-400">Confidence:</span>
            <select
              value={confidenceFilter}
              onChange={(e) => setConfidenceFilter(parseFloat(e.target.value))}
              className="input w-auto"
            >
              <option value={0}>All</option>
              <option value={0.3}>≥ 30%</option>
              <option value={0.5}>≥ 50%</option>
              <option value={0.7}>≥ 70%</option>
              <option value={0.9}>≥ 90%</option>
            </select>
          </div>

          <span className="text-sm text-dark-500">
            Showing {filteredTargets.length} of {targets.length}
          </span>
        </div>
      </div>

      {/* Target List */}
      <div className="space-y-2">
        {filteredTargets.map((target) => (
          <TargetCard
            key={target.target_id}
            target={target}
            isExpanded={expandedTarget === target.target_id}
            onToggle={() =>
              setExpandedTarget(
                expandedTarget === target.target_id ? null : target.target_id
              )
            }
          />
        ))}
      </div>

      {filteredTargets.length === 0 && (
        <div className="text-center py-8 text-dark-500">
          <p>No targets match your filters</p>
        </div>
      )}
    </div>
  );
};

interface TargetCardProps {
  target: TargetPrediction;
  isExpanded: boolean;
  onToggle: () => void;
}

const TargetCard: React.FC<TargetCardProps> = ({ target, isExpanded, onToggle }) => {
  const confidenceColor =
    target.confidence_score >= 0.7
      ? 'text-green-400'
      : target.confidence_score >= 0.5
      ? 'text-yellow-400'
      : 'text-red-400';

  return (
    <div className="card overflow-hidden">
      {/* Header Row */}
      <button
        onClick={onToggle}
        className="w-full px-4 py-3 flex items-center gap-4 hover:bg-dark-800 transition-colors"
      >
        <div className="flex-1 text-left">
          <div className="flex items-center gap-2">
            <span className="font-medium">{target.target_name}</span>
            <span className="text-xs px-2 py-0.5 bg-dark-700 rounded text-dark-400">
              {target.gene_name}
            </span>
          </div>
          <div className="text-xs text-dark-500 mt-1">
            {target.organism} • {target.interaction_type}
          </div>
        </div>

        {/* Binding Probability */}
        <div className="text-right">
          <div className="text-sm text-dark-400">Binding Probability</div>
          <div className={clsx('text-xl font-bold', confidenceColor)}>
            {(target.binding_probability * 100).toFixed(1)}%
          </div>
        </div>

        {/* Confidence Score */}
        <div className="text-right">
          <div className="text-sm text-dark-400">Confidence</div>
          <div className={clsx('text-xl font-bold', confidenceColor)}>
            {(target.confidence_score * 100).toFixed(0)}%
          </div>
        </div>

        {/* Toggle */}
        <div className="text-dark-400">
          {isExpanded ? <ChevronUp size={20} /> : <ChevronDown size={20} />}
        </div>
      </button>

      {/* Expanded Details */}
      {isExpanded && (
        <div className="px-4 py-3 bg-dark-800/50 border-t border-dark-700 space-y-3">
          <div className="grid grid-cols-2 md:grid-cols-4 gap-4">
            <div>
              <span className="text-xs text-dark-500">UniProt ID</span>
              <div className="flex items-center gap-1">
                <span className="font-mono text-sm">{target.uniprot_id}</span>
                <a
                  href={`https://www.uniprot.org/uniprotkb/${target.uniprot_id}`}
                  target="_blank"
                  rel="noopener noreferrer"
                  className="text-primary-400 hover:text-primary-300"
                >
                  <ExternalLink size={12} />
                </a>
              </div>
            </div>

            {target.binding_affinity && (
              <div>
                <span className="text-xs text-dark-500">Binding Affinity</span>
                <div className="font-mono text-sm">
                  {target.binding_affinity.toFixed(2)} {target.affinity_unit || 'pKd'}
                </div>
              </div>
            )}

            <div>
              <span className="text-xs text-dark-500">Interaction Type</span>
              <div className="text-sm">{target.interaction_type}</div>
            </div>

            {target.pathway && (
              <div>
                <span className="text-xs text-dark-500">Pathway</span>
                <div className="text-sm">{target.pathway}</div>
              </div>
            )}
          </div>

          {/* Confidence Bar */}
          <div>
            <div className="flex items-center justify-between text-xs text-dark-500 mb-1">
              <span>Prediction Confidence</span>
              <span>{(target.confidence_score * 100).toFixed(1)}%</span>
            </div>
            <div className="h-2 bg-dark-700 rounded-full overflow-hidden">
              <div
                className={clsx(
                  'h-full transition-all',
                  target.confidence_score >= 0.7
                    ? 'bg-green-500'
                    : target.confidence_score >= 0.5
                    ? 'bg-yellow-500'
                    : 'bg-red-500'
                )}
                style={{ width: `${target.confidence_score * 100}%` }}
              />
            </div>
          </div>
        </div>
      )}
    </div>
  );
};
