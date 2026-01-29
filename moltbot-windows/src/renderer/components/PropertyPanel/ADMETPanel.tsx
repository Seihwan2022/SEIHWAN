import React from 'react';
import { useAppStore } from '../../store/appStore';
import { useMolecule } from '../../hooks/useMolecule';
import {
  Pill,
  Activity,
  Brain,
  Liver,
  AlertTriangle,
  Loader2,
  RefreshCw,
  ChevronRight,
} from 'lucide-react';
import { clsx } from 'clsx';

export const ADMETPanel: React.FC = () => {
  const { currentMolecule } = useAppStore();
  const { admet, isLoading, runFullAnalysis } = useMolecule(currentMolecule?.smiles);

  if (!currentMolecule) {
    return (
      <div className="h-full flex items-center justify-center text-dark-500">
        <div className="text-center">
          <Activity size={48} className="mx-auto mb-4 opacity-50" />
          <p>No molecule selected</p>
          <p className="text-sm mt-1">Load a molecule to see ADMET predictions</p>
        </div>
      </div>
    );
  }

  if (isLoading && !admet) {
    return (
      <div className="h-full flex items-center justify-center">
        <div className="text-center">
          <Loader2 size={48} className="mx-auto animate-spin text-primary-500 mb-4" />
          <p className="text-dark-400">Predicting ADMET properties...</p>
          <p className="text-xs text-dark-500 mt-1">This may take a moment</p>
        </div>
      </div>
    );
  }

  if (!admet) {
    return (
      <div className="h-full flex flex-col items-center justify-center text-dark-500">
        <Activity size={48} className="mb-4 opacity-50" />
        <p>ADMET predictions not available</p>
        <button onClick={runFullAnalysis} className="btn btn-primary mt-4">
          <RefreshCw size={16} />
          Run ADMET Prediction
        </button>
      </div>
    );
  }

  return (
    <div className="space-y-4">
      {/* Header */}
      <div className="flex items-center justify-between">
        <div>
          <h1 className="text-xl font-semibold">ADMET Predictions</h1>
          <p className="text-sm text-dark-400 mt-1">
            Absorption, Distribution, Metabolism, Excretion, Toxicity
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

      <div className="grid md:grid-cols-2 gap-4">
        {/* Absorption */}
        <div className="card">
          <div className="card-header flex items-center gap-2">
            <Pill size={18} className="text-blue-400" />
            <h2 className="font-medium">Absorption</h2>
          </div>
          <div className="card-body space-y-3">
            <PredictionRow
              label="Caco-2 Permeability"
              value={admet.absorption.caco2_permeability.value}
              unit={admet.absorption.caco2_permeability.unit}
              classification={admet.absorption.caco2_permeability.classification}
            />
            <PredictionRow
              label="Human Intestinal Absorption"
              probability={admet.absorption.hia.probability}
              classification={admet.absorption.hia.classification}
            />
            <PredictionRow
              label="P-gp Substrate"
              probability={admet.absorption.pgp_substrate.probability}
              classification={admet.absorption.pgp_substrate.classification}
            />
            <PredictionRow
              label="P-gp Inhibitor"
              probability={admet.absorption.pgp_inhibitor.probability}
              classification={admet.absorption.pgp_inhibitor.classification}
            />
            <div className="pt-2 border-t border-dark-700">
              <div className="flex items-center justify-between">
                <span className="text-sm text-dark-400">Bioavailability Score</span>
                <span className="text-lg font-semibold text-primary-400">
                  {admet.absorption.bioavailability_score.toFixed(2)}
                </span>
              </div>
            </div>
          </div>
        </div>

        {/* Distribution */}
        <div className="card">
          <div className="card-header flex items-center gap-2">
            <Brain size={18} className="text-purple-400" />
            <h2 className="font-medium">Distribution</h2>
          </div>
          <div className="card-body space-y-3">
            <PredictionRow
              label="BBB Permeability"
              probability={admet.distribution.bbb_permeability.probability}
              classification={admet.distribution.bbb_permeability.classification}
            />
            <PredictionRow
              label="Plasma Protein Binding"
              value={admet.distribution.ppb.value}
              unit={admet.distribution.ppb.unit}
            />
            <PredictionRow
              label="Volume of Distribution"
              value={admet.distribution.vdss.value}
              unit={admet.distribution.vdss.unit}
            />
            <PredictionRow
              label="CNS Penetration"
              probability={admet.distribution.cns_penetration.probability}
              classification={admet.distribution.cns_penetration.classification}
            />
          </div>
        </div>

        {/* Metabolism */}
        <div className="card">
          <div className="card-header flex items-center gap-2">
            <Liver size={18} className="text-green-400" />
            <h2 className="font-medium">Metabolism</h2>
          </div>
          <div className="card-body space-y-3">
            <PredictionRow
              label="CYP1A2 Inhibitor"
              probability={admet.metabolism.cyp1a2_inhibitor.probability}
              classification={admet.metabolism.cyp1a2_inhibitor.classification}
            />
            <PredictionRow
              label="CYP2C9 Inhibitor"
              probability={admet.metabolism.cyp2c9_inhibitor.probability}
              classification={admet.metabolism.cyp2c9_inhibitor.classification}
            />
            <PredictionRow
              label="CYP2C19 Inhibitor"
              probability={admet.metabolism.cyp2c19_inhibitor.probability}
              classification={admet.metabolism.cyp2c19_inhibitor.classification}
            />
            <PredictionRow
              label="CYP2D6 Inhibitor"
              probability={admet.metabolism.cyp2d6_inhibitor.probability}
              classification={admet.metabolism.cyp2d6_inhibitor.classification}
            />
            <PredictionRow
              label="CYP3A4 Inhibitor"
              probability={admet.metabolism.cyp3a4_inhibitor.probability}
              classification={admet.metabolism.cyp3a4_inhibitor.classification}
            />
          </div>
        </div>

        {/* Excretion */}
        <div className="card">
          <div className="card-header flex items-center gap-2">
            <Activity size={18} className="text-orange-400" />
            <h2 className="font-medium">Excretion</h2>
          </div>
          <div className="card-body space-y-3">
            <PredictionRow
              label="Total Clearance"
              value={admet.excretion.clearance.value}
              unit={admet.excretion.clearance.unit}
              classification={admet.excretion.clearance.classification}
            />
            <PredictionRow
              label="Half-life"
              value={admet.excretion.half_life.value}
              unit={admet.excretion.half_life.unit}
              classification={admet.excretion.half_life.classification}
            />
          </div>
        </div>
      </div>

      {/* Toxicity */}
      <div className="card">
        <div className="card-header flex items-center gap-2">
          <AlertTriangle size={18} className="text-red-400" />
          <h2 className="font-medium">Toxicity</h2>
        </div>
        <div className="card-body">
          <div className="grid md:grid-cols-2 lg:grid-cols-3 gap-4">
            <ToxicityCard
              label="hERG Inhibition"
              probability={admet.toxicity.herg_inhibition.probability}
              classification={admet.toxicity.herg_inhibition.classification}
              description="Cardiotoxicity risk"
            />
            <ToxicityCard
              label="AMES Mutagenicity"
              probability={admet.toxicity.ames_mutagenicity.probability}
              classification={admet.toxicity.ames_mutagenicity.classification}
              description="Mutagenic potential"
            />
            <ToxicityCard
              label="Hepatotoxicity"
              probability={admet.toxicity.hepatotoxicity.probability}
              classification={admet.toxicity.hepatotoxicity.classification}
              description="Liver damage risk"
            />
            <ToxicityCard
              label="Skin Sensitization"
              probability={admet.toxicity.skin_sensitization.probability}
              classification={admet.toxicity.skin_sensitization.classification}
              description="Allergic reaction risk"
            />
            <ToxicityCard
              label="Carcinogenicity"
              probability={admet.toxicity.carcinogenicity.probability}
              classification={admet.toxicity.carcinogenicity.classification}
              description="Cancer risk"
            />
            <div className="p-4 bg-dark-800 rounded-lg">
              <div className="flex items-center justify-between mb-2">
                <span className="text-sm text-dark-400">LD50 (Acute Toxicity)</span>
                <span
                  className={clsx(
                    'text-xs px-2 py-0.5 rounded-full',
                    getToxicityColor(admet.toxicity.ld50.classification)
                  )}
                >
                  {admet.toxicity.ld50.classification}
                </span>
              </div>
              <div className="text-2xl font-bold text-dark-100">
                {admet.toxicity.ld50.value.toFixed(0)}{' '}
                <span className="text-sm font-normal text-dark-500">
                  {admet.toxicity.ld50.unit}
                </span>
              </div>
            </div>
          </div>
        </div>
      </div>
    </div>
  );
};

interface PredictionRowProps {
  label: string;
  value?: number;
  unit?: string;
  probability?: number;
  classification?: string;
}

const PredictionRow: React.FC<PredictionRowProps> = ({
  label,
  value,
  unit,
  probability,
  classification,
}) => {
  return (
    <div className="flex items-center justify-between py-1">
      <span className="text-sm text-dark-300">{label}</span>
      <div className="flex items-center gap-2">
        {value !== undefined && (
          <span className="font-mono text-sm">
            {typeof value === 'number' ? value.toFixed(2) : value}
            {unit && <span className="text-dark-500 ml-1">{unit}</span>}
          </span>
        )}
        {probability !== undefined && (
          <span className="font-mono text-sm">{(probability * 100).toFixed(1)}%</span>
        )}
        {classification && (
          <span
            className={clsx(
              'text-xs px-2 py-0.5 rounded-full',
              classification.toLowerCase().includes('high') ||
                classification.toLowerCase().includes('yes') ||
                classification.toLowerCase().includes('+')
                ? 'bg-green-500/20 text-green-400'
                : classification.toLowerCase().includes('low') ||
                  classification.toLowerCase().includes('no') ||
                  classification.toLowerCase().includes('-')
                ? 'bg-red-500/20 text-red-400'
                : 'bg-yellow-500/20 text-yellow-400'
            )}
          >
            {classification}
          </span>
        )}
      </div>
    </div>
  );
};

interface ToxicityCardProps {
  label: string;
  probability: number;
  classification: string;
  description: string;
}

const ToxicityCard: React.FC<ToxicityCardProps> = ({
  label,
  probability,
  classification,
  description,
}) => {
  const isPositive = classification.toLowerCase().includes('yes') || probability > 0.5;

  return (
    <div
      className={clsx(
        'p-4 rounded-lg border',
        isPositive
          ? 'bg-red-500/10 border-red-500/30'
          : 'bg-green-500/10 border-green-500/30'
      )}
    >
      <div className="flex items-center justify-between mb-2">
        <span className="font-medium text-sm">{label}</span>
        <span
          className={clsx(
            'text-xs px-2 py-0.5 rounded-full',
            isPositive ? 'bg-red-500/30 text-red-400' : 'bg-green-500/30 text-green-400'
          )}
        >
          {classification}
        </span>
      </div>
      <div className="text-xs text-dark-500 mb-2">{description}</div>
      <div className="flex items-center gap-2">
        <div className="flex-1 h-2 bg-dark-700 rounded-full overflow-hidden">
          <div
            className={clsx(
              'h-full transition-all',
              isPositive ? 'bg-red-500' : 'bg-green-500'
            )}
            style={{ width: `${probability * 100}%` }}
          />
        </div>
        <span className="text-sm font-mono">{(probability * 100).toFixed(1)}%</span>
      </div>
    </div>
  );
};

function getToxicityColor(classification: string): string {
  const cls = classification.toLowerCase();
  if (cls.includes('fatal') || cls.includes('class i') || cls.includes('class ii')) {
    return 'bg-red-500/20 text-red-400';
  }
  if (cls.includes('toxic') || cls.includes('class iii')) {
    return 'bg-orange-500/20 text-orange-400';
  }
  if (cls.includes('harmful') || cls.includes('class iv')) {
    return 'bg-yellow-500/20 text-yellow-400';
  }
  return 'bg-green-500/20 text-green-400';
}
