import React from 'react';
import { useAppStore } from '../../store/appStore';
import { useMolecule } from '../../hooks/useMolecule';
import {
  Scale,
  Droplet,
  Compass,
  CircleDot,
  Atom,
  RotateCw,
  CheckCircle,
  XCircle,
  AlertTriangle,
  Loader2,
} from 'lucide-react';
import { clsx } from 'clsx';
import { LIPINSKI_RULES, VEBER_RULES } from '@shared/constants';

export const PropertyPanel: React.FC = () => {
  const { currentMolecule } = useAppStore();
  const { properties, drugLikeness, isLoading, runFullAnalysis } = useMolecule(
    currentMolecule?.smiles
  );

  if (!currentMolecule) {
    return (
      <div className="h-full flex items-center justify-center text-dark-500">
        <div className="text-center">
          <Scale size={48} className="mx-auto mb-4 opacity-50" />
          <p>No molecule selected</p>
          <p className="text-sm mt-1">Load a molecule to see its properties</p>
        </div>
      </div>
    );
  }

  return (
    <div className="space-y-4">
      {/* Header */}
      <div className="flex items-center justify-between">
        <div>
          <h1 className="text-xl font-semibold">Molecular Properties</h1>
          <p className="text-sm text-dark-400 mt-1">
            {currentMolecule.name || currentMolecule.smiles.slice(0, 40) + '...'}
          </p>
        </div>
        <button
          onClick={runFullAnalysis}
          disabled={isLoading}
          className="btn btn-primary"
        >
          {isLoading ? <Loader2 size={18} className="animate-spin" /> : <RotateCw size={18} />}
          Refresh
        </button>
      </div>

      {/* Loading State */}
      {isLoading && !properties && (
        <div className="card p-8 text-center">
          <Loader2 size={32} className="mx-auto animate-spin text-primary-500 mb-4" />
          <p className="text-dark-400">Calculating properties...</p>
        </div>
      )}

      {/* Physicochemical Properties */}
      {properties && (
        <div className="card">
          <div className="card-header">
            <h2 className="font-medium">Physicochemical Properties</h2>
          </div>
          <div className="card-body">
            <div className="grid grid-cols-2 md:grid-cols-3 lg:grid-cols-4 gap-4">
              <PropertyCard
                label="Molecular Weight"
                value={properties.mw.toFixed(2)}
                unit="g/mol"
                icon={Scale}
                status={properties.mw <= 500 ? 'good' : 'warning'}
              />
              <PropertyCard
                label="LogP"
                value={properties.logP.toFixed(2)}
                icon={Droplet}
                status={properties.logP <= 5 ? 'good' : 'warning'}
              />
              <PropertyCard
                label="TPSA"
                value={properties.tpsa.toFixed(2)}
                unit="Å²"
                icon={Compass}
                status={properties.tpsa <= 140 ? 'good' : 'warning'}
              />
              <PropertyCard
                label="H-Bond Donors"
                value={properties.hbd.toString()}
                icon={CircleDot}
                status={properties.hbd <= 5 ? 'good' : 'warning'}
              />
              <PropertyCard
                label="H-Bond Acceptors"
                value={properties.hba.toString()}
                icon={CircleDot}
                status={properties.hba <= 10 ? 'good' : 'warning'}
              />
              <PropertyCard
                label="Rotatable Bonds"
                value={properties.rotatable_bonds.toString()}
                icon={RotateCw}
                status={properties.rotatable_bonds <= 10 ? 'good' : 'warning'}
              />
              <PropertyCard
                label="Heavy Atoms"
                value={properties.heavy_atoms.toString()}
                icon={Atom}
              />
              <PropertyCard
                label="Aromatic Rings"
                value={properties.aromatic_rings.toString()}
                icon={CircleDot}
              />
            </div>
          </div>
        </div>
      )}

      {/* Drug-likeness Rules */}
      {drugLikeness && (
        <div className="card">
          <div className="card-header">
            <h2 className="font-medium">Drug-likeness Assessment</h2>
          </div>
          <div className="card-body space-y-4">
            {/* Lipinski's Rule of Five */}
            <RuleCard
              title="Lipinski's Rule of Five"
              passed={drugLikeness.lipinski.passed}
              violations={drugLikeness.lipinski.violations}
              details={drugLikeness.lipinski.details}
            />

            {/* Veber's Rules */}
            <RuleCard
              title="Veber's Rules"
              passed={drugLikeness.veber.passed}
              details={drugLikeness.veber.details}
            />

            {/* QED Score */}
            <div className="flex items-center justify-between p-3 bg-dark-800 rounded-lg">
              <div>
                <span className="font-medium">QED Score</span>
                <p className="text-xs text-dark-500 mt-0.5">
                  Quantitative Estimate of Drug-likeness (0-1)
                </p>
              </div>
              <div className="text-right">
                <span
                  className={clsx(
                    'text-2xl font-bold',
                    drugLikeness.qed >= 0.67
                      ? 'text-green-400'
                      : drugLikeness.qed >= 0.33
                      ? 'text-yellow-400'
                      : 'text-red-400'
                  )}
                >
                  {drugLikeness.qed.toFixed(3)}
                </span>
              </div>
            </div>

            {/* Synthetic Accessibility */}
            <div className="flex items-center justify-between p-3 bg-dark-800 rounded-lg">
              <div>
                <span className="font-medium">Synthetic Accessibility</span>
                <p className="text-xs text-dark-500 mt-0.5">
                  Ease of synthesis (1=easy, 10=difficult)
                </p>
              </div>
              <div className="text-right">
                <span
                  className={clsx(
                    'text-2xl font-bold',
                    drugLikeness.synthetic_accessibility <= 4
                      ? 'text-green-400'
                      : drugLikeness.synthetic_accessibility <= 6
                      ? 'text-yellow-400'
                      : 'text-red-400'
                  )}
                >
                  {drugLikeness.synthetic_accessibility.toFixed(2)}
                </span>
              </div>
            </div>

            {/* PAINS Alerts */}
            {drugLikeness.pains_alerts.length > 0 && (
              <div className="p-3 bg-red-500/10 border border-red-500/30 rounded-lg">
                <div className="flex items-center gap-2 text-red-400 mb-2">
                  <AlertTriangle size={16} />
                  <span className="font-medium">PAINS Alerts</span>
                </div>
                <ul className="text-sm text-red-300 space-y-1">
                  {drugLikeness.pains_alerts.map((alert, i) => (
                    <li key={i}>{alert}</li>
                  ))}
                </ul>
              </div>
            )}
          </div>
        </div>
      )}
    </div>
  );
};

interface PropertyCardProps {
  label: string;
  value: string;
  unit?: string;
  icon: React.ElementType;
  status?: 'good' | 'warning' | 'bad';
}

const PropertyCard: React.FC<PropertyCardProps> = ({
  label,
  value,
  unit,
  icon: Icon,
  status,
}) => {
  return (
    <div className="p-3 bg-dark-800 rounded-lg">
      <div className="flex items-center gap-2 text-dark-400 mb-2">
        <Icon size={14} />
        <span className="text-xs">{label}</span>
      </div>
      <div className="flex items-baseline gap-1">
        <span
          className={clsx(
            'text-xl font-semibold',
            status === 'good' && 'text-green-400',
            status === 'warning' && 'text-yellow-400',
            status === 'bad' && 'text-red-400',
            !status && 'text-dark-100'
          )}
        >
          {value}
        </span>
        {unit && <span className="text-xs text-dark-500">{unit}</span>}
      </div>
    </div>
  );
};

interface RuleCardProps {
  title: string;
  passed: boolean;
  violations?: number;
  details: string[];
}

const RuleCard: React.FC<RuleCardProps> = ({ title, passed, violations, details }) => {
  return (
    <div
      className={clsx(
        'p-3 rounded-lg border',
        passed
          ? 'bg-green-500/10 border-green-500/30'
          : 'bg-red-500/10 border-red-500/30'
      )}
    >
      <div className="flex items-center justify-between mb-2">
        <div className="flex items-center gap-2">
          {passed ? (
            <CheckCircle size={18} className="text-green-400" />
          ) : (
            <XCircle size={18} className="text-red-400" />
          )}
          <span className="font-medium">{title}</span>
        </div>
        <span
          className={clsx(
            'text-sm',
            passed ? 'text-green-400' : 'text-red-400'
          )}
        >
          {passed ? 'Passed' : `${violations || details.length} violation(s)`}
        </span>
      </div>
      {details.length > 0 && (
        <ul className="text-sm text-dark-300 space-y-0.5 ml-6">
          {details.map((detail, i) => (
            <li key={i}>{detail}</li>
          ))}
        </ul>
      )}
    </div>
  );
};
