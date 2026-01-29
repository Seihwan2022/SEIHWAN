import React from 'react';
import { useAppStore } from '../../store/appStore';
import { Beaker, Sun, Moon, Monitor } from 'lucide-react';

export const Header: React.FC = () => {
  const { settings, setSettings, currentMolecule } = useAppStore();

  const cycleTheme = () => {
    const themes: Array<'light' | 'dark' | 'system'> = ['dark', 'light', 'system'];
    const currentIndex = themes.indexOf(settings.theme);
    const nextTheme = themes[(currentIndex + 1) % themes.length];
    setSettings({ theme: nextTheme });
  };

  const ThemeIcon = settings.theme === 'dark' ? Moon : settings.theme === 'light' ? Sun : Monitor;

  return (
    <header className="h-12 bg-dark-900 border-b border-dark-700 flex items-center justify-between px-4">
      {/* Logo and Title */}
      <div className="flex items-center gap-3">
        <div className="flex items-center gap-2">
          <Beaker className="w-6 h-6 text-primary-500" />
          <span className="font-semibold text-lg text-gradient">MolTBot</span>
        </div>
        <span className="text-xs text-dark-500 hidden sm:inline">AI Molecular Analysis</span>
      </div>

      {/* Current Molecule Info */}
      {currentMolecule && (
        <div className="hidden md:flex items-center gap-2 px-3 py-1 bg-dark-800 rounded-lg">
          <span className="text-xs text-dark-400">Current:</span>
          <span className="text-sm font-mono text-primary-400 max-w-xs truncate">
            {currentMolecule.name || currentMolecule.smiles.slice(0, 30)}
            {!currentMolecule.name && currentMolecule.smiles.length > 30 && '...'}
          </span>
        </div>
      )}

      {/* Actions */}
      <div className="flex items-center gap-2">
        <button
          onClick={cycleTheme}
          className="p-2 text-dark-400 hover:text-dark-100 hover:bg-dark-800 rounded-lg transition-colors"
          title={`Theme: ${settings.theme}`}
        >
          <ThemeIcon size={18} />
        </button>
      </div>
    </header>
  );
};
