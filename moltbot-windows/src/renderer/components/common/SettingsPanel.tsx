import React, { useState } from 'react';
import { useAppStore } from '../../store/appStore';
import { Save, Eye, EyeOff, RefreshCw } from 'lucide-react';

export const SettingsPanel: React.FC = () => {
  const { settings, setSettings, addToast } = useAppStore();
  const [showApiKey, setShowApiKey] = useState(false);
  const [apiKey, setApiKey] = useState(settings.apiKeys.anthropic || '');

  const handleSave = () => {
    setSettings({
      apiKeys: {
        ...settings.apiKeys,
        anthropic: apiKey,
      },
    });
    addToast({ type: 'success', message: 'Settings saved successfully' });
  };

  return (
    <div className="max-w-2xl mx-auto space-y-6">
      <h1 className="text-2xl font-semibold">Settings</h1>

      {/* Appearance */}
      <div className="card">
        <div className="card-header">
          <h2 className="font-medium">Appearance</h2>
        </div>
        <div className="card-body space-y-4">
          <div>
            <label className="label">Theme</label>
            <div className="flex gap-2">
              {(['dark', 'light', 'system'] as const).map((theme) => (
                <button
                  key={theme}
                  onClick={() => setSettings({ theme })}
                  className={`btn ${
                    settings.theme === theme ? 'btn-primary' : 'btn-secondary'
                  }`}
                >
                  {theme.charAt(0).toUpperCase() + theme.slice(1)}
                </button>
              ))}
            </div>
          </div>

          <div>
            <label className="label">Language</label>
            <div className="flex gap-2">
              <button
                onClick={() => setSettings({ language: 'en' })}
                className={`btn ${
                  settings.language === 'en' ? 'btn-primary' : 'btn-secondary'
                }`}
              >
                English
              </button>
              <button
                onClick={() => setSettings({ language: 'ko' })}
                className={`btn ${
                  settings.language === 'ko' ? 'btn-primary' : 'btn-secondary'
                }`}
              >
                한국어
              </button>
            </div>
          </div>
        </div>
      </div>

      {/* API Keys */}
      <div className="card">
        <div className="card-header">
          <h2 className="font-medium">API Configuration</h2>
        </div>
        <div className="card-body space-y-4">
          <div>
            <label className="label">Anthropic API Key (for AI Assistant)</label>
            <div className="flex gap-2">
              <div className="relative flex-1">
                <input
                  type={showApiKey ? 'text' : 'password'}
                  value={apiKey}
                  onChange={(e) => setApiKey(e.target.value)}
                  className="input pr-10"
                  placeholder="sk-ant-..."
                />
                <button
                  onClick={() => setShowApiKey(!showApiKey)}
                  className="absolute right-2 top-1/2 -translate-y-1/2 p-1 text-dark-400 hover:text-dark-100"
                >
                  {showApiKey ? <EyeOff size={16} /> : <Eye size={16} />}
                </button>
              </div>
              <button onClick={handleSave} className="btn btn-primary">
                <Save size={16} />
                Save
              </button>
            </div>
            <p className="mt-1 text-xs text-dark-500">
              Required for the AI Assistant feature. Get your key from{' '}
              <a
                href="https://console.anthropic.com"
                target="_blank"
                rel="noopener noreferrer"
                className="text-primary-400 hover:underline"
              >
                console.anthropic.com
              </a>
            </p>
          </div>
        </div>
      </div>

      {/* Visualization */}
      <div className="card">
        <div className="card-header">
          <h2 className="font-medium">Visualization</h2>
        </div>
        <div className="card-body space-y-4">
          <div>
            <label className="label">Default View Style</label>
            <div className="flex gap-2">
              <button
                onClick={() =>
                  setSettings({
                    visualization: { ...settings.visualization, defaultStyle: '2d' },
                  })
                }
                className={`btn ${
                  settings.visualization.defaultStyle === '2d'
                    ? 'btn-primary'
                    : 'btn-secondary'
                }`}
              >
                2D
              </button>
              <button
                onClick={() =>
                  setSettings({
                    visualization: { ...settings.visualization, defaultStyle: '3d' },
                  })
                }
                className={`btn ${
                  settings.visualization.defaultStyle === '3d'
                    ? 'btn-primary'
                    : 'btn-secondary'
                }`}
              >
                3D
              </button>
            </div>
          </div>

          <div className="flex items-center justify-between">
            <div>
              <label className="label">Show Hydrogen Atoms</label>
              <p className="text-xs text-dark-500">Display explicit hydrogens in 3D view</p>
            </div>
            <button
              onClick={() =>
                setSettings({
                  visualization: {
                    ...settings.visualization,
                    showHydrogens: !settings.visualization.showHydrogens,
                  },
                })
              }
              className={`w-12 h-6 rounded-full transition-colors ${
                settings.visualization.showHydrogens
                  ? 'bg-primary-600'
                  : 'bg-dark-600'
              }`}
            >
              <div
                className={`w-5 h-5 rounded-full bg-white shadow transform transition-transform ${
                  settings.visualization.showHydrogens
                    ? 'translate-x-6'
                    : 'translate-x-0.5'
                }`}
              />
            </button>
          </div>
        </div>
      </div>

      {/* Predictions */}
      <div className="card">
        <div className="card-header">
          <h2 className="font-medium">Prediction Settings</h2>
        </div>
        <div className="card-body space-y-4">
          <div className="flex items-center justify-between">
            <div>
              <label className="label">Auto-predict on Input</label>
              <p className="text-xs text-dark-500">
                Automatically run predictions when a molecule is loaded
              </p>
            </div>
            <button
              onClick={() =>
                setSettings({
                  predictions: {
                    ...settings.predictions,
                    autoPredict: !settings.predictions.autoPredict,
                  },
                })
              }
              className={`w-12 h-6 rounded-full transition-colors ${
                settings.predictions.autoPredict ? 'bg-primary-600' : 'bg-dark-600'
              }`}
            >
              <div
                className={`w-5 h-5 rounded-full bg-white shadow transform transition-transform ${
                  settings.predictions.autoPredict
                    ? 'translate-x-6'
                    : 'translate-x-0.5'
                }`}
              />
            </button>
          </div>

          <div>
            <label className="label">Default Predictions</label>
            <div className="flex flex-wrap gap-2 mt-2">
              {['properties', 'druglikeness', 'admet', 'targets'].map((pred) => (
                <button
                  key={pred}
                  onClick={() => {
                    const current = settings.predictions.defaultPredictions;
                    const updated = current.includes(pred)
                      ? current.filter((p) => p !== pred)
                      : [...current, pred];
                    setSettings({
                      predictions: { ...settings.predictions, defaultPredictions: updated },
                    });
                  }}
                  className={`px-3 py-1 text-sm rounded-full transition-colors ${
                    settings.predictions.defaultPredictions.includes(pred)
                      ? 'bg-primary-600 text-white'
                      : 'bg-dark-700 text-dark-300 hover:bg-dark-600'
                  }`}
                >
                  {pred.charAt(0).toUpperCase() + pred.slice(1)}
                </button>
              ))}
            </div>
          </div>
        </div>
      </div>

      {/* Data Management */}
      <div className="card">
        <div className="card-header">
          <h2 className="font-medium">Data Management</h2>
        </div>
        <div className="card-body space-y-4">
          <div className="flex items-center justify-between">
            <div>
              <label className="label">Clear Local Cache</label>
              <p className="text-xs text-dark-500">
                Remove cached predictions and temporary files
              </p>
            </div>
            <button
              onClick={() => {
                localStorage.removeItem('moltbot-storage');
                addToast({ type: 'info', message: 'Cache cleared. Reload to apply.' });
              }}
              className="btn btn-secondary"
            >
              <RefreshCw size={16} />
              Clear
            </button>
          </div>
        </div>
      </div>
    </div>
  );
};
