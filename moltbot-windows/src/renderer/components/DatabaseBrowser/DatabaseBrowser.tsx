import React, { useState } from 'react';
import { useAppStore } from '../../store/appStore';
import { searchPubChem, searchChEMBL, similaritySearch } from '../../services/api';
import {
  Database,
  Search,
  Loader2,
  ExternalLink,
  Plus,
  Filter,
  Download,
  ChevronDown,
} from 'lucide-react';
import { clsx } from 'clsx';
import type { SearchResult } from '@shared/types';
import { v4 as uuidv4 } from 'uuid';

type DatabaseSource = 'local' | 'pubchem' | 'chembl' | 'similarity';
type SearchType = 'name' | 'smiles' | 'similarity';

export const DatabaseBrowser: React.FC = () => {
  const { molecules, addMolecule, setCurrentMolecule, currentMolecule, addToast } = useAppStore();

  const [activeTab, setActiveTab] = useState<DatabaseSource>('local');
  const [searchQuery, setSearchQuery] = useState('');
  const [searchType, setSearchType] = useState<SearchType>('name');
  const [isSearching, setIsSearching] = useState(false);
  const [searchResults, setSearchResults] = useState<SearchResult[]>([]);
  const [similarityThreshold, setSimilarityThreshold] = useState(0.7);

  const handleSearch = async () => {
    if (!searchQuery.trim()) return;

    setIsSearching(true);
    setSearchResults([]);

    try {
      let response;

      if (activeTab === 'pubchem') {
        response = await searchPubChem(searchQuery, searchType);
      } else if (activeTab === 'chembl') {
        response = await searchChEMBL(searchQuery, searchType);
      } else if (activeTab === 'similarity') {
        if (!currentMolecule?.smiles) {
          addToast({ type: 'error', message: 'Load a molecule first for similarity search' });
          setIsSearching(false);
          return;
        }
        response = await similaritySearch(
          currentMolecule.smiles,
          similarityThreshold,
          50,
          ['pubchem', 'chembl']
        );
      }

      if (response?.success && response.data) {
        setSearchResults(response.data);
        if (response.data.length === 0) {
          addToast({ type: 'info', message: 'No results found' });
        }
      } else {
        addToast({ type: 'error', message: response?.error || 'Search failed' });
      }
    } catch (error) {
      addToast({ type: 'error', message: 'Search failed' });
    } finally {
      setIsSearching(false);
    }
  };

  const handleAddToLibrary = (result: SearchResult) => {
    const molecule = {
      id: uuidv4(),
      smiles: result.smiles,
      name: result.name,
      properties: result.properties,
      created_at: new Date().toISOString(),
    };
    addMolecule(molecule);
    addToast({ type: 'success', message: `${result.name} added to library` });
  };

  const handleLoadMolecule = (result: SearchResult) => {
    const molecule = {
      id: uuidv4(),
      smiles: result.smiles,
      name: result.name,
      properties: result.properties,
      created_at: new Date().toISOString(),
    };
    setCurrentMolecule(molecule);
    addMolecule(molecule);
  };

  const tabs: Array<{ id: DatabaseSource; label: string; icon: React.ElementType }> = [
    { id: 'local', label: 'Local Library', icon: Database },
    { id: 'pubchem', label: 'PubChem', icon: Search },
    { id: 'chembl', label: 'ChEMBL', icon: Search },
    { id: 'similarity', label: 'Similarity', icon: Filter },
  ];

  return (
    <div className="space-y-4">
      {/* Header */}
      <div className="flex items-center justify-between">
        <div>
          <h1 className="text-xl font-semibold">Database Browser</h1>
          <p className="text-sm text-dark-400 mt-1">
            Search and manage your molecular library
          </p>
        </div>
        <button className="btn btn-secondary">
          <Download size={16} />
          Export Library
        </button>
      </div>

      {/* Tabs */}
      <div className="flex gap-1 p-1 bg-dark-800 rounded-lg w-fit">
        {tabs.map((tab) => (
          <button
            key={tab.id}
            onClick={() => {
              setActiveTab(tab.id);
              setSearchResults([]);
            }}
            className={clsx(
              'px-4 py-2 text-sm rounded-md transition-colors flex items-center gap-2',
              activeTab === tab.id
                ? 'bg-dark-700 text-white'
                : 'text-dark-400 hover:text-white hover:bg-dark-700'
            )}
          >
            <tab.icon size={16} />
            {tab.label}
          </button>
        ))}
      </div>

      {/* Search Bar */}
      {activeTab !== 'local' && (
        <div className="card">
          <div className="card-body">
            <div className="flex gap-2">
              {activeTab !== 'similarity' && (
                <select
                  value={searchType}
                  onChange={(e) => setSearchType(e.target.value as SearchType)}
                  className="input w-auto"
                >
                  <option value="name">Name</option>
                  <option value="smiles">SMILES</option>
                </select>
              )}

              {activeTab === 'similarity' && (
                <div className="flex items-center gap-2">
                  <span className="text-sm text-dark-400">Threshold:</span>
                  <select
                    value={similarityThreshold}
                    onChange={(e) => setSimilarityThreshold(parseFloat(e.target.value))}
                    className="input w-auto"
                  >
                    <option value={0.5}>50%</option>
                    <option value={0.6}>60%</option>
                    <option value={0.7}>70%</option>
                    <option value={0.8}>80%</option>
                    <option value={0.9}>90%</option>
                  </select>
                </div>
              )}

              <div className="flex-1 relative">
                <Search
                  size={16}
                  className="absolute left-3 top-1/2 -translate-y-1/2 text-dark-500"
                />
                <input
                  type="text"
                  value={searchQuery}
                  onChange={(e) => setSearchQuery(e.target.value)}
                  onKeyDown={(e) => e.key === 'Enter' && handleSearch()}
                  placeholder={
                    activeTab === 'similarity'
                      ? `Search for molecules similar to ${currentMolecule?.name || 'current molecule'}...`
                      : 'Search compounds...'
                  }
                  className="input pl-9"
                  disabled={activeTab === 'similarity' && !currentMolecule}
                />
              </div>

              <button
                onClick={handleSearch}
                disabled={
                  isSearching ||
                  !searchQuery.trim() ||
                  (activeTab === 'similarity' && !currentMolecule)
                }
                className="btn btn-primary"
              >
                {isSearching ? (
                  <Loader2 size={16} className="animate-spin" />
                ) : (
                  <Search size={16} />
                )}
                Search
              </button>
            </div>
          </div>
        </div>
      )}

      {/* Local Library */}
      {activeTab === 'local' && (
        <div className="card">
          <div className="card-header flex items-center justify-between">
            <span className="font-medium">Your Compound Library</span>
            <span className="text-sm text-dark-500">{molecules.length} compounds</span>
          </div>
          <div className="card-body">
            {molecules.length === 0 ? (
              <div className="text-center py-8 text-dark-500">
                <Database size={32} className="mx-auto mb-2 opacity-50" />
                <p>Your library is empty</p>
                <p className="text-sm mt-1">Analyzed molecules will appear here</p>
              </div>
            ) : (
              <div className="space-y-2">
                {molecules.map((mol) => (
                  <div
                    key={mol.id}
                    className={clsx(
                      'p-3 rounded-lg border transition-colors cursor-pointer',
                      currentMolecule?.id === mol.id
                        ? 'bg-primary-600/10 border-primary-500/30'
                        : 'bg-dark-800 border-dark-700 hover:border-dark-600'
                    )}
                    onClick={() => setCurrentMolecule(mol)}
                  >
                    <div className="flex items-center justify-between">
                      <div>
                        <span className="font-medium">
                          {mol.name || mol.smiles.slice(0, 30) + '...'}
                        </span>
                        <p className="text-xs text-dark-500 font-mono mt-0.5">
                          {mol.smiles.slice(0, 50)}
                          {mol.smiles.length > 50 && '...'}
                        </p>
                      </div>
                      {mol.properties && (
                        <div className="text-right text-xs text-dark-400">
                          <div>MW: {mol.properties.mw.toFixed(1)}</div>
                          <div>LogP: {mol.properties.logP.toFixed(2)}</div>
                        </div>
                      )}
                    </div>
                  </div>
                ))}
              </div>
            )}
          </div>
        </div>
      )}

      {/* Search Results */}
      {activeTab !== 'local' && searchResults.length > 0 && (
        <div className="card">
          <div className="card-header flex items-center justify-between">
            <span className="font-medium">Search Results</span>
            <span className="text-sm text-dark-500">{searchResults.length} compounds</span>
          </div>
          <div className="card-body space-y-2">
            {searchResults.map((result, index) => (
              <SearchResultCard
                key={`${result.source}-${result.id}-${index}`}
                result={result}
                onAdd={() => handleAddToLibrary(result)}
                onLoad={() => handleLoadMolecule(result)}
              />
            ))}
          </div>
        </div>
      )}

      {/* Loading State */}
      {isSearching && (
        <div className="card p-8 text-center">
          <Loader2 size={32} className="mx-auto animate-spin text-primary-500 mb-4" />
          <p className="text-dark-400">Searching databases...</p>
        </div>
      )}
    </div>
  );
};

interface SearchResultCardProps {
  result: SearchResult;
  onAdd: () => void;
  onLoad: () => void;
}

const SearchResultCard: React.FC<SearchResultCardProps> = ({ result, onAdd, onLoad }) => {
  const [isExpanded, setIsExpanded] = useState(false);

  const sourceColors: Record<string, string> = {
    pubchem: 'bg-blue-500/20 text-blue-400',
    chembl: 'bg-green-500/20 text-green-400',
    drugbank: 'bg-purple-500/20 text-purple-400',
    local: 'bg-dark-600 text-dark-300',
  };

  const sourceLinks: Record<string, string> = {
    pubchem: `https://pubchem.ncbi.nlm.nih.gov/compound/${result.id}`,
    chembl: `https://www.ebi.ac.uk/chembl/compound_report_card/${result.id}`,
  };

  return (
    <div className="p-3 bg-dark-800 rounded-lg">
      <div className="flex items-start justify-between gap-4">
        <div className="flex-1 min-w-0">
          <div className="flex items-center gap-2 mb-1">
            <span className="font-medium truncate">{result.name}</span>
            <span className={clsx('text-xs px-2 py-0.5 rounded-full', sourceColors[result.source])}>
              {result.source.toUpperCase()}
            </span>
            {result.similarity !== undefined && (
              <span className="text-xs px-2 py-0.5 rounded-full bg-yellow-500/20 text-yellow-400">
                {(result.similarity * 100).toFixed(1)}% similar
              </span>
            )}
          </div>
          <p className="text-xs text-dark-500 font-mono truncate">{result.smiles}</p>

          {result.properties && isExpanded && (
            <div className="mt-2 pt-2 border-t border-dark-700 grid grid-cols-4 gap-2 text-xs">
              {result.properties.mw && (
                <div>
                  <span className="text-dark-500">MW:</span>{' '}
                  <span>{result.properties.mw.toFixed(1)}</span>
                </div>
              )}
              {result.properties.logP && (
                <div>
                  <span className="text-dark-500">LogP:</span>{' '}
                  <span>{result.properties.logP.toFixed(2)}</span>
                </div>
              )}
              {result.properties.tpsa && (
                <div>
                  <span className="text-dark-500">TPSA:</span>{' '}
                  <span>{result.properties.tpsa.toFixed(1)}</span>
                </div>
              )}
              {result.properties.hbd && (
                <div>
                  <span className="text-dark-500">HBD:</span> <span>{result.properties.hbd}</span>
                </div>
              )}
            </div>
          )}
        </div>

        <div className="flex items-center gap-1">
          {sourceLinks[result.source] && (
            <a
              href={sourceLinks[result.source]}
              target="_blank"
              rel="noopener noreferrer"
              className="btn btn-ghost btn-sm"
              title="View in database"
            >
              <ExternalLink size={14} />
            </a>
          )}
          <button
            onClick={onAdd}
            className="btn btn-ghost btn-sm"
            title="Add to library"
          >
            <Plus size={14} />
          </button>
          <button
            onClick={onLoad}
            className="btn btn-primary btn-sm"
          >
            Load
          </button>
          <button
            onClick={() => setIsExpanded(!isExpanded)}
            className="btn btn-ghost btn-sm"
          >
            <ChevronDown
              size={14}
              className={clsx('transition-transform', isExpanded && 'rotate-180')}
            />
          </button>
        </div>
      </div>
    </div>
  );
};
