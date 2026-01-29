import React, { useEffect, useRef, useState } from 'react';
import { useAppStore } from '../../store/appStore';
import { useMolecule } from '../../hooks/useMolecule';
import { Box, Maximize2, RotateCcw, Eye, EyeOff, Download, Copy, Check } from 'lucide-react';
import { clsx } from 'clsx';

declare global {
  interface Window {
    $3Dmol: {
      createViewer: (element: HTMLElement, config?: object) => Viewer3D;
    };
  }
}

interface Viewer3D {
  addModel: (data: string, format: string) => Model3D;
  setStyle: (sel: object, style: object) => void;
  setBackgroundColor: (color: string) => void;
  zoomTo: () => void;
  render: () => void;
  clear: () => void;
  spin: (axis: string | boolean, speed?: number) => void;
  addSurface: (type: string, style: object, sel?: object) => void;
  removeSurface: (surface: unknown) => void;
  removeAllSurfaces: () => void;
}

interface Model3D {
  setStyle: (sel: object, style: object) => void;
}

export const MoleculeViewer: React.FC = () => {
  const viewerRef = useRef<HTMLDivElement>(null);
  const viewer3dRef = useRef<Viewer3D | null>(null);
  const { currentMolecule, settings } = useAppStore();
  const { structure3d, image2d } = useMolecule(currentMolecule?.smiles);

  const [viewMode, setViewMode] = useState<'2d' | '3d'>(settings.visualization.defaultStyle);
  const [showSurface, setShowSurface] = useState(false);
  const [isSpinning, setIsSpinning] = useState(false);
  const [copied, setCopied] = useState(false);

  // Initialize 3D viewer
  useEffect(() => {
    if (!viewerRef.current || viewMode !== '3d') return;

    if (!window.$3Dmol) {
      console.error('3Dmol.js not loaded');
      return;
    }

    viewer3dRef.current = window.$3Dmol.createViewer(viewerRef.current, {
      backgroundColor: '#000000',
      antialias: true,
    });

    return () => {
      if (viewer3dRef.current) {
        viewer3dRef.current.clear();
      }
    };
  }, [viewMode]);

  // Update 3D structure
  useEffect(() => {
    if (!viewer3dRef.current || viewMode !== '3d' || !structure3d?.mol_block) return;

    const viewer = viewer3dRef.current;
    viewer.clear();
    viewer.addModel(structure3d.mol_block, 'mol');
    viewer.setStyle({}, {
      stick: { colorscheme: 'Jmol', radius: 0.15 },
      sphere: { colorscheme: 'Jmol', scale: 0.25 },
    });
    viewer.setBackgroundColor('#000000');
    viewer.zoomTo();
    viewer.render();
  }, [structure3d, viewMode]);

  // Toggle surface
  useEffect(() => {
    if (!viewer3dRef.current || viewMode !== '3d') return;

    if (showSurface) {
      viewer3dRef.current.addSurface('VDW', {
        opacity: 0.7,
        colorscheme: 'whiteCarbon',
      });
    } else {
      viewer3dRef.current.removeAllSurfaces();
    }
    viewer3dRef.current.render();
  }, [showSurface, viewMode]);

  const handleReset = () => {
    if (viewer3dRef.current) {
      viewer3dRef.current.zoomTo();
      viewer3dRef.current.render();
    }
  };

  const toggleSpin = () => {
    if (viewer3dRef.current) {
      setIsSpinning(!isSpinning);
      viewer3dRef.current.spin(isSpinning ? false : 'y', 1);
    }
  };

  const copySmiles = async () => {
    if (currentMolecule?.smiles) {
      await navigator.clipboard.writeText(currentMolecule.smiles);
      setCopied(true);
      setTimeout(() => setCopied(false), 2000);
    }
  };

  if (!currentMolecule) {
    return (
      <div className="card h-full flex items-center justify-center text-dark-500">
        <div className="text-center">
          <Box size={48} className="mx-auto mb-4 opacity-50" />
          <p>No molecule loaded</p>
          <p className="text-sm mt-1">Enter a SMILES string above to visualize</p>
        </div>
      </div>
    );
  }

  return (
    <div className="card h-full flex flex-col">
      {/* Toolbar */}
      <div className="flex items-center justify-between p-2 border-b border-dark-700">
        <div className="flex items-center gap-2">
          {/* View Mode Toggle */}
          <div className="flex bg-dark-800 rounded-lg p-0.5">
            <button
              onClick={() => setViewMode('2d')}
              className={clsx(
                'px-3 py-1 text-sm rounded-md transition-colors',
                viewMode === '2d' ? 'bg-dark-700 text-white' : 'text-dark-400 hover:text-white'
              )}
            >
              2D
            </button>
            <button
              onClick={() => setViewMode('3d')}
              className={clsx(
                'px-3 py-1 text-sm rounded-md transition-colors',
                viewMode === '3d' ? 'bg-dark-700 text-white' : 'text-dark-400 hover:text-white'
              )}
            >
              3D
            </button>
          </div>

          {/* 3D Controls */}
          {viewMode === '3d' && (
            <>
              <button
                onClick={handleReset}
                className="btn btn-ghost btn-sm"
                title="Reset view"
              >
                <RotateCcw size={16} />
              </button>
              <button
                onClick={() => setShowSurface(!showSurface)}
                className={clsx('btn btn-sm', showSurface ? 'btn-primary' : 'btn-ghost')}
                title="Toggle surface"
              >
                {showSurface ? <Eye size={16} /> : <EyeOff size={16} />}
              </button>
              <button
                onClick={toggleSpin}
                className={clsx('btn btn-sm', isSpinning ? 'btn-primary' : 'btn-ghost')}
                title="Toggle spin"
              >
                <Box size={16} className={isSpinning ? 'animate-spin' : ''} />
              </button>
            </>
          )}
        </div>

        <div className="flex items-center gap-2">
          {/* SMILES display */}
          <div className="hidden md:flex items-center gap-2 px-3 py-1 bg-dark-800 rounded-lg max-w-md">
            <span className="font-mono text-xs text-dark-300 truncate">
              {currentMolecule.smiles}
            </span>
            <button
              onClick={copySmiles}
              className="flex-shrink-0 p-1 hover:bg-dark-700 rounded transition-colors"
              title="Copy SMILES"
            >
              {copied ? (
                <Check size={14} className="text-green-400" />
              ) : (
                <Copy size={14} className="text-dark-400" />
              )}
            </button>
          </div>

          <button className="btn btn-ghost btn-sm" title="Download">
            <Download size={16} />
          </button>
          <button className="btn btn-ghost btn-sm" title="Fullscreen">
            <Maximize2 size={16} />
          </button>
        </div>
      </div>

      {/* Viewer */}
      <div className="flex-1 relative bg-black">
        {viewMode === '2d' ? (
          <div className="absolute inset-0 flex items-center justify-center">
            {image2d ? (
              <img
                src={image2d}
                alt={currentMolecule.name || 'Molecule'}
                className="max-w-full max-h-full object-contain"
              />
            ) : (
              <div className="text-dark-500">Loading 2D structure...</div>
            )}
          </div>
        ) : (
          <div ref={viewerRef} className="absolute inset-0" />
        )}
      </div>

      {/* Molecule Info Footer */}
      <div className="p-2 border-t border-dark-700 bg-dark-900/50">
        <div className="flex items-center justify-between text-xs">
          <div className="flex items-center gap-4">
            {currentMolecule.name && (
              <span className="font-medium text-dark-200">{currentMolecule.name}</span>
            )}
            {currentMolecule.properties && (
              <>
                <span className="text-dark-500">
                  MW: <span className="text-dark-300">{currentMolecule.properties.mw.toFixed(2)}</span>
                </span>
                <span className="text-dark-500">
                  LogP: <span className="text-dark-300">{currentMolecule.properties.logP.toFixed(2)}</span>
                </span>
              </>
            )}
          </div>
          <span className="text-dark-500">
            {currentMolecule.smiles.length} chars
          </span>
        </div>
      </div>
    </div>
  );
};
