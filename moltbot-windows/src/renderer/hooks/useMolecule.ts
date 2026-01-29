import { useState, useCallback } from 'react';
import { useQuery, useMutation, useQueryClient } from '@tanstack/react-query';
import { useAppStore } from '../store/appStore';
import {
  predictProperties,
  predictADMET,
  predictDrugLikeness,
  predictDTI,
  getMolecule2DImage,
  getMolecule3DStructure,
} from '../services/api';
import type { Molecule, PhysicochemicalProperties, ADMETResults, DrugLikenessScores, TargetPrediction } from '@shared/types';
import { v4 as uuidv4 } from 'uuid';

export function useMolecule(smiles?: string) {
  const queryClient = useQueryClient();
  const {
    currentMolecule,
    setCurrentMolecule,
    addMolecule,
    updateMolecule,
    addToast,
    settings,
  } = useAppStore();

  const [isAnalyzing, setIsAnalyzing] = useState(false);

  // Fetch properties
  const propertiesQuery = useQuery({
    queryKey: ['properties', smiles],
    queryFn: async () => {
      if (!smiles) return null;
      const response = await predictProperties(smiles);
      if (response.success && response.data) {
        return response.data;
      }
      throw new Error(response.error || 'Failed to predict properties');
    },
    enabled: !!smiles && settings.predictions.autoPredict,
    staleTime: 1000 * 60 * 30, // 30 minutes
  });

  // Fetch ADMET
  const admetQuery = useQuery({
    queryKey: ['admet', smiles],
    queryFn: async () => {
      if (!smiles) return null;
      const response = await predictADMET(smiles);
      if (response.success && response.data) {
        return response.data;
      }
      throw new Error(response.error || 'Failed to predict ADMET');
    },
    enabled: !!smiles && settings.predictions.defaultPredictions.includes('admet'),
    staleTime: 1000 * 60 * 30,
  });

  // Fetch drug-likeness
  const drugLikenessQuery = useQuery({
    queryKey: ['druglikeness', smiles],
    queryFn: async () => {
      if (!smiles) return null;
      const response = await predictDrugLikeness(smiles);
      if (response.success && response.data) {
        return response.data;
      }
      throw new Error(response.error || 'Failed to predict drug-likeness');
    },
    enabled: !!smiles && settings.predictions.defaultPredictions.includes('druglikeness'),
    staleTime: 1000 * 60 * 30,
  });

  // Fetch targets
  const targetsQuery = useQuery({
    queryKey: ['targets', smiles],
    queryFn: async () => {
      if (!smiles) return null;
      const response = await predictDTI(smiles);
      if (response.success && response.data) {
        return response.data;
      }
      throw new Error(response.error || 'Failed to predict targets');
    },
    enabled: !!smiles && settings.predictions.defaultPredictions.includes('targets'),
    staleTime: 1000 * 60 * 30,
  });

  // Fetch 2D image
  const imageQuery = useQuery({
    queryKey: ['image2d', smiles],
    queryFn: async () => {
      if (!smiles) return null;
      return getMolecule2DImage(smiles);
    },
    enabled: !!smiles,
    staleTime: 1000 * 60 * 60, // 1 hour
  });

  // Fetch 3D structure
  const structure3DQuery = useQuery({
    queryKey: ['structure3d', smiles],
    queryFn: async () => {
      if (!smiles) return null;
      const response = await getMolecule3DStructure(smiles);
      if (response.success && response.data) {
        return response.data;
      }
      throw new Error(response.error || 'Failed to generate 3D structure');
    },
    enabled: !!smiles && settings.visualization.defaultStyle === '3d',
    staleTime: 1000 * 60 * 60,
  });

  // Load molecule from SMILES
  const loadMolecule = useCallback(
    async (smilesInput: string, name?: string) => {
      setIsAnalyzing(true);
      try {
        const id = uuidv4();
        const newMolecule: Molecule = {
          id,
          smiles: smilesInput,
          name,
          created_at: new Date().toISOString(),
        };

        setCurrentMolecule(newMolecule);
        addMolecule(newMolecule);

        // Invalidate queries to trigger refetch
        queryClient.invalidateQueries({ queryKey: ['properties', smilesInput] });
        queryClient.invalidateQueries({ queryKey: ['druglikeness', smilesInput] });

        addToast({ type: 'success', message: 'Molecule loaded successfully' });
        return newMolecule;
      } catch (error) {
        addToast({ type: 'error', message: 'Failed to load molecule' });
        throw error;
      } finally {
        setIsAnalyzing(false);
      }
    },
    [setCurrentMolecule, addMolecule, queryClient, addToast]
  );

  // Run full analysis
  const runFullAnalysis = useCallback(async () => {
    if (!currentMolecule?.smiles) return;

    setIsAnalyzing(true);
    try {
      // Fetch all predictions in parallel
      const [propertiesRes, admetRes, drugLikenessRes, targetsRes] = await Promise.allSettled([
        predictProperties(currentMolecule.smiles),
        predictADMET(currentMolecule.smiles),
        predictDrugLikeness(currentMolecule.smiles),
        predictDTI(currentMolecule.smiles),
      ]);

      const updates: Partial<Molecule> = {};

      if (propertiesRes.status === 'fulfilled' && propertiesRes.value.success) {
        updates.properties = propertiesRes.value.data;
      }

      if (admetRes.status === 'fulfilled' && admetRes.value.success) {
        updates.admet = admetRes.value.data;
      }

      if (drugLikenessRes.status === 'fulfilled' && drugLikenessRes.value.success) {
        updates.drugLikeness = drugLikenessRes.value.data;
      }

      if (targetsRes.status === 'fulfilled' && targetsRes.value.success) {
        updates.targets = targetsRes.value.data;
      }

      updateMolecule(currentMolecule.id, updates);
      addToast({ type: 'success', message: 'Full analysis completed' });
    } catch (error) {
      addToast({ type: 'error', message: 'Some predictions failed' });
    } finally {
      setIsAnalyzing(false);
    }
  }, [currentMolecule, updateMolecule, addToast]);

  return {
    molecule: currentMolecule,
    properties: propertiesQuery.data,
    admet: admetQuery.data,
    drugLikeness: drugLikenessQuery.data,
    targets: targetsQuery.data,
    image2d: imageQuery.data,
    structure3d: structure3DQuery.data,
    isLoading:
      propertiesQuery.isLoading ||
      admetQuery.isLoading ||
      drugLikenessQuery.isLoading ||
      targetsQuery.isLoading,
    isAnalyzing,
    loadMolecule,
    runFullAnalysis,
    errors: {
      properties: propertiesQuery.error,
      admet: admetQuery.error,
      drugLikeness: drugLikenessQuery.error,
      targets: targetsQuery.error,
    },
  };
}

export function useMoleculeList() {
  const { molecules, removeMolecule, setCurrentMolecule } = useAppStore();

  const selectMolecule = useCallback(
    (id: string) => {
      const molecule = molecules.find((m) => m.id === id);
      if (molecule) {
        setCurrentMolecule(molecule);
      }
    },
    [molecules, setCurrentMolecule]
  );

  const deleteMolecule = useCallback(
    (id: string) => {
      removeMolecule(id);
    },
    [removeMolecule]
  );

  return {
    molecules,
    selectMolecule,
    deleteMolecule,
  };
}
