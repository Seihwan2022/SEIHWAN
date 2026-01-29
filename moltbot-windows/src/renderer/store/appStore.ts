import { create } from 'zustand';
import { persist } from 'zustand/middleware';
import type { Molecule, Peptide, ChatSession, AppSettings, Job } from '@shared/types';
import { MODULE_IDS } from '@shared/constants';

interface AppState {
  // Navigation
  activeModule: string;
  setActiveModule: (module: string) => void;

  // Current molecule
  currentMolecule: Molecule | null;
  setCurrentMolecule: (molecule: Molecule | null) => void;

  // Molecule library
  molecules: Molecule[];
  addMolecule: (molecule: Molecule) => void;
  updateMolecule: (id: string, updates: Partial<Molecule>) => void;
  removeMolecule: (id: string) => void;

  // Current peptide
  currentPeptide: Peptide | null;
  setCurrentPeptide: (peptide: Peptide | null) => void;

  // Peptide library
  peptides: Peptide[];
  addPeptide: (peptide: Peptide) => void;
  removePeptide: (id: string) => void;

  // Chat sessions
  chatSessions: ChatSession[];
  currentChatSession: string | null;
  setCurrentChatSession: (sessionId: string | null) => void;
  addChatSession: (session: ChatSession) => void;
  updateChatSession: (id: string, updates: Partial<ChatSession>) => void;
  removeChatSession: (id: string) => void;

  // Jobs/Queue
  jobs: Job[];
  addJob: (job: Job) => void;
  updateJob: (id: string, updates: Partial<Job>) => void;
  removeJob: (id: string) => void;

  // Settings
  settings: AppSettings;
  setSettings: (settings: Partial<AppSettings>) => void;

  // UI State
  isLoading: boolean;
  setIsLoading: (loading: boolean) => void;
  backendStatus: 'connecting' | 'connected' | 'error';
  setBackendStatus: (status: 'connecting' | 'connected' | 'error') => void;

  // Toasts
  toasts: Array<{ id: string; type: 'success' | 'error' | 'info' | 'warning'; message: string }>;
  addToast: (toast: { type: 'success' | 'error' | 'info' | 'warning'; message: string }) => void;
  removeToast: (id: string) => void;
}

const defaultSettings: AppSettings = {
  theme: 'dark',
  language: 'en',
  apiKeys: {},
  visualization: {
    defaultStyle: '3d',
    showHydrogens: false,
    colorScheme: 'element',
  },
  predictions: {
    autoPredict: true,
    defaultPredictions: ['properties', 'druglikeness'],
  },
};

export const useAppStore = create<AppState>()(
  persist(
    (set, get) => ({
      // Navigation
      activeModule: MODULE_IDS.INPUT,
      setActiveModule: (module) => set({ activeModule: module }),

      // Current molecule
      currentMolecule: null,
      setCurrentMolecule: (molecule) => set({ currentMolecule: molecule }),

      // Molecule library
      molecules: [],
      addMolecule: (molecule) =>
        set((state) => ({
          molecules: [molecule, ...state.molecules.filter((m) => m.id !== molecule.id)],
        })),
      updateMolecule: (id, updates) =>
        set((state) => ({
          molecules: state.molecules.map((m) =>
            m.id === id ? { ...m, ...updates } : m
          ),
          currentMolecule:
            state.currentMolecule?.id === id
              ? { ...state.currentMolecule, ...updates }
              : state.currentMolecule,
        })),
      removeMolecule: (id) =>
        set((state) => ({
          molecules: state.molecules.filter((m) => m.id !== id),
          currentMolecule:
            state.currentMolecule?.id === id ? null : state.currentMolecule,
        })),

      // Current peptide
      currentPeptide: null,
      setCurrentPeptide: (peptide) => set({ currentPeptide: peptide }),

      // Peptide library
      peptides: [],
      addPeptide: (peptide) =>
        set((state) => ({
          peptides: [peptide, ...state.peptides.filter((p) => p.id !== peptide.id)],
        })),
      removePeptide: (id) =>
        set((state) => ({
          peptides: state.peptides.filter((p) => p.id !== id),
          currentPeptide:
            state.currentPeptide?.id === id ? null : state.currentPeptide,
        })),

      // Chat sessions
      chatSessions: [],
      currentChatSession: null,
      setCurrentChatSession: (sessionId) => set({ currentChatSession: sessionId }),
      addChatSession: (session) =>
        set((state) => ({ chatSessions: [session, ...state.chatSessions] })),
      updateChatSession: (id, updates) =>
        set((state) => ({
          chatSessions: state.chatSessions.map((s) =>
            s.id === id ? { ...s, ...updates } : s
          ),
        })),
      removeChatSession: (id) =>
        set((state) => ({
          chatSessions: state.chatSessions.filter((s) => s.id !== id),
          currentChatSession:
            state.currentChatSession === id ? null : state.currentChatSession,
        })),

      // Jobs
      jobs: [],
      addJob: (job) => set((state) => ({ jobs: [job, ...state.jobs] })),
      updateJob: (id, updates) =>
        set((state) => ({
          jobs: state.jobs.map((j) => (j.id === id ? { ...j, ...updates } : j)),
        })),
      removeJob: (id) =>
        set((state) => ({ jobs: state.jobs.filter((j) => j.id !== id) })),

      // Settings
      settings: defaultSettings,
      setSettings: (newSettings) =>
        set((state) => ({
          settings: { ...state.settings, ...newSettings },
        })),

      // UI State
      isLoading: false,
      setIsLoading: (loading) => set({ isLoading: loading }),
      backendStatus: 'connecting',
      setBackendStatus: (status) => set({ backendStatus: status }),

      // Toasts
      toasts: [],
      addToast: (toast) =>
        set((state) => ({
          toasts: [...state.toasts, { ...toast, id: crypto.randomUUID() }],
        })),
      removeToast: (id) =>
        set((state) => ({
          toasts: state.toasts.filter((t) => t.id !== id),
        })),
    }),
    {
      name: 'moltbot-storage',
      partialize: (state) => ({
        molecules: state.molecules.slice(0, 100), // Keep last 100 molecules
        peptides: state.peptides.slice(0, 100),
        chatSessions: state.chatSessions.slice(0, 20), // Keep last 20 chat sessions
        settings: state.settings,
      }),
    }
  )
);
