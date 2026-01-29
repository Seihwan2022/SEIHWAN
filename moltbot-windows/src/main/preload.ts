import { contextBridge, ipcRenderer } from 'electron';

contextBridge.exposeInMainWorld('electronAPI', {
  // App info
  getAppVersion: () => ipcRenderer.invoke('get-app-version'),

  // External links
  openExternalLink: (url: string) => ipcRenderer.invoke('open-external-link', url),

  // File dialogs
  showSaveDialog: (options: Electron.SaveDialogOptions) =>
    ipcRenderer.invoke('show-save-dialog', options),
  showOpenDialog: (options: Electron.OpenDialogOptions) =>
    ipcRenderer.invoke('show-open-dialog', options),

  // Settings
  getSetting: (key: string) => ipcRenderer.invoke('get-setting', key),
  setSetting: (key: string, value: unknown) => ipcRenderer.invoke('set-setting', key, value),

  // Database operations
  queryDatabase: (query: string, params?: unknown[]) =>
    ipcRenderer.invoke('db-query', query, params),
  runDatabase: (query: string, params?: unknown[]) =>
    ipcRenderer.invoke('db-run', query, params),

  // Event listeners
  onBackendReady: (callback: () => void) => {
    ipcRenderer.on('backend-ready', callback);
    return () => ipcRenderer.removeListener('backend-ready', callback);
  },
  onUpdateAvailable: (callback: (info: unknown) => void) => {
    ipcRenderer.on('update-available', (_, info) => callback(info));
    return () => ipcRenderer.removeListener('update-available', () => {});
  },
});

export type ElectronAPI = {
  getAppVersion: () => Promise<string>;
  openExternalLink: (url: string) => Promise<void>;
  showSaveDialog: (options: Electron.SaveDialogOptions) => Promise<Electron.SaveDialogReturnValue>;
  showOpenDialog: (options: Electron.OpenDialogOptions) => Promise<Electron.OpenDialogReturnValue>;
  getSetting: (key: string) => Promise<unknown>;
  setSetting: (key: string, value: unknown) => Promise<void>;
  queryDatabase: (query: string, params?: unknown[]) => Promise<unknown[]>;
  runDatabase: (query: string, params?: unknown[]) => Promise<void>;
  onBackendReady: (callback: () => void) => () => void;
  onUpdateAvailable: (callback: (info: unknown) => void) => () => void;
};
