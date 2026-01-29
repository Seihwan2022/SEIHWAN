import { Menu, BrowserWindow, shell, app } from 'electron';

export function createMenu(mainWindow: BrowserWindow): Menu {
  const template: Electron.MenuItemConstructorOptions[] = [
    {
      label: 'File',
      submenu: [
        {
          label: 'New Analysis',
          accelerator: 'CmdOrCtrl+N',
          click: () => {
            mainWindow.webContents.send('menu-new-analysis');
          },
        },
        {
          label: 'Open File...',
          accelerator: 'CmdOrCtrl+O',
          click: () => {
            mainWindow.webContents.send('menu-open-file');
          },
        },
        { type: 'separator' },
        {
          label: 'Save Results',
          accelerator: 'CmdOrCtrl+S',
          click: () => {
            mainWindow.webContents.send('menu-save');
          },
        },
        {
          label: 'Export...',
          accelerator: 'CmdOrCtrl+Shift+E',
          click: () => {
            mainWindow.webContents.send('menu-export');
          },
        },
        { type: 'separator' },
        {
          label: 'Import Compounds...',
          click: () => {
            mainWindow.webContents.send('menu-import-compounds');
          },
        },
        { type: 'separator' },
        {
          label: 'Settings',
          accelerator: 'CmdOrCtrl+,',
          click: () => {
            mainWindow.webContents.send('menu-settings');
          },
        },
        { type: 'separator' },
        { role: 'quit' },
      ],
    },
    {
      label: 'Edit',
      submenu: [
        { role: 'undo' },
        { role: 'redo' },
        { type: 'separator' },
        { role: 'cut' },
        { role: 'copy' },
        { role: 'paste' },
        { role: 'delete' },
        { type: 'separator' },
        { role: 'selectAll' },
      ],
    },
    {
      label: 'View',
      submenu: [
        { role: 'reload' },
        { role: 'forceReload' },
        { role: 'toggleDevTools' },
        { type: 'separator' },
        { role: 'resetZoom' },
        { role: 'zoomIn' },
        { role: 'zoomOut' },
        { type: 'separator' },
        { role: 'togglefullscreen' },
        { type: 'separator' },
        {
          label: 'Toggle Dark Mode',
          accelerator: 'CmdOrCtrl+Shift+D',
          click: () => {
            mainWindow.webContents.send('menu-toggle-theme');
          },
        },
      ],
    },
    {
      label: 'Tools',
      submenu: [
        {
          label: 'SMILES Converter',
          click: () => {
            mainWindow.webContents.send('menu-tool', 'smiles-converter');
          },
        },
        {
          label: 'Batch Processing',
          click: () => {
            mainWindow.webContents.send('menu-tool', 'batch-processing');
          },
        },
        {
          label: 'Structure Comparison',
          click: () => {
            mainWindow.webContents.send('menu-tool', 'structure-comparison');
          },
        },
        { type: 'separator' },
        {
          label: 'Clear Cache',
          click: () => {
            mainWindow.webContents.send('menu-clear-cache');
          },
        },
      ],
    },
    {
      label: 'Database',
      submenu: [
        {
          label: 'Browse Local Library',
          click: () => {
            mainWindow.webContents.send('menu-database', 'local');
          },
        },
        { type: 'separator' },
        {
          label: 'Search PubChem',
          click: () => {
            mainWindow.webContents.send('menu-database', 'pubchem');
          },
        },
        {
          label: 'Search ChEMBL',
          click: () => {
            mainWindow.webContents.send('menu-database', 'chembl');
          },
        },
        {
          label: 'Search DrugBank',
          click: () => {
            mainWindow.webContents.send('menu-database', 'drugbank');
          },
        },
        { type: 'separator' },
        {
          label: 'Import from RCSB PDB',
          click: () => {
            mainWindow.webContents.send('menu-database', 'pdb');
          },
        },
      ],
    },
    {
      label: 'Help',
      submenu: [
        {
          label: 'Documentation',
          click: async () => {
            await shell.openExternal('https://github.com/thorl-platform/moltbot/wiki');
          },
        },
        {
          label: 'Report Issue',
          click: async () => {
            await shell.openExternal('https://github.com/thorl-platform/moltbot/issues');
          },
        },
        { type: 'separator' },
        {
          label: 'About MolTBot',
          click: () => {
            mainWindow.webContents.send('menu-about');
          },
        },
      ],
    },
  ];

  return Menu.buildFromTemplate(template);
}
