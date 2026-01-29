import React, { useEffect } from 'react';
import { useAppStore } from './store/appStore';
import { SideNav } from './components/SideNav/SideNav';
import { Header } from './components/common/Header';
import { StatusBar } from './components/common/StatusBar';
import { MoleculeInput } from './components/MoleculeViewer/MoleculeInput';
import { MoleculeViewer } from './components/MoleculeViewer/MoleculeViewer';
import { PropertyPanel } from './components/PropertyPanel/PropertyPanel';
import { ADMETPanel } from './components/PropertyPanel/ADMETPanel';
import { TargetPanel } from './components/PropertyPanel/TargetPanel';
import { PeptidePanel } from './components/PropertyPanel/PeptidePanel';
import { ChatInterface } from './components/ChatInterface/ChatInterface';
import { DatabaseBrowser } from './components/DatabaseBrowser/DatabaseBrowser';
import { SettingsPanel } from './components/common/SettingsPanel';
import { ToastContainer } from './components/common/Toast';
import { MODULE_IDS } from '@shared/constants';

const App: React.FC = () => {
  const { activeModule, settings, setSettings } = useAppStore();

  useEffect(() => {
    // Apply theme
    const root = document.documentElement;
    if (settings.theme === 'dark') {
      root.classList.remove('light');
    } else if (settings.theme === 'light') {
      root.classList.add('light');
    } else {
      // System preference
      const prefersDark = window.matchMedia('(prefers-color-scheme: dark)').matches;
      root.classList.toggle('light', !prefersDark);
    }
  }, [settings.theme]);

  const renderMainContent = () => {
    switch (activeModule) {
      case MODULE_IDS.INPUT:
        return (
          <div className="flex flex-col h-full gap-4">
            <MoleculeInput />
            <div className="flex-1 min-h-0">
              <MoleculeViewer />
            </div>
          </div>
        );
      case MODULE_IDS.PROPERTIES:
        return <PropertyPanel />;
      case MODULE_IDS.ADMET:
        return <ADMETPanel />;
      case MODULE_IDS.DTI:
        return <TargetPanel />;
      case MODULE_IDS.PEPTIDE:
        return <PeptidePanel />;
      case MODULE_IDS.CHAT:
        return <ChatInterface />;
      case MODULE_IDS.DATABASE:
        return <DatabaseBrowser />;
      case MODULE_IDS.SETTINGS:
        return <SettingsPanel />;
      default:
        return (
          <div className="flex flex-col h-full gap-4">
            <MoleculeInput />
            <div className="flex-1 min-h-0">
              <MoleculeViewer />
            </div>
          </div>
        );
    }
  };

  return (
    <div className="flex flex-col h-screen">
      <Header />
      <div className="flex flex-1 min-h-0">
        <SideNav />
        <main className="flex-1 p-4 overflow-auto">
          {renderMainContent()}
        </main>
      </div>
      <StatusBar />
      <ToastContainer />
    </div>
  );
};

export default App;
