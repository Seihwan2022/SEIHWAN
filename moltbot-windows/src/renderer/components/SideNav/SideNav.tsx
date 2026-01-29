import React from 'react';
import { useAppStore } from '../../store/appStore';
import { MODULE_IDS } from '@shared/constants';
import {
  Beaker,
  BarChart3,
  Activity,
  Target,
  Dna,
  MessageSquare,
  Database,
  Settings,
  ChevronLeft,
  ChevronRight,
} from 'lucide-react';
import { clsx } from 'clsx';

interface NavItem {
  id: string;
  label: string;
  labelKo: string;
  icon: React.ElementType;
  shortcut?: string;
}

const navItems: NavItem[] = [
  { id: MODULE_IDS.INPUT, label: 'Molecule Input', labelKo: '분자 입력', icon: Beaker, shortcut: '1' },
  { id: MODULE_IDS.PROPERTIES, label: 'Properties', labelKo: '물성', icon: BarChart3, shortcut: '2' },
  { id: MODULE_IDS.ADMET, label: 'ADMET', labelKo: 'ADMET', icon: Activity, shortcut: '3' },
  { id: MODULE_IDS.DTI, label: 'Target Interaction', labelKo: '타겟 상호작용', icon: Target, shortcut: '4' },
  { id: MODULE_IDS.PEPTIDE, label: 'Peptide Analysis', labelKo: '펩타이드 분석', icon: Dna, shortcut: '5' },
  { id: MODULE_IDS.CHAT, label: 'AI Assistant', labelKo: 'AI 어시스턴트', icon: MessageSquare, shortcut: '6' },
  { id: MODULE_IDS.DATABASE, label: 'Database', labelKo: '데이터베이스', icon: Database, shortcut: '7' },
];

export const SideNav: React.FC = () => {
  const { activeModule, setActiveModule, settings, currentMolecule } = useAppStore();
  const [collapsed, setCollapsed] = React.useState(false);
  const isKorean = settings.language === 'ko';

  React.useEffect(() => {
    const handleKeyDown = (e: KeyboardEvent) => {
      if (e.ctrlKey && !e.shiftKey && !e.altKey) {
        const num = parseInt(e.key);
        if (num >= 1 && num <= 7) {
          e.preventDefault();
          setActiveModule(navItems[num - 1].id);
        }
      }
    };

    window.addEventListener('keydown', handleKeyDown);
    return () => window.removeEventListener('keydown', handleKeyDown);
  }, [setActiveModule]);

  return (
    <aside
      className={clsx(
        'flex flex-col bg-dark-900 border-r border-dark-700 transition-all duration-300',
        collapsed ? 'w-16' : 'w-56'
      )}
    >
      {/* Navigation Items */}
      <nav className="flex-1 py-4 space-y-1 overflow-y-auto">
        {navItems.map((item) => {
          const Icon = item.icon;
          const isActive = activeModule === item.id;
          const hasData =
            item.id === MODULE_IDS.INPUT ||
            (item.id !== MODULE_IDS.CHAT && item.id !== MODULE_IDS.DATABASE && currentMolecule);

          return (
            <button
              key={item.id}
              onClick={() => setActiveModule(item.id)}
              className={clsx(
                'sidebar-item w-full',
                isActive && 'active',
                !hasData && item.id !== MODULE_IDS.CHAT && item.id !== MODULE_IDS.DATABASE && 'opacity-50'
              )}
              title={collapsed ? (isKorean ? item.labelKo : item.label) : undefined}
            >
              <Icon
                size={20}
                className={clsx(
                  'flex-shrink-0',
                  isActive ? 'text-primary-400' : 'text-dark-400'
                )}
              />
              {!collapsed && (
                <>
                  <span className="flex-1 text-left text-sm">
                    {isKorean ? item.labelKo : item.label}
                  </span>
                  {item.shortcut && (
                    <kbd className="hidden sm:inline-block px-1.5 py-0.5 text-xs bg-dark-800 rounded text-dark-500">
                      ⌃{item.shortcut}
                    </kbd>
                  )}
                </>
              )}
            </button>
          );
        })}
      </nav>

      {/* Settings */}
      <div className="p-2 border-t border-dark-700">
        <button
          onClick={() => setActiveModule(MODULE_IDS.SETTINGS)}
          className={clsx(
            'sidebar-item w-full',
            activeModule === MODULE_IDS.SETTINGS && 'active'
          )}
        >
          <Settings size={20} className="flex-shrink-0" />
          {!collapsed && <span className="flex-1 text-left text-sm">{isKorean ? '설정' : 'Settings'}</span>}
        </button>
      </div>

      {/* Collapse Toggle */}
      <button
        onClick={() => setCollapsed(!collapsed)}
        className="p-2 border-t border-dark-700 text-dark-400 hover:text-dark-100 hover:bg-dark-800 transition-colors"
      >
        {collapsed ? <ChevronRight size={20} className="mx-auto" /> : <ChevronLeft size={20} className="mx-auto" />}
      </button>
    </aside>
  );
};
