import React, { useEffect, useState } from 'react';
import { useAppStore } from '../../store/appStore';
import { checkBackendHealth } from '../../services/api';
import { Wifi, WifiOff, Cpu, HardDrive, Loader2 } from 'lucide-react';
import { clsx } from 'clsx';

export const StatusBar: React.FC = () => {
  const { backendStatus, setBackendStatus, jobs, isLoading } = useAppStore();
  const [memoryUsage, setMemoryUsage] = useState<number | null>(null);

  useEffect(() => {
    // Check backend health
    const checkHealth = async () => {
      const healthy = await checkBackendHealth();
      setBackendStatus(healthy ? 'connected' : 'error');
    };

    checkHealth();
    const interval = setInterval(checkHealth, 30000); // Check every 30 seconds

    return () => clearInterval(interval);
  }, [setBackendStatus]);

  useEffect(() => {
    // Monitor memory usage (if available)
    if ('memory' in performance) {
      const updateMemory = () => {
        const memory = (performance as unknown as { memory: { usedJSHeapSize: number } }).memory;
        setMemoryUsage(Math.round(memory.usedJSHeapSize / 1024 / 1024));
      };

      updateMemory();
      const interval = setInterval(updateMemory, 5000);
      return () => clearInterval(interval);
    }
  }, []);

  const activeJobs = jobs.filter((j) => j.status === 'running' || j.status === 'queued');

  return (
    <footer className="h-6 bg-dark-900 border-t border-dark-700 flex items-center justify-between px-4 text-xs text-dark-400">
      {/* Left side */}
      <div className="flex items-center gap-4">
        {/* Backend Status */}
        <div className="flex items-center gap-1.5">
          {backendStatus === 'connected' ? (
            <>
              <Wifi size={12} className="text-green-500" />
              <span>Backend Connected</span>
            </>
          ) : backendStatus === 'connecting' ? (
            <>
              <Loader2 size={12} className="animate-spin text-yellow-500" />
              <span>Connecting...</span>
            </>
          ) : (
            <>
              <WifiOff size={12} className="text-red-500" />
              <span>Backend Offline</span>
            </>
          )}
        </div>

        {/* Active Jobs */}
        {activeJobs.length > 0 && (
          <div className="flex items-center gap-1.5">
            <Loader2 size={12} className="animate-spin text-primary-500" />
            <span>{activeJobs.length} job(s) running</span>
          </div>
        )}

        {/* Loading Indicator */}
        {isLoading && (
          <div className="flex items-center gap-1.5">
            <Loader2 size={12} className="animate-spin" />
            <span>Processing...</span>
          </div>
        )}
      </div>

      {/* Right side */}
      <div className="flex items-center gap-4">
        {/* Memory Usage */}
        {memoryUsage !== null && (
          <div className="flex items-center gap-1.5">
            <HardDrive size={12} />
            <span>{memoryUsage} MB</span>
          </div>
        )}

        {/* GPU Status (placeholder) */}
        <div className="flex items-center gap-1.5">
          <Cpu size={12} className="text-primary-400" />
          <span>GPU Ready</span>
        </div>

        {/* Version */}
        <span className="text-dark-500">v1.0.0</span>
      </div>
    </footer>
  );
};
