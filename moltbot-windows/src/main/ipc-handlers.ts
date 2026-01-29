import { ipcMain } from 'electron';
import Store from 'electron-store';
import Database from 'better-sqlite3';
import * as path from 'path';
import * as fs from 'fs';
import { app } from 'electron';

let db: Database.Database | null = null;

function initDatabase(): Database.Database {
  const userDataPath = app.getPath('userData');
  const dbPath = path.join(userDataPath, 'moltbot.db');

  const database = new Database(dbPath);

  // Create tables
  database.exec(`
    CREATE TABLE IF NOT EXISTS molecules (
      id TEXT PRIMARY KEY,
      smiles TEXT NOT NULL,
      name TEXT,
      formula TEXT,
      mw REAL,
      logp REAL,
      tpsa REAL,
      hbd INTEGER,
      hba INTEGER,
      rotatable_bonds INTEGER,
      created_at TEXT DEFAULT CURRENT_TIMESTAMP,
      updated_at TEXT DEFAULT CURRENT_TIMESTAMP
    );

    CREATE TABLE IF NOT EXISTS predictions (
      id TEXT PRIMARY KEY,
      molecule_id TEXT NOT NULL,
      prediction_type TEXT NOT NULL,
      results TEXT NOT NULL,
      created_at TEXT DEFAULT CURRENT_TIMESTAMP,
      FOREIGN KEY (molecule_id) REFERENCES molecules(id)
    );

    CREATE TABLE IF NOT EXISTS peptides (
      id TEXT PRIMARY KEY,
      sequence TEXT NOT NULL,
      name TEXT,
      length INTEGER,
      mw REAL,
      pi REAL,
      charge REAL,
      cpp_probability REAL,
      structure_pdb TEXT,
      source TEXT,
      created_at TEXT DEFAULT CURRENT_TIMESTAMP
    );

    CREATE TABLE IF NOT EXISTS chat_history (
      id TEXT PRIMARY KEY,
      session_id TEXT NOT NULL,
      role TEXT NOT NULL,
      content TEXT NOT NULL,
      molecule_context TEXT,
      created_at TEXT DEFAULT CURRENT_TIMESTAMP
    );

    CREATE TABLE IF NOT EXISTS projects (
      id TEXT PRIMARY KEY,
      name TEXT NOT NULL,
      description TEXT,
      created_at TEXT DEFAULT CURRENT_TIMESTAMP,
      updated_at TEXT DEFAULT CURRENT_TIMESTAMP
    );

    CREATE TABLE IF NOT EXISTS project_molecules (
      project_id TEXT NOT NULL,
      molecule_id TEXT NOT NULL,
      PRIMARY KEY (project_id, molecule_id),
      FOREIGN KEY (project_id) REFERENCES projects(id),
      FOREIGN KEY (molecule_id) REFERENCES molecules(id)
    );

    CREATE INDEX IF NOT EXISTS idx_molecules_smiles ON molecules(smiles);
    CREATE INDEX IF NOT EXISTS idx_predictions_molecule ON predictions(molecule_id);
    CREATE INDEX IF NOT EXISTS idx_chat_session ON chat_history(session_id);
  `);

  return database;
}

export function setupIpcHandlers(store: Store): void {
  db = initDatabase();

  // Settings handlers
  ipcMain.handle('get-setting', (_, key: string) => {
    return store.get(key);
  });

  ipcMain.handle('set-setting', (_, key: string, value: unknown) => {
    store.set(key, value);
  });

  // Database query handler
  ipcMain.handle('db-query', (_, query: string, params?: unknown[]) => {
    if (!db) throw new Error('Database not initialized');
    const stmt = db.prepare(query);
    return params ? stmt.all(...params) : stmt.all();
  });

  // Database run handler
  ipcMain.handle('db-run', (_, query: string, params?: unknown[]) => {
    if (!db) throw new Error('Database not initialized');
    const stmt = db.prepare(query);
    return params ? stmt.run(...params) : stmt.run();
  });

  // File system handlers
  ipcMain.handle('read-file', async (_, filePath: string) => {
    return fs.readFileSync(filePath, 'utf-8');
  });

  ipcMain.handle('write-file', async (_, filePath: string, content: string) => {
    fs.writeFileSync(filePath, content, 'utf-8');
  });

  // Molecule CRUD operations
  ipcMain.handle('molecule-save', (_, molecule: {
    id: string;
    smiles: string;
    name?: string;
    formula?: string;
    mw?: number;
    logp?: number;
    tpsa?: number;
    hbd?: number;
    hba?: number;
    rotatable_bonds?: number;
  }) => {
    if (!db) throw new Error('Database not initialized');
    const stmt = db.prepare(`
      INSERT OR REPLACE INTO molecules
      (id, smiles, name, formula, mw, logp, tpsa, hbd, hba, rotatable_bonds, updated_at)
      VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, CURRENT_TIMESTAMP)
    `);
    return stmt.run(
      molecule.id,
      molecule.smiles,
      molecule.name || null,
      molecule.formula || null,
      molecule.mw || null,
      molecule.logp || null,
      molecule.tpsa || null,
      molecule.hbd || null,
      molecule.hba || null,
      molecule.rotatable_bonds || null
    );
  });

  ipcMain.handle('molecule-get', (_, id: string) => {
    if (!db) throw new Error('Database not initialized');
    const stmt = db.prepare('SELECT * FROM molecules WHERE id = ?');
    return stmt.get(id);
  });

  ipcMain.handle('molecule-list', (_, options?: { limit?: number; offset?: number; search?: string }) => {
    if (!db) throw new Error('Database not initialized');
    let query = 'SELECT * FROM molecules';
    const params: unknown[] = [];

    if (options?.search) {
      query += ' WHERE smiles LIKE ? OR name LIKE ?';
      params.push(`%${options.search}%`, `%${options.search}%`);
    }

    query += ' ORDER BY updated_at DESC';

    if (options?.limit) {
      query += ' LIMIT ?';
      params.push(options.limit);
    }

    if (options?.offset) {
      query += ' OFFSET ?';
      params.push(options.offset);
    }

    const stmt = db.prepare(query);
    return params.length > 0 ? stmt.all(...params) : stmt.all();
  });

  ipcMain.handle('molecule-delete', (_, id: string) => {
    if (!db) throw new Error('Database not initialized');
    const stmt = db.prepare('DELETE FROM molecules WHERE id = ?');
    return stmt.run(id);
  });

  // Prediction handlers
  ipcMain.handle('prediction-save', (_, prediction: {
    id: string;
    molecule_id: string;
    prediction_type: string;
    results: string;
  }) => {
    if (!db) throw new Error('Database not initialized');
    const stmt = db.prepare(`
      INSERT OR REPLACE INTO predictions (id, molecule_id, prediction_type, results)
      VALUES (?, ?, ?, ?)
    `);
    return stmt.run(
      prediction.id,
      prediction.molecule_id,
      prediction.prediction_type,
      prediction.results
    );
  });

  ipcMain.handle('prediction-get', (_, moleculeId: string, type?: string) => {
    if (!db) throw new Error('Database not initialized');
    let query = 'SELECT * FROM predictions WHERE molecule_id = ?';
    const params: unknown[] = [moleculeId];

    if (type) {
      query += ' AND prediction_type = ?';
      params.push(type);
    }

    query += ' ORDER BY created_at DESC';
    const stmt = db.prepare(query);
    return stmt.all(...params);
  });

  // Chat history handlers
  ipcMain.handle('chat-save', (_, message: {
    id: string;
    session_id: string;
    role: string;
    content: string;
    molecule_context?: string;
  }) => {
    if (!db) throw new Error('Database not initialized');
    const stmt = db.prepare(`
      INSERT INTO chat_history (id, session_id, role, content, molecule_context)
      VALUES (?, ?, ?, ?, ?)
    `);
    return stmt.run(
      message.id,
      message.session_id,
      message.role,
      message.content,
      message.molecule_context || null
    );
  });

  ipcMain.handle('chat-get-session', (_, sessionId: string) => {
    if (!db) throw new Error('Database not initialized');
    const stmt = db.prepare('SELECT * FROM chat_history WHERE session_id = ? ORDER BY created_at ASC');
    return stmt.all(sessionId);
  });

  ipcMain.handle('chat-delete-session', (_, sessionId: string) => {
    if (!db) throw new Error('Database not initialized');
    const stmt = db.prepare('DELETE FROM chat_history WHERE session_id = ?');
    return stmt.run(sessionId);
  });
}
