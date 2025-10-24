"""
Database models for multi-target peptide design system.

Stores peptide sequences, targets, predictions, and optimization history.
"""

from datetime import datetime
from typing import Optional, List, Dict
import json
import sqlite3
import os


class Database:
    """SQLite database for peptide design data."""

    def __init__(self, db_path: str = 'peptide_design.db'):
        """Initialize database connection."""
        self.db_path = db_path
        self.conn = None
        self.cursor = None
        self._connect()
        self._create_tables()

    def _connect(self):
        """Establish database connection."""
        self.conn = sqlite3.connect(self.db_path, check_same_thread=False)
        self.conn.row_factory = sqlite3.Row  # Enable column access by name
        self.cursor = self.conn.cursor()

    def _create_tables(self):
        """Create database tables if they don't exist."""

        # Targets table
        self.cursor.execute('''
            CREATE TABLE IF NOT EXISTS targets (
                id INTEGER PRIMARY KEY AUTOINCREMENT,
                target_id TEXT UNIQUE NOT NULL,
                name TEXT NOT NULL,
                sequence TEXT,
                pdb_id TEXT,
                binding_site TEXT,
                description TEXT,
                created_at TIMESTAMP DEFAULT CURRENT_TIMESTAMP
            )
        ''')

        # Peptides table
        self.cursor.execute('''
            CREATE TABLE IF NOT EXISTS peptides (
                id INTEGER PRIMARY KEY AUTOINCREMENT,
                sequence TEXT UNIQUE NOT NULL,
                length INTEGER NOT NULL,
                molecular_weight REAL,
                hydrophobicity REAL,
                charge REAL,
                aromaticity REAL,
                polarity REAL,
                created_at TIMESTAMP DEFAULT CURRENT_TIMESTAMP
            )
        ''')

        # Predictions table
        self.cursor.execute('''
            CREATE TABLE IF NOT EXISTS predictions (
                id INTEGER PRIMARY KEY AUTOINCREMENT,
                peptide_id INTEGER NOT NULL,
                target_id INTEGER NOT NULL,
                binding_score REAL NOT NULL,
                confidence REAL,
                predicted_kd REAL,
                created_at TIMESTAMP DEFAULT CURRENT_TIMESTAMP,
                FOREIGN KEY (peptide_id) REFERENCES peptides (id),
                FOREIGN KEY (target_id) REFERENCES targets (id)
            )
        ''')

        # Optimization history table
        self.cursor.execute('''
            CREATE TABLE IF NOT EXISTS optimization_history (
                id INTEGER PRIMARY KEY AUTOINCREMENT,
                initial_peptide_id INTEGER NOT NULL,
                optimized_peptide_id INTEGER NOT NULL,
                method TEXT NOT NULL,
                initial_score REAL NOT NULL,
                final_score REAL NOT NULL,
                iterations INTEGER NOT NULL,
                score_history TEXT,
                created_at TIMESTAMP DEFAULT CURRENT_TIMESTAMP,
                FOREIGN KEY (initial_peptide_id) REFERENCES peptides (id),
                FOREIGN KEY (optimized_peptide_id) REFERENCES peptides (id)
            )
        ''')

        # Design sessions table
        self.cursor.execute('''
            CREATE TABLE IF NOT EXISTS design_sessions (
                id INTEGER PRIMARY KEY AUTOINCREMENT,
                session_name TEXT NOT NULL,
                target_ids TEXT NOT NULL,
                num_sequences INTEGER,
                best_peptide_id INTEGER,
                best_score REAL,
                parameters TEXT,
                created_at TIMESTAMP DEFAULT CURRENT_TIMESTAMP,
                FOREIGN KEY (best_peptide_id) REFERENCES peptides (id)
            )
        ''')

        self.conn.commit()

    def add_target(self,
                   target_id: str,
                   name: str,
                   sequence: Optional[str] = None,
                   pdb_id: Optional[str] = None,
                   binding_site: Optional[List[int]] = None,
                   description: Optional[str] = None) -> int:
        """
        Add a protein target to the database.

        Returns:
            Database ID of the inserted target
        """
        binding_site_json = json.dumps(binding_site) if binding_site else None

        self.cursor.execute('''
            INSERT OR REPLACE INTO targets
            (target_id, name, sequence, pdb_id, binding_site, description)
            VALUES (?, ?, ?, ?, ?, ?)
        ''', (target_id, name, sequence, pdb_id, binding_site_json, description))

        self.conn.commit()
        return self.cursor.lastrowid

    def add_peptide(self,
                    sequence: str,
                    properties: Dict[str, float]) -> int:
        """
        Add a peptide sequence to the database.

        Args:
            sequence: Peptide sequence
            properties: Dictionary of physicochemical properties

        Returns:
            Database ID of the inserted peptide
        """
        self.cursor.execute('''
            INSERT OR IGNORE INTO peptides
            (sequence, length, molecular_weight, hydrophobicity, charge, aromaticity, polarity)
            VALUES (?, ?, ?, ?, ?, ?, ?)
        ''', (
            sequence,
            properties.get('length', len(sequence)),
            properties.get('molecular_weight', 0.0),
            properties.get('hydrophobicity', 0.0),
            properties.get('charge', 0.0),
            properties.get('aromaticity', 0.0),
            properties.get('polarity', 0.0)
        ))

        if self.cursor.lastrowid == 0:
            # Sequence already exists, get its ID
            self.cursor.execute('SELECT id FROM peptides WHERE sequence = ?', (sequence,))
            return self.cursor.fetchone()[0]

        self.conn.commit()
        return self.cursor.lastrowid

    def add_prediction(self,
                       peptide_id: int,
                       target_id: int,
                       binding_score: float,
                       confidence: float,
                       predicted_kd: Optional[float] = None) -> int:
        """
        Add a binding prediction to the database.

        Returns:
            Database ID of the inserted prediction
        """
        self.cursor.execute('''
            INSERT INTO predictions
            (peptide_id, target_id, binding_score, confidence, predicted_kd)
            VALUES (?, ?, ?, ?, ?)
        ''', (peptide_id, target_id, binding_score, confidence, predicted_kd))

        self.conn.commit()
        return self.cursor.lastrowid

    def add_optimization_history(self,
                                 initial_peptide_id: int,
                                 optimized_peptide_id: int,
                                 method: str,
                                 initial_score: float,
                                 final_score: float,
                                 iterations: int,
                                 score_history: List[float]) -> int:
        """
        Add optimization history to the database.

        Returns:
            Database ID of the inserted record
        """
        score_history_json = json.dumps(score_history)

        self.cursor.execute('''
            INSERT INTO optimization_history
            (initial_peptide_id, optimized_peptide_id, method, initial_score,
             final_score, iterations, score_history)
            VALUES (?, ?, ?, ?, ?, ?, ?)
        ''', (initial_peptide_id, optimized_peptide_id, method, initial_score,
              final_score, iterations, score_history_json))

        self.conn.commit()
        return self.cursor.lastrowid

    def get_target_by_id(self, target_id: str) -> Optional[Dict]:
        """Get target information by target_id."""
        self.cursor.execute('SELECT * FROM targets WHERE target_id = ?', (target_id,))
        row = self.cursor.fetchone()

        if row:
            target = dict(row)
            if target['binding_site']:
                target['binding_site'] = json.loads(target['binding_site'])
            return target

        return None

    def get_peptide_by_sequence(self, sequence: str) -> Optional[Dict]:
        """Get peptide information by sequence."""
        self.cursor.execute('SELECT * FROM peptides WHERE sequence = ?', (sequence,))
        row = self.cursor.fetchone()
        return dict(row) if row else None

    def get_top_peptides(self,
                        target_ids: List[str],
                        limit: int = 10) -> List[Dict]:
        """
        Get top-scoring peptides for given targets.

        Args:
            target_ids: List of target IDs
            limit: Maximum number of results

        Returns:
            List of peptide dictionaries with scores
        """
        placeholders = ','.join('?' * len(target_ids))

        query = f'''
            SELECT p.*, AVG(pr.binding_score) as avg_score
            FROM peptides p
            JOIN predictions pr ON p.id = pr.peptide_id
            JOIN targets t ON pr.target_id = t.id
            WHERE t.target_id IN ({placeholders})
            GROUP BY p.id
            ORDER BY avg_score DESC
            LIMIT ?
        '''

        self.cursor.execute(query, target_ids + [limit])
        rows = self.cursor.fetchall()

        return [dict(row) for row in rows]

    def create_design_session(self,
                             session_name: str,
                             target_ids: List[str],
                             parameters: Dict) -> int:
        """
        Create a new design session.

        Returns:
            Session ID
        """
        target_ids_json = json.dumps(target_ids)
        parameters_json = json.dumps(parameters)

        self.cursor.execute('''
            INSERT INTO design_sessions
            (session_name, target_ids, parameters)
            VALUES (?, ?, ?)
        ''', (session_name, target_ids_json, parameters_json))

        self.conn.commit()
        return self.cursor.lastrowid

    def update_design_session(self,
                             session_id: int,
                             best_peptide_id: int,
                             best_score: float,
                             num_sequences: int):
        """Update design session with results."""
        self.cursor.execute('''
            UPDATE design_sessions
            SET best_peptide_id = ?, best_score = ?, num_sequences = ?
            WHERE id = ?
        ''', (best_peptide_id, best_score, num_sequences, session_id))

        self.conn.commit()

    def get_design_sessions(self, limit: int = 20) -> List[Dict]:
        """Get recent design sessions."""
        self.cursor.execute('''
            SELECT ds.*, p.sequence as best_sequence
            FROM design_sessions ds
            LEFT JOIN peptides p ON ds.best_peptide_id = p.id
            ORDER BY ds.created_at DESC
            LIMIT ?
        ''', (limit,))

        rows = self.cursor.fetchall()
        sessions = []

        for row in rows:
            session = dict(row)
            if session['target_ids']:
                session['target_ids'] = json.loads(session['target_ids'])
            if session['parameters']:
                session['parameters'] = json.loads(session['parameters'])
            sessions.append(session)

        return sessions

    def close(self):
        """Close database connection."""
        if self.conn:
            self.conn.close()
