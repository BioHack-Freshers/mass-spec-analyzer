"""Durable screening and per-spectrum checkpoints for a single private run."""
from __future__ import annotations

import json
import os
import sqlite3
from pathlib import Path
from typing import Iterator


class Checkpoint:
    """Commit the screening cursor and modified shortlists in one transaction."""

    def __init__(self, path: Path, identity: dict, *, resume: bool):
        self._lock = sqlite3.connect(path.with_name('run-lock.sqlite3'), timeout=0)
        self.db = None
        try:
            os.chmod(path.with_name('run-lock.sqlite3'), 0o600)
            try:
                self._lock.execute('BEGIN IMMEDIATE')
            except sqlite3.OperationalError as error:
                raise ValueError('another process is using this run directory') from error
            if path.exists() and not resume:
                raise FileExistsError('run already exists; use --resume or choose a new output directory')
            if resume and not path.exists():
                raise FileNotFoundError('no checkpoint found at the selected output directory')
            self.db = sqlite3.connect(path)
            os.chmod(path, 0o600)
            with self.db:
                self.db.execute('CREATE TABLE IF NOT EXISTS settings (key TEXT PRIMARY KEY, value TEXT NOT NULL)')
                self.db.execute('CREATE TABLE IF NOT EXISTS screening (id TEXT PRIMARY KEY, shortlist TEXT NOT NULL)')
                self.db.execute('CREATE TABLE IF NOT EXISTS results (id TEXT PRIMARY KEY, result TEXT NOT NULL)')
                encoded = self._encode(identity)
                old = self.db.execute("SELECT value FROM settings WHERE key='identity'").fetchone()
                if old is not None and json.loads(old[0]) != json.loads(encoded):
                    raise ValueError('checkpoint does not match the inputs, selection or mathematical settings; use a new output directory')
                self.db.execute("INSERT OR IGNORE INTO settings VALUES ('identity', ?)", (encoded,))
        except BaseException:
            self.close()
            raise

    @staticmethod
    def _encode(value: object) -> str:
        return json.dumps(value, ensure_ascii=False, allow_nan=False, separators=(',', ':'))

    def screen_state(self) -> tuple[int, bool, dict]:
        values = dict(self.db.execute("SELECT key,value FROM settings WHERE key IN ('cursor','finished')"))
        shortlists = {name: json.loads(data) for name, data in self.db.execute('SELECT id,shortlist FROM screening')}
        return int(values.get('cursor', 0)), values.get('finished') == '1', shortlists

    def save_screen(self, cursor: int, changed: dict, *, finished: bool = False) -> None:
        with self.db:
            self.db.executemany('INSERT OR REPLACE INTO screening VALUES (?,?)',
                                ((key, self._encode(items)) for key, items in changed.items()))
            self.db.executemany('INSERT OR REPLACE INTO settings VALUES (?,?)',
                                [('cursor', str(cursor)), ('finished', '1' if finished else '0')])

    def alternatives_cursor(self) -> int | None:
        row = self.db.execute("SELECT value FROM settings WHERE key='alternatives_cursor'").fetchone()
        return None if row is not None and row[0] == 'done' else int(row[0]) if row is not None else 0

    def save_alternatives(self, cursor: int | None, changed: dict) -> None:
        with self.db:
            self.db.executemany('INSERT OR REPLACE INTO screening VALUES (?,?)',
                                ((key, self._encode(items)) for key, items in changed.items()))
            self.db.execute("INSERT OR REPLACE INTO settings VALUES ('alternatives_cursor', ?)",
                            ('done' if cursor is None else str(cursor),))

    def done_ids(self) -> set[str]:
        return {row[0] for row in self.db.execute('SELECT id FROM results')}

    def record(self, result: dict) -> None:
        with self.db:
            self.db.execute('INSERT INTO results VALUES (?,?)', (result['spectrum_id'], self._encode(result)))

    def results(self) -> Iterator[dict]:
        for (result,) in self.db.execute('SELECT result FROM results ORDER BY id'):
            yield json.loads(result)

    def close(self) -> None:
        try:
            if self.db is not None:
                self.db.close()
        finally:
            self._lock.close()

    def __enter__(self) -> Checkpoint:
        return self

    def __exit__(self, *_: object) -> None:
        self.close()
