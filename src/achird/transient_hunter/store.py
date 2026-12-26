"""The database of Transient Hunter: the catalogues it has seen, its candidates and a few values."""

from __future__ import annotations

import json
import math
import sqlite3
import time
from pathlib import Path

SCHEMA = """
CREATE TABLE IF NOT EXISTS cats(name TEXT PRIMARY KEY, program INT, detector TEXT, filter TEXT,
  mjd REAL, state TEXT, tries INT DEFAULT 0, n INT, ra REAL, dec REAL, radius REAL, analysed INT DEFAULT 0);
CREATE TABLE IF NOT EXISTS cands(id INTEGER PRIMARY KEY, ra REAL, dec REAL, created REAL, updated REAL,
  score REAL, status TEXT, pushed INT DEFAULT 0, cutout TEXT, data TEXT);
CREATE TABLE IF NOT EXISTS kv(k TEXT PRIMARY KEY, v TEXT);
"""


class Store:
    """``hunter.db`` in the data folder."""

    def __init__(self, home: Path) -> None:
        self.home = Path(home)
        (self.home / "catalogs").mkdir(parents=True, exist_ok=True)
        self.db = sqlite3.connect(self.home / "hunter.db")
        self.db.row_factory = sqlite3.Row
        self.db.executescript(SCHEMA)

    def q(self, sql: str, *values) -> list[sqlite3.Row]:
        """Rows of a query."""
        return self.db.execute(sql, values).fetchall()

    def x(self, sql: str, *values) -> sqlite3.Cursor:
        """Execute and commit a change."""
        cursor = self.db.execute(sql, values)
        self.db.commit()
        return cursor

    def get(self, key: str, default=None):
        """A value that :meth:`set` saved."""
        rows = self.q("SELECT v FROM kv WHERE k=?", key)
        return json.loads(rows[0]["v"]) if rows else default

    def set(self, key: str, value) -> None:
        self.x("INSERT OR REPLACE INTO kv VALUES(?,?)", key, json.dumps(value))

    def upsert(self, cand: dict, status: str) -> int:
        """Merge with an existing candidate within 0.5 arcsec (other filters land on the same row)."""
        now = time.time()
        existing = self._at(cand["ra"], cand["dec"])
        if existing is None:
            return self.x(
                "INSERT INTO cands(ra,dec,created,updated,score,status,data) VALUES(?,?,?,?,?,?,?)",
                cand["ra"],
                cand["dec"],
                now,
                now,
                cand["score"],
                status,
                json.dumps({"bands": {cand["filter"]: cand}}),
            ).lastrowid
        data = json.loads(existing["data"])
        data["bands"][cand["filter"]] = cand
        self.x("UPDATE cands SET updated=?, data=? WHERE id=?", now, json.dumps(data), existing["id"])
        return existing["id"]

    def _at(self, ra: float, dec: float) -> sqlite3.Row | None:
        radius = 0.5 / 3600
        cos_dec = max(math.cos(math.radians(dec)), 1e-6)
        found = None
        for r in self.q("SELECT * FROM cands WHERE dec BETWEEN ? AND ?", dec - radius, dec + radius):
            dra = (r["ra"] - ra + 180) % 360 - 180
            if math.hypot(dra * cos_dec, r["dec"] - dec) <= radius:
                found = r
        return found
