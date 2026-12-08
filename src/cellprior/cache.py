"""Local score cache: SQLite index + parquet payload store.

Key = (chrom, pos, ref, alt, condition, scorer). The tidy score table for a
key is stored as a parquet file under the store dir; the SQLite DB maps the
key hash to the parquet path plus a manifest (model version, fetch time).
Repeated scoring of the same variant across loci is served from disk.
"""
from __future__ import annotations

import hashlib
import json
import os
import sqlite3

import pandas as pd


def cache_key(chrom, pos, ref, alt, condition, scorer):
    raw = f"{chrom}:{pos}:{ref}:{alt}|{condition}|{scorer}"
    return hashlib.sha256(raw.encode("utf-8")).hexdigest()


def _sanitize(df: pd.DataFrame) -> pd.DataFrame:
    """Cast object columns to str so parquet can serialize API return types
    (e.g. alphagenome's Variant objects in the variant_id column)."""
    out = df.copy()
    for col in out.columns:
        if out[col].dtype == object:
            out[col] = out[col].astype(str)
    return out


class ScoreCache:
    def __init__(self, db_path: str, store_dir: str | None = None):
        self.db_path = db_path
        self.store_dir = store_dir or os.path.join(os.path.dirname(db_path), "cache_store")
        os.makedirs(self.store_dir, exist_ok=True)
        self._init_db()

    def _init_db(self):
        with sqlite3.connect(self.db_path) as con:
            con.execute(
                """CREATE TABLE IF NOT EXISTS scores (
                    key_hash TEXT PRIMARY KEY,
                    chrom TEXT, pos INTEGER, ref TEXT, alt TEXT,
                    condition TEXT, scorer TEXT,
                    parquet_path TEXT,
                    manifest TEXT,
                    fetched_at TEXT
                )"""
            )

    def get(self, key_hash: str) -> pd.DataFrame | None:
        with sqlite3.connect(self.db_path) as con:
            row = con.execute(
                "SELECT parquet_path FROM scores WHERE key_hash = ?", (key_hash,)
            ).fetchone()
        if row is None:
            return None
        path = row[0]
        if not os.path.exists(path):
            return None
        return pd.read_parquet(path)

    def put(self, key_hash: str, chrom, pos, ref, alt, condition, scorer,
            df: pd.DataFrame, manifest: dict):
        name = f"{key_hash}.parquet"
        path = os.path.join(self.store_dir, name)
        _sanitize(df).to_parquet(path, index=False)
        with sqlite3.connect(self.db_path) as con:
            con.execute(
                """INSERT OR REPLACE INTO scores
                   (key_hash, chrom, pos, ref, alt, condition, scorer,
                    parquet_path, manifest, fetched_at)
                   VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, datetime('now'))""",
                (key_hash, chrom, pos, ref, alt, condition, scorer,
                 path, json.dumps(manifest)),
            )

    def stats(self) -> dict:
        with sqlite3.connect(self.db_path) as con:
            n = con.execute("SELECT COUNT(*) FROM scores").fetchone()[0]
        return {"cached_keys": n, "store_dir": self.store_dir}
