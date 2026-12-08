"""Unit tests for the local score cache (no API, no network)."""
import pandas as pd
import pytest

from cellprior.cache import ScoreCache, _sanitize, cache_key


def test_sanitize_object_columns_to_str():
    df = pd.DataFrame({"variant_id": [object()], "gene_name": ["G1"],
                       "raw_score": [1.5]})
    out = _sanitize(df)
    assert isinstance(out["variant_id"].iloc[0], str)
    assert out["raw_score"].dtype == float


def test_cache_roundtrip(tmp_path):
    cache = ScoreCache(str(tmp_path / "cache.db"))
    kh = cache_key("chr1", 100, "A", "G", "cond", "RNA_SEQ")
    df = pd.DataFrame({"variant_id": [object()], "gene_name": ["G1"],
                       "raw_score": [1.5]})
    cache.put(kh, "chr1", 100, "A", "G", "cond", "RNA_SEQ", df, {"v": "0.1.0"})
    got = cache.get(kh)
    assert got is not None
    assert got["gene_name"].iloc[0] == "G1"
    assert got["raw_score"].iloc[0] == 1.5
    assert cache.get(cache_key("chr1", 200, "A", "G", "cond", "RNA_SEQ")) is None
    assert cache.stats()["cached_keys"] == 1
