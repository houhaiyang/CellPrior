"""Aggregate gene-level variant scores into per-variant fine-mapping priors.

For one variant in one cell-type condition, the API returns a tidy table with
one row per (gene, track) and raw_score = log2(ALT/REF). The prior weight for
the variant is derived from the strongest absolute effect it has on any gene
in the locus window (default) or from a user-specified target gene.

All normalization happens per modality, per cell type — raw_score values are
model units and must not be compared across modalities.
"""
from __future__ import annotations

import numpy as np
import pandas as pd


def variant_strength(tidy: pd.DataFrame, target_genes: list[str] | None = None,
                     aggregation: str = "max_abs") -> float:
    """Collapse a variant's tidy score table into a single strength scalar.

    aggregation:
      max_abs   -> max |raw_score| over genes/tracks (default)
      sum_abs   -> sum |raw_score| over genes/tracks
      target    -> max |raw_score| restricted to target_genes (if given)
    """
    if tidy is None or len(tidy) == 0:
        return 0.0
    df = tidy
    if target_genes:
        df = df[df.gene_name.isin(target_genes)]
        if len(df) == 0:
            return 0.0
    if "raw_score" not in df.columns:
        raise ValueError("tidy table must contain a 'raw_score' column")
    scores = df.raw_score.dropna().to_numpy(dtype=float)
    if aggregation == "max_abs":
        return float(np.max(np.abs(scores))) if len(scores) else 0.0
    if aggregation == "sum_abs":
        return float(np.sum(np.abs(scores)))
    if aggregation == "target" and target_genes:
        return float(np.max(np.abs(scores))) if len(scores) else 0.0
    raise ValueError(f"unknown aggregation {aggregation!r}")


def strengths_to_prior(strengths: np.ndarray, method: str = "rank",
                       temperature: float = 1.0) -> np.ndarray:
    """Map strength scalars to a prior probability vector (sums to 1).

    method:
      rank        -> rank-normalized, robust to score scale (default)
      softmax     -> exp(strength / temperature), then normalized
      uniform     -> flat baseline, used as the benchmark lower bound
    """
    s = np.asarray(strengths, dtype=float)
    if method == "uniform":
        return np.ones_like(s) / len(s)
    if method == "rank":
        order = np.argsort(np.argsort(s))
        out = (order + 1.0) / (order + 1.0).sum()
        return out
    if method == "softmax":
        z = np.exp(s / max(temperature, 1e-6))
        return z / z.sum()
    raise ValueError(f"unknown prior method {method!r}")


def build_prior_table(variant_rows: pd.DataFrame,
                      strengths: dict[str, float],
                      method: str = "rank") -> pd.DataFrame:
    """variant_rows: chrom/pos/ref/alt per candidate variant (order preserved;
    a 'position' column is accepted as an alias for 'pos').
    Returns a table with the prior column added."""
    rows = variant_rows.copy()
    if "position" in rows.columns and "pos" not in rows.columns:
        rows = rows.rename(columns={"position": "pos"})
    keys = [
        f"{r.chrom}:{r.pos}:{r.ref}:{r.alt}" for r in rows.itertuples()
    ]
    order = np.argsort(np.argsort([strengths[k] for k in keys]))
    prior = (order + 1.0) / (order + 1.0).sum()
    out = rows.copy()
    out["prior"] = prior
    out["prior_method"] = method
    return out
