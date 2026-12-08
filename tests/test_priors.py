"""Unit tests for pure prior logic (no API, no network)."""
import numpy as np
import pandas as pd
import pytest

from cellprior.priors import build_prior_table, strengths_to_prior, variant_strength


def _tidy(scores):
    return pd.DataFrame({"gene_name": [f"G{i}" for i in range(len(scores))],
                         "raw_score": scores})


def test_variant_strength_max_abs():
    tidy = _tidy([0.1, -2.0, 0.5])
    assert variant_strength(tidy) == pytest.approx(2.0)


def test_variant_strength_empty():
    assert variant_strength(pd.DataFrame({"gene_name": [], "raw_score": []})) == 0.0


def test_variant_strength_target_gene():
    tidy = _tidy([0.1, -2.0])
    assert variant_strength(tidy, target_genes=["G0"]) == pytest.approx(0.1)


def test_strengths_to_prior_sums_to_one():
    for method in ("rank", "softmax", "uniform"):
        p = strengths_to_prior(np.array([0.0, 1.0, 2.0, 3.0]), method=method)
        assert p.sum() == pytest.approx(1.0)
        assert np.all(p >= 0)


def test_uniform_is_flat():
    p = strengths_to_prior(np.array([0.0, 100.0]), method="uniform")
    assert np.allclose(p, [0.5, 0.5])


def test_build_prior_table_order_preserved():
    rows = pd.DataFrame({"chrom": ["chr1", "chr1"], "pos": [10, 20],
                         "ref": ["A", "C"], "alt": ["G", "T"]})
    strengths = {"chr1:10:A:G": 0.5, "chr1:20:C:T": 2.5}
    out = build_prior_table(rows, strengths)
    assert list(out.pos) == [10, 20]
    assert out.prior.sum() == pytest.approx(1.0)
    assert out.loc[out.pos == 20, "prior"].iloc[0] > out.loc[out.pos == 10, "prior"].iloc[0]
