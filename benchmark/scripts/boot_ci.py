"""Bootstrap 95% CIs for CellPrior benchmark metrics.

Resampling units: loci for ranking metrics; variant rows for
classification metrics (stratified by panel where applicable).
Uses the cached scores (scores.db). Output: results/boot_ci.json
"""
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, "/work/houhaiyang1/BGI/paper/AIphaGenome2/cellprior/src")
from cellprior.cache import ScoreCache, cache_key  # noqa: E402

DATA = "/work/houhaiyang1/BGI/paper/AIphaGenome2/benchmark/data"
RESULTS = "/work/houhaiyang1/BGI/paper/AIphaGenome2/benchmark/results"
SCORER = "ATAC"
RNG = np.random.default_rng(20261207)
N_BOOT = 2000


def auroc(y, s):
    pos = s[y == 1]
    neg = s[y == 0]
    if len(pos) == 0 or len(neg) == 0:
        return np.nan
    u = np.sum(pos[:, None] > neg[None, :]) + 0.5 * np.sum(pos[:, None] == neg[None, :])
    return u / (len(pos) * len(neg))


def auprc(y, s):
    order = np.argsort(-s)
    y = y[order]
    tp = np.cumsum(y)
    n_pos = y.sum()
    if n_pos == 0:
        return np.nan
    precision = tp / np.arange(1, len(y) + 1)
    recall = tp / n_pos
    return float(np.trapezoid(np.concatenate([[1.0], precision]),
                              np.concatenate([[0.0], recall])))


def strength_of(tidy):
    if tidy is None or len(tidy) == 0:
        return 0.0
    s = tidy["raw_score"].dropna().to_numpy(dtype=float)
    return float(np.max(np.abs(s))) if len(s) else 0.0


def ci(values, alpha=0.05):
    return float(np.percentile(values, 100 * alpha / 2)), float(np.percentile(values, 100 * (1 - alpha / 2)))


def main():
    cache = ScoreCache(os.path.join(DATA, "scores.db"))
    gs = pd.read_csv(os.path.join(DATA, "gold_standard.tsv"), sep="\t")
    cand = pd.read_csv(os.path.join(DATA, "candidates.tsv"), sep="\t")

    def fetch(row):
        kh = cache_key(row.chrom, row.pos, row.ref, row.alt, row.condition, SCORER)
        return strength_of(cache.get(kh))

    gs["strength"] = gs.apply(fetch, axis=1)
    cand["strength"] = cand.apply(fetch, axis=1)

    out = {"n_boot": N_BOOT, "seed": 20261207}

    # --- ranking metrics: resample loci ---
    loci = []
    for (ct, cs), grp in cand.groupby(["celltype", "Credible_Set"]):
        if len(grp) < 2:
            continue
        g = grp.sort_values("strength", ascending=False).reset_index(drop=True)
        causal_rank = int(g[g["PIP"] == g["PIP"].max()].index[0]) + 1
        loci.append({"k": len(g), "rank": causal_rank,
                     "in_peak": None})
    # annotate in_peak for causal via gs
    loc = {}
    for r in gs[gs["label"] == 1].itertuples():
        loc[(r.celltype, r.chrom, r.pos)] = bool(r.in_peak)
    cand_top = {}
    for (ct, cs), grp in cand.groupby(["celltype", "Credible_Set"]):
        top = grp.loc[grp["PIP"].idxmax()]
        cand_top[(ct, cs)] = loc.get((ct, top["chrom"], top["pos"]))
    for i, (ct, cs) in enumerate(cand.groupby(["celltype", "Credible_Set"])):
        if i < len(loci):
            pass  # align by iteration order is fragile; use dict instead
    loc_map = {}
    idx = 0
    for (ct, cs), grp in cand.groupby(["celltype", "Credible_Set"]):
        if len(grp) < 2:
            continue
        loci[idx]["celltype"], loci[idx]["cs"] = ct, cs
        loci[idx]["in_peak"] = cand_top.get((ct, cs))
        idx += 1

    n_loci = len(loci)
    top1_b = []
    top3_b = []
    rankpct_b = []
    for _ in range(N_BOOT):
        ids = RNG.integers(0, n_loci, size=n_loci)
        sub = [loci[i] for i in ids]
        top1_b.append(np.mean([l["rank"] == 1 for l in sub]))
        top3_b.append(np.mean([l["rank"] <= 3 for l in sub]))
        rankpct_b.append(np.mean([l["rank"] / l["k"] for l in sub]))
    out["top1_obs"] = float(np.mean([l["rank"] == 1 for l in loci]))
    out["top1_ci95"] = ci(top1_b)
    out["top3_obs"] = float(np.mean([l["rank"] <= 3 for l in loci]))
    out["top3_ci95"] = ci(top3_b)
    out["rankpct_obs"] = float(np.mean([l["rank"] / l["k"] for l in loci]))
    out["rankpct_ci95"] = ci(rankpct_b)
    # in-peak / out-peak Top-1
    for name in ("in_peak", "out_peak"):
        sel = [l for l in loci if l["in_peak"] is not None and (name == "in_peak") == l["in_peak"]]
        if sel:
            vals = []
            for _ in range(N_BOOT):
                ids = RNG.integers(0, len(sel), size=len(sel))
                vals.append(np.mean([sel[i]["rank"] == 1 for i in ids]))
            out[f"top1_{name}_obs"] = float(np.mean([l["rank"] == 1 for l in sel]))
            out[f"top1_{name}_ci95"] = ci(vals)
            out[f"top1_{name}_n"] = len(sel)

    # --- classification metrics: resample rows per panel ---
    for name, mask in [("full", np.ones(len(gs), dtype=bool)),
                       ("in_peak", gs["in_peak"].to_numpy()),
                       ("out_peak", (~gs["in_peak"]).to_numpy())]:
        sub = gs[mask]
        y = sub["label"].to_numpy()
        s = sub["strength"].to_numpy()
        a_b, p_b = [], []
        for _ in range(N_BOOT):
            ids = RNG.integers(0, len(sub), size=len(sub))
            a_b.append(auroc(y[ids], s[ids]))
            p_b.append(auprc(y[ids], s[ids]))
        out[f"auroc_{name}_obs"] = auroc(y, s)
        out[f"auroc_{name}_ci95"] = ci(a_b)
        out[f"auprc_{name}_obs"] = auprc(y, s)
        out[f"auprc_{name}_ci95"] = ci(p_b)
        out[f"n_{name}"] = int(len(sub))

    with open(os.path.join(RESULTS, "boot_ci.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    for k in ["top1_obs", "top1_ci95", "top3_obs", "top3_ci95",
              "auroc_full_obs", "auroc_full_ci95", "auroc_in_peak_obs",
              "auroc_in_peak_ci95", "auroc_out_peak_obs", "auroc_out_peak_ci95",
              "auprc_in_peak_obs", "auprc_in_peak_ci95"]:
        print(k, "=", out.get(k))


if __name__ == "__main__":
    main()
