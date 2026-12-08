"""Compute CellPrior benchmark metrics from cached AG2 ATAC scores.

Metrics (no external ML dependencies):
  classification: AUROC (Mann-Whitney), AUPRC (trapezoid PR curve)
    - full gold standard (168 pos / 166 neg)
    - high-confidence subset (PIP>0.9 positives + their negatives)
  ranking within locus (top-10 PIP candidates):
    - Top-1 / Top-3 hit rate of the causal variant by AG2 strength
    - mean rank percentile of the causal variant
    - prior-mass concentration: rank-normalized AG2 prior on causal vs
      uniform baseline (1/k)
Outputs: results/metrics.json, results/metrics_table.tsv, results/rankings.tsv
"""
import json
import os

import numpy as np
import pandas as pd

DATA = "/work/houhaiyang1/BGI/paper/AIphaGenome2/benchmark/data"
RESULTS = "/work/houhaiyang1/BGI/paper/AIphaGenome2/benchmark/results"
SCORER = "ATAC"

sys_path_add = "/work/houhaiyang1/BGI/paper/AIphaGenome2/cellprior/src"
import sys
sys.path.insert(0, sys_path_add)
from cellprior.cache import ScoreCache, cache_key  # noqa: E402


def auroc(y, s):
    pos = s[y == 1]
    neg = s[y == 0]
    n_pos, n_neg = len(pos), len(neg)
    if n_pos == 0 or n_neg == 0:
        return np.nan
    u = np.sum(pos[:, None] > neg[None, :]) + 0.5 * np.sum(pos[:, None] == neg[None, :])
    return u / (n_pos * n_neg)


def auprc(y, s):
    order = np.argsort(-s)
    y = y[order]
    tp = np.cumsum(y)
    n_pos = y.sum()
    if n_pos == 0:
        return np.nan
    precision = tp / np.arange(1, len(y) + 1)
    recall = tp / n_pos
    # trapezoid over recall (with 0 baseline)
    area = np.trapezoid(np.concatenate([[1.0], precision]),
                        np.concatenate([[0.0], recall]))
    return float(area)


def strength_of(tidy):
    if tidy is None or len(tidy) == 0:
        return 0.0
    s = tidy["raw_score"].dropna().to_numpy(dtype=float)
    return float(np.max(np.abs(s))) if len(s) else 0.0


def main():
    os.makedirs(RESULTS, exist_ok=True)
    cache = ScoreCache(os.path.join(DATA, "scores.db"))
    gs = pd.read_csv(os.path.join(DATA, "gold_standard.tsv"), sep="\t")
    cand = pd.read_csv(os.path.join(DATA, "candidates.tsv"), sep="\t")

    def fetch(row):
        kh = cache_key(row.chrom, row.pos, row.ref, row.alt,
                       row.condition, SCORER)
        return strength_of(cache.get(kh))

    gs["strength"] = gs.apply(fetch, axis=1)
    cand["strength"] = cand.apply(fetch, axis=1)
    missing_gs = (gs["strength"] == 0).sum() if False else None

    metrics = {}

    # --- classification ---
    y = gs["label"].to_numpy()
    s = gs["strength"].to_numpy()
    metrics["n_pos"] = int(y.sum())
    metrics["n_neg"] = int((y == 0).sum())
    metrics["auroc_full"] = auroc(y, s)
    metrics["auprc_full"] = auprc(y, s)
    metrics["auprc_baseline_full"] = y.mean()

    # stratified by in/out of peak (negatives were matched within stratum)
    for name, mask in [("in_peak", gs["in_peak"]), ("out_peak", ~gs["in_peak"])]:
        sub = gs[mask]
        ys = sub["label"].to_numpy()
        ss = sub["strength"].to_numpy()
        metrics[f"n_{name}"] = int(len(sub))
        metrics[f"auroc_{name}"] = auroc(ys, ss)
        metrics[f"auprc_{name}"] = auprc(ys, ss)

    # high-confidence: positives PIP>0.9 vs all matched negatives
    hc_pos = gs[(gs["label"] == 1) & (gs["PIP"] > 0.9)]
    hc_neg = gs[gs["label"] == 0]
    y_hc = np.concatenate([np.ones(len(hc_pos)), np.zeros(len(hc_neg))])
    s_hc = np.concatenate([hc_pos["strength"].to_numpy(),
                           hc_neg["strength"].to_numpy()])
    metrics["n_hc_pos"] = int(len(hc_pos))
    metrics["n_hc_neg"] = int(len(hc_neg))
    metrics["auroc_hc"] = auroc(y_hc, s_hc)
    metrics["auprc_hc"] = auprc(y_hc, s_hc)
    metrics["auprc_baseline_hc"] = float(y_hc.mean())

    # --- ranking within locus ---
    rows = []
    top1 = top3 = 0
    n_loci = 0
    prior_mass = []
    rank_pct = []
    for (ct, cs), grp in cand.groupby(["celltype", "Credible_Set"]):
        if len(grp) < 2:
            continue
        n_loci += 1
        g = grp.sort_values("strength", ascending=False).reset_index(drop=True)
        causal_rank = int(g[g["PIP"] == g["PIP"].max()].index[0]) + 1
        k = len(g)
        if causal_rank == 1:
            top1 += 1
        if causal_rank <= 3:
            top3 += 1
        rank_pct.append(causal_rank / k)
        # rank-normalized prior
        order = np.argsort(np.argsort(grp["strength"].to_numpy()))
        prior = (order + 1.0) / (order + 1.0).sum()
        idx = int(np.argmax(grp["PIP"].to_numpy()))
        prior_mass.append(float(prior[idx]))
        rows.append({"celltype": ct, "credible_set": cs, "k": k,
                     "causal_rank": causal_rank,
                     "causal_strength": float(grp.iloc[idx]["strength"]),
                     "max_strength": float(g["strength"].iloc[0]),
                     "causal_prior_mass": float(prior[idx]),
                     "uniform_baseline": 1.0 / k})

    metrics["n_loci"] = n_loci
    metrics["top1_hit"] = top1
    metrics["top1_rate"] = top1 / n_loci
    metrics["top3_hit"] = top3
    metrics["top3_rate"] = top3 / n_loci
    metrics["top1_random_baseline"] = float(np.mean([1 / r["k"] for r in rows]))
    metrics["mean_rank_pct"] = float(np.mean(rank_pct))
    metrics["random_rank_pct_baseline"] = 0.5
    metrics["mean_prior_mass_causal"] = float(np.mean(prior_mass))
    metrics["uniform_prior_mass_baseline"] = float(np.mean([1 / r["k"] for r in rows]))

    # Top-1 split by causal variant location (in/out of peak)
    causal_loc = {}
    for _, r in gs[gs["label"] == 1].iterrows():
        causal_loc[(r["celltype"], r["chrom"], r["pos"])] = bool(r["in_peak"])
    loc_map = {}
    for (ct, cs), grp in cand.groupby(["celltype", "Credible_Set"]):
        top = grp.loc[grp["PIP"].idxmax()]
        loc_map[(ct, cs)] = causal_loc.get((ct, top["chrom"], top["pos"]))
    for name in ("in_peak", "out_peak"):
        sel = [r for r in rows
               if loc_map.get((r["celltype"], r["credible_set"])) is not None
               and (name == "in_peak") == loc_map[(r["celltype"], r["credible_set"])]]
        total = len(sel)
        hits = sum(1 for r in sel if r["causal_rank"] == 1)
        metrics[f"top1_{name}_n"] = total
        metrics[f"top1_{name}_rate"] = hits / total if total else np.nan

    rank_df = pd.DataFrame(rows)
    rank_df.to_csv(os.path.join(RESULTS, "rankings.tsv"), sep="\t", index=False)

    with open(os.path.join(RESULTS, "metrics.json"), "w", encoding="utf-8") as f:
        json.dump(metrics, f, ensure_ascii=False, indent=2)

    table = pd.DataFrame([
        {"metric": "AUROC (full, 168 pos / 166 neg)", "value": f"{metrics['auroc_full']:.4f}"},
        {"metric": "AUPRC (full)", "value": f"{metrics['auprc_full']:.4f}"},
        {"metric": "AUPRC baseline (full)", "value": f"{metrics['auprc_baseline_full']:.4f}"},
        {"metric": f"AUROC (in-peak stratum, n={metrics['n_in_peak']})", "value": f"{metrics['auroc_in_peak']:.4f}"},
        {"metric": f"AUPRC (in-peak stratum)", "value": f"{metrics['auprc_in_peak']:.4f}"},
        {"metric": f"AUROC (out-peak stratum, n={metrics['n_out_peak']})", "value": f"{metrics['auroc_out_peak']:.4f}"},
        {"metric": f"AUPRC (out-peak stratum)", "value": f"{metrics['auprc_out_peak']:.4f}"},
        {"metric": f"AUROC (high-conf PIP>0.9, {metrics['n_hc_pos']} pos)",
         "value": f"{metrics['auroc_hc']:.4f}"},
        {"metric": "AUPRC (high-conf)", "value": f"{metrics['auprc_hc']:.4f}"},
        {"metric": "Top-1 hit rate (causal ranks #1 of k)", "value": f"{metrics['top1_rate']:.4f}"},
        {"metric": "Top-1 random baseline", "value": f"{metrics['top1_random_baseline']:.4f}"},
        {"metric": "Top-3 hit rate", "value": f"{metrics['top3_rate']:.4f}"},
        {"metric": "Mean causal rank percentile (lower better)", "value": f"{metrics['mean_rank_pct']:.4f}"},
        {"metric": "Mean prior mass on causal", "value": f"{metrics['mean_prior_mass_causal']:.4f}"},
        {"metric": "Uniform prior mass baseline", "value": f"{metrics['uniform_prior_mass_baseline']:.4f}"},
    ])
    table.to_csv(os.path.join(RESULTS, "metrics_table.tsv"), sep="\t", index=False)
    print(table.to_string(index=False))
    print("\nmetrics.json written; rankings.tsv rows:", len(rows))


if __name__ == "__main__":
    main()
