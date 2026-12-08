"""Distance-prior baseline: functional prior from distance to peak center.

prior_i ~ rank by -dist_center (closest to peak center gets highest prior).
Computes Top-1/Top-3/rank-pct within-locus metrics and classification AUROC
using -dist as the score, on the same panels as the AG2 prior. This is the
cheapest defensible functional baseline (no external annotations needed).

Output: results/distance_prior.json
"""
import json
import os

import numpy as np
import pandas as pd

DATA = "/work/houhaiyang1/BGI/paper/AIphaGenome2/benchmark/data"
RESULTS = "/work/houhaiyang1/BGI/paper/AIphaGenome2/benchmark/results"


def auroc(y, s):
    pos = s[y == 1]
    neg = s[y == 0]
    if len(pos) == 0 or len(neg) == 0:
        return np.nan
    u = np.sum(pos[:, None] > neg[None, :]) + 0.5 * np.sum(pos[:, None] == neg[None, :])
    return u / (len(pos) * len(neg))


def main():
    gs = pd.read_csv(os.path.join(DATA, "gold_standard.tsv"), sep="\t")
    cand = pd.read_csv(os.path.join(DATA, "candidates.tsv"), sep="\t")

    # ranking with distance prior: higher prior for smaller distance
    rows = []
    for (ct, cs), grp in cand.groupby(["celltype", "Credible_Set"]):
        if len(grp) < 2:
            continue
        g = grp.copy()
        g["dist"] = (g["pos"] - g["peak"].str.split(":").str[1]
                     .str.split("-").str[0].astype(int)).abs()  # rough: use peak from row
        # better: use locus peak center via first row's peak
        a, b = g["peak"].iloc[0].split(":")[1].split("-")
        center = (int(a) + int(b)) // 2
        g["dist"] = (g["pos"] - center).abs()
        g = g.sort_values("dist").reset_index(drop=True)
        causal_idx = int(g[g["PIP"] == g["PIP"].max()].index[0])
        rows.append({"k": len(g), "rank": causal_idx + 1})

    out = {}
    out["top1_obs"] = float(np.mean([r["rank"] == 1 for r in rows]))
    out["top3_obs"] = float(np.mean([r["rank"] <= 3 for r in rows]))
    out["rankpct_obs"] = float(np.mean([r["rank"] / r["k"] for r in rows]))
    out["n_loci"] = len(rows)

    # classification with -dist as score (per stratum)
    gs2 = gs.copy()
    a, b = zip(*[p.split(":")[1].split("-") for p in gs2["peak"]])
    gs2["peak_center"] = (pd.Series(a).astype(int) + pd.Series(b).astype(int)) // 2
    gs2["dist"] = (gs2["pos"] - gs2["peak_center"]).abs()
    for name, mask in [("full", np.ones(len(gs2), dtype=bool)),
                       ("in_peak", gs2["in_peak"].to_numpy()),
                       ("out_peak", (~gs2["in_peak"]).to_numpy())]:
        sub = gs2[mask]
        y = sub["label"].to_numpy()
        s = (-sub["dist"]).to_numpy()  # closer = higher score
        out[f"auroc_{name}"] = auroc(y, s)
        out[f"n_{name}"] = int(len(sub))

    with open(os.path.join(RESULTS, "distance_prior.json"), "w",
              encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
