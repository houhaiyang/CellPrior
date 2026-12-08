"""Conservation-prior baseline (phyloP100way / phastCons100way, hg38).

Reads per-base conservation at every benchmarked variant position from
local bigWig files, then evaluates the same two task families as Table 1:
within-locus ranking (higher conservation = higher prior) and
cross-locus classification (conservation as the score).

Output: results/conservation_prior.json
"""
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, "/work/houhaiyang1/BGI/paper/AIphaGenome2/cellprior/src")
import pyBigWig  # noqa: E402

DATA = "/work/houhaiyang1/BGI/paper/AIphaGenome2/benchmark/data"
RESULTS = "/work/houhaiyang1/BGI/paper/AIphaGenome2/benchmark/results"
REF = os.path.join(DATA, "ref")
N_BOOT = 2000
RNG = np.random.default_rng(20261207)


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


def ci(vals, alpha=0.05):
    return (float(np.percentile(vals, 100 * alpha / 2)),
            float(np.percentile(vals, 100 * (1 - alpha / 2))))


def main():
    phy = pyBigWig.open(os.path.join(REF, "hg38.phyloP100way.bw"))
    phc = pyBigWig.open(os.path.join(REF, "hg38.phastCons100way.bw"))

    gs = pd.read_csv(os.path.join(DATA, "gold_standard.tsv"), sep="\t")
    cand = pd.read_csv(os.path.join(DATA, "candidates.tsv"), sep="\t")

    def score_at(df, bw):
        out = []
        for r in df.itertuples():
            try:
                v = bw.values(str(r.chrom), int(r.pos) - 1, int(r.pos))
                out.append(float(v[0]) if v else np.nan)
            except Exception:
                out.append(np.nan)
        return np.array(out)

    for name, bw in [("phyloP100way", phy), ("phastCons100way", phc)]:
        gs[name] = score_at(gs, bw)
        cand[name] = score_at(cand, bw)

    out = {}

    # ---- ranking ----
    loci = []
    for (ct, cs), grp in cand.groupby(["celltype", "Credible_Set"]):
        if len(grp) < 2:
            continue
        top = grp.loc[grp["PIP"].idxmax()]
        m = gs[(gs.label == 1) & (gs.celltype == ct) & (gs.chrom == top["chrom"]) & (gs.pos == top["pos"])]
        if len(m) == 0:
            continue
        loci.append({"k": len(grp), "in_peak": bool(m.iloc[0].in_peak),
                     "celltype": ct, "cs": cs,
                     "top_chrom": top["chrom"], "top_pos": top["pos"]})

    for name in ["phyloP100way", "phastCons100way"]:
        ranks = []
        for l in loci:
            grp = cand[(cand.celltype == l["celltype"]) & (cand.Credible_Set == l["cs"])].copy()
            g = grp.sort_values(name, ascending=False).reset_index(drop=True)
            causal_idx = int(g[g["PIP"] == g["PIP"].max()].index[0])
            ranks.append({"k": len(g), "rank": causal_idx + 1, "in_peak": l["in_peak"]})
        out[name] = {
            "top1_obs": float(np.mean([r["rank"] == 1 for r in ranks])),
            "top3_obs": float(np.mean([r["rank"] <= 3 for r in ranks])),
            "rankpct_obs": float(np.mean([r["rank"] / r["k"] for r in ranks])),
            "n_loci": len(ranks),
        }
        for tag, sel in [("in_peak", [r for r in ranks if r["in_peak"]]),
                         ("out_peak", [r for r in ranks if not r["in_peak"]])]:
            if sel:
                vals = []
                for _ in range(N_BOOT):
                    ids = RNG.integers(0, len(sel), size=len(sel))
                    vals.append(np.mean([sel[i]["rank"] == 1 for i in ids]))
                out[name][f"top1_{tag}"] = float(np.mean([r["rank"] == 1 for r in sel]))
                out[name][f"top1_{tag}_ci95"] = ci(vals)
        # bootstrap on overall top1
        vals = []
        for _ in range(N_BOOT):
            ids = RNG.integers(0, len(ranks), size=len(ranks))
            vals.append(np.mean([ranks[i]["rank"] == 1 for i in ids]))
        out[name]["top1_ci95"] = ci(vals)

    # ---- classification ----
    for name in ["phyloP100way", "phastCons100way"]:
        for panel, mask in [("in_peak", gs["in_peak"].to_numpy()),
                            ("out_peak", (~gs["in_peak"]).to_numpy()),
                            ("full", np.ones(len(gs), dtype=bool))]:
            sub = gs[mask].dropna(subset=[name])
            y = sub["label"].to_numpy()
            s = sub[name].to_numpy()
            out[f"{name}_cls_{panel}"] = {"n": int(len(sub)),
                                          "auroc": auroc(y, s),
                                          "auprc": auprc(y, s)}

    with open(os.path.join(RESULTS, "conservation_prior.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
