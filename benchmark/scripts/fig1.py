"""Figure 1: two example loci — candidate ranking panels.

Left: in-peak causal locus; right: out-peak causal locus. Each panel:
rows = top candidates by PIP; columns = PIP, |AG2 score|, distance to
peak center (kb, log1p); causal variant outlined. SVG output with text
as text (publication vector format).
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["svg.fonttype"] = "none"
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, "/work/houhaiyang1/BGI/paper/AIphaGenome2/cellprior/src")
from cellprior.cache import ScoreCache, cache_key  # noqa: E402

DATA = "/work/houhaiyang1/BGI/paper/AIphaGenome2/benchmark/data"
RESULTS = "/work/houhaiyang1/BGI/paper/AIphaGenome2/benchmark/results"
SCORER = "ATAC"


def strength_of(tidy):
    if tidy is None or len(tidy) == 0:
        return 0.0
    return float(np.max(np.abs(tidy["raw_score"].dropna().to_numpy(dtype=float))))


def main():
    cache = ScoreCache(os.path.join(DATA, "scores.db"))
    gs = pd.read_csv(os.path.join(DATA, "gold_standard.tsv"), sep="\t")
    cand = pd.read_csv(os.path.join(DATA, "candidates.tsv"), sep="\t")

    def fetch(row):
        kh = cache_key(row.chrom, row.pos, row.ref, row.alt, row.condition, SCORER)
        return strength_of(cache.get(kh))

    cand["strength"] = cand.apply(fetch, axis=1)

    # pick example loci
    in_peak_loci = []
    out_peak_loci = []
    for (ct, cs), grp in cand.groupby(["celltype", "Credible_Set"]):
        top = grp.loc[grp["PIP"].idxmax()]
        key = (ct, top["chrom"], top["pos"])
        match = gs[(gs.label == 1) & (gs.celltype == ct)
                   & (gs.chrom == top["chrom"]) & (gs.pos == top["pos"])]
        if len(match) == 0:
            continue
        if bool(match.iloc[0].in_peak):
            in_peak_loci.append((grp["strength"].max(), ct, cs, top["strength"]))
        else:
            out_peak_loci.append((grp["strength"].max(), ct, cs, top["strength"]))

    def pick(loci, want_strong_causal=True):
        loci = sorted(loci, key=lambda x: -x[3] if want_strong_causal else x[3])
        return loci[0]

    (_, ct_a, cs_a, _) = pick(in_peak_loci, True)
    (_, ct_b, cs_b, _) = pick(out_peak_loci, True)

    panels = []
    for (ct, cs), tag in [((ct_a, cs_a), "a"), ((ct_b, cs_b), "b")]:
        grp = cand[(cand.celltype == ct) & (cand.Credible_Set == cs)].copy()
        a, b = grp["peak"].iloc[0].split(":")[1].split("-")
        center = (int(a) + int(b)) // 2
        grp["dist_kb"] = (grp["pos"] - center).abs() / 1000.0
        grp = grp.sort_values("PIP", ascending=False).head(10)
        mat = np.zeros((len(grp), 3))
        mat[:, 0] = grp["PIP"].to_numpy()
        mat[:, 1] = grp["strength"].to_numpy()
        mat[:, 2] = np.log1p(grp["dist_kb"].to_numpy())
        # minmax normalize per column
        for j in range(3):
            lo, hi = mat[:, j].min(), mat[:, j].max()
            mat[:, j] = (mat[:, j] - lo) / (hi - lo + 1e-12)
        panels.append((grp, mat, tag, center))

    fig, axes = plt.subplots(1, 2, figsize=(9, 3.2))
    for ax, (grp, mat, tag, center) in zip(axes, panels):
        im = ax.imshow(mat, aspect="auto", cmap="viridis", vmin=0, vmax=1)
        ax.set_xticks([0, 1, 2])
        ax.set_xticklabels(["PIP", "|AG2 score|", "log1p(dist, kb)"], fontsize=8)
        labels = [f"{r.chrom.split('chr')[1]}:{r.pos}" for r in grp.itertuples()]
        ax.set_yticks(range(len(labels)))
        ax.set_yticklabels(labels, fontsize=7)
        causal_idx = int(np.argmax(grp["PIP"].to_numpy()))
        ax.add_patch(plt.Rectangle((-0.5, causal_idx - 0.5), 3, 1,
                                   fill=False, edgecolor="red", lw=1.8))
        ax.set_title(f"({' + tag + '}) {grp.celltype.iloc[0]} "
                     f"peak center {center:,}", fontsize=8)
    fig.colorbar(im, ax=axes, shrink=0.8, label="min-max normalized")
    fig.tight_layout()
    out = os.path.join(RESULTS, "fig1_example_loci.svg")
    fig.savefig(out)
    print("saved", out)
    print("locus a:", ct_a, cs_a, "| locus b:", ct_b, cs_b)


if __name__ == "__main__":
    main()
