"""Build the caQTL gold standard for the CellPrior benchmark (v2).

Source: TenK10K Phase 1 SuSiE fine-mapped caQTLs (anglixue/TenK10K_multiome,
CC-BY-4.0). Credible_Set numbers each fine-mapped locus (peak x celltype);
the causal variant = highest PIP in the locus.

Outputs:
  gold_standard.tsv  positives (top-PIP per locus, PIP tier kept) + 1:1
                     distance-matched negatives (same celltype, same
                     in/out-of-peak stratum, nearest distance to peak center)
  candidates.tsv     top-10 variants by PIP per locus (ranking demo)
"""
import glob
import os

import numpy as np
import pandas as pd

DATA = "/work/houhaiyang1/BGI/paper/AIphaGenome2/benchmark/data"
CSV_DIR = os.path.join(DATA, "caqtl_susie", "all_celltypes_caQTL_susie_annotated")
COND = pd.read_csv(os.path.join(DATA, "conditions_all.tsv"), sep="\t")

CT2COND = {
    "CD14_Mono": "UBERON:0000178_CL:0001054",
    "CD16_Mono": "UBERON:0000178_CL:0002396",
    "CD4_Naive": "UBERON:0000178_CL:0000895",
    "CD4_TCM": "UBERON:0000178_CL:0000904",
    "CD4_TEM": "UBERON:0000178_CL:0000905",
    "CD4_CTL": "UBERON:0000178_CL:0000934",
    "CD4_Proliferating": "UBERON:0000178_CL:0000624",
    "CD8_Naive": "UBERON:0000178_CL:0000900",
    "CD8_TCM": "UBERON:0000178_CL:0000907",
    "CD8_TEM": "UBERON:0000178_CL:0000913",
    "B_naive": "UBERON:0000178_CL:0000788",
    "B_memory": "UBERON:0000178_CL:0000787",
    "B_intermediate": "UBERON:0000178_CL:0000236",
    "NK": "UBERON:0000178_CL:0000623",
    "NK_CD56bright": "UBERON:0000178_CL:0000623",
    "NK_Proliferating": "UBERON:0000178_CL:0000623",
    "Treg": "UBERON:0000178_CL:0000792",
    "MAIT": "UBERON:0000178_CL:0000940",
    "gdT": "UBERON:0000178_CL:0000798",
    "dnT": "UBERON:0000178_CL:0002489",
    "cDC1": "UBERON:0000178_CL:0002394",
    "cDC2": "UBERON:0000178_CL:0002399",
    "pDC": "UBERON:0000178_CL:0000784",
    "ASDC": "UBERON:0000178_CL:0017009",
    "Plasmablast": "UBERON:0000178_CL:0000980",
    "HSPC": "UBERON:0000178_CL:0011026",
}


def parse_snp(s: str):
    chrom, pos, ref, alt = s.split(":")
    return f"chr{chrom}", int(pos), ref, alt


def peak_bounds(peak: str):
    a, b = peak.split(":")[1].split("-")
    return int(a), int(b)


def main():
    parts = []
    for f in sorted(glob.glob(os.path.join(CSV_DIR, "*_susie_annotated.csv"))):
        ct = os.path.basename(f).replace("_susie_annotated.csv", "")
        df = pd.read_csv(f)
        df["celltype"] = ct
        parts.append(df)
    all_rows = pd.concat(parts, ignore_index=True)
    parsed = all_rows["SNP"].apply(parse_snp)
    all_rows["chrom"] = [p[0] for p in parsed]
    all_rows["pos"] = [p[1] for p in parsed]
    all_rows["ref"] = [p[2] for p in parsed]
    all_rows["alt"] = [p[3] for p in parsed]
    bounds = all_rows["peak"].apply(peak_bounds)
    all_rows["peak_start"] = [b[0] for b in bounds]
    all_rows["peak_end"] = [b[1] for b in bounds]
    all_rows["peak_center"] = (all_rows["peak_start"] + all_rows["peak_end"]) // 2
    all_rows["dist_center"] = (all_rows["pos"] - all_rows["peak_center"]).abs()
    all_rows["in_peak"] = ((all_rows["pos"] >= all_rows["peak_start"])
                           & (all_rows["pos"] <= all_rows["peak_end"]))
    avail = set(COND["condition"])
    missing = {ct: c for ct, c in CT2COND.items() if c not in avail}
    if missing:
        raise SystemExit(f"MISSING conditions: {missing}")
    all_rows["condition"] = all_rows["celltype"].map(CT2COND)

    # causal = top PIP per locus
    pos = all_rows.sort_values("PIP", ascending=False).drop_duplicates(
        subset=["celltype", "Credible_Set"])
    print("loci (positives):", len(pos))

    # negative pool
    neg_pool = all_rows[(all_rows["PIP"] < 0.01)
                        & (all_rows["pval_nominal"] > 1e-3)].copy()
    pos_snps = set(pos["SNP"])
    neg_pool = neg_pool[~neg_pool["SNP"].isin(pos_snps)]
    print("negative pool:", len(neg_pool))

    matched = []
    used = set()
    for (ct, in_peak), grp in pos.groupby(["celltype", "in_peak"]):
        pool = neg_pool[(neg_pool["celltype"] == ct)
                        & (neg_pool["in_peak"] == in_peak)].copy()
        for _, p in grp.iterrows():
            cand = pool[~pool["SNP"].isin(used)]
            if len(cand) == 0:
                continue
            cand = cand.iloc[(cand["dist_center"] - p["dist_center"]).abs()
                             .argsort()[:1]]
            best = cand.iloc[0]
            used.add(best["SNP"])
            matched.append(best)
    neg = pd.DataFrame(matched)
    print("matched negatives:", len(neg))

    cols = ["celltype", "condition", "peak", "chrom", "pos", "ref", "alt",
            "dist_center", "PIP", "in_peak"]
    gs_pos = pos[cols].copy()
    gs_pos["label"] = 1
    gs_neg = neg[cols].copy()
    gs_neg["label"] = 0
    gs = pd.concat([gs_pos, gs_neg], ignore_index=True)
    gs.to_csv(os.path.join(DATA, "gold_standard.tsv"), sep="\t", index=False)
    print("gold_standard.tsv:", len(gs), "rows; pos:", (gs.label == 1).sum(),
          "neg:", (gs.label == 0).sum(),
          "high-confidence pos (PIP>0.9):", (gs_pos.PIP > 0.9).sum())

    # top-10 candidates per locus (ranking demo)
    cand = (all_rows.sort_values("PIP", ascending=False)
            .groupby(["celltype", "Credible_Set"], sort=False)
            .head(10).copy())
    cand = cand[["celltype", "condition", "peak", "Credible_Set", "chrom",
                 "pos", "ref", "alt", "PIP"]]
    cand.to_csv(os.path.join(DATA, "candidates.tsv"), sep="\t", index=False)
    print("candidates.tsv:", len(cand), "rows,",
          cand.groupby(["celltype", "Credible_Set"]).ngroups, "loci")


if __name__ == "__main__":
    main()
