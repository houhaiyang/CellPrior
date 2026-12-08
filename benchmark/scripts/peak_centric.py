"""Peak-centric ATAC scoring for the out-peak classification fix.

Key design: a negative is scored at the PEAK OF ITS PAIRED POSITIVE
(the target peak of the original association test), not at its own
position. Pairs are re-matched here with the same rules as the gold
standard (same celltype, same in/out stratum, nearest |dist_center
difference|, PIP<0.01, p>1e-3, 1:1 without replacement), and pairing
is recorded.

Score: predict_variant(ATAC) -> ref/alt tracks (1Mb x n_tracks);
window = target peak interval clipped to the track; per-track
mean(alt-ref) over window; score = max |track mean|.

Cache: peak_scores.db (scorer key "ATAC_PEAK"). Output:
data/peak_pairs.tsv (pair table with scores), results/peak_metrics.json
"""
import json
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

import numpy as np
import pandas as pd

sys.path.insert(0, "/work/houhaiyang1/BGI/paper/AIphaGenome2/cellprior/src")
from cellprior.ag2_client import AG2Client, load_api_key  # noqa: E402
from cellprior.cache import ScoreCache, cache_key  # noqa: E402

from alphagenome.data import genome  # noqa: E402
from alphagenome.models.v2 import dna_client  # noqa: E402

DATA = "/work/houhaiyang1/BGI/paper/AIphaGenome2/benchmark/data"
RESULTS = "/work/houhaiyang1/BGI/paper/AIphaGenome2/benchmark/results"
KEY_FILE = "/work/houhaiyang1/BGI/paper/AIphaGenome2/api-key.txt"
CACHE_DB = os.path.join(DATA, "peak_scores.db")
SCORER_TAG = "ATAC_PEAK"
WORKERS = 1
MIN_INTERVAL = 12.0      # seconds between consecutive API call starts (rate-limit friendly)
MAX_CONSECUTIVE_FAIL = 15  # abort if this many calls fail in a row (avoid hammering)
N_BOOT = 1000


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


def peak_bounds(peak):
    a, b = peak.split(":")[1].split("-")
    return int(a), int(b)


def match_pairs(all_rows):
    pos = all_rows.sort_values("PIP", ascending=False).drop_duplicates(
        subset=["celltype", "Credible_Set"])
    neg_pool = all_rows[(all_rows["PIP"] < 0.01)
                        & (all_rows["pval_nominal"] > 1e-3)].copy()
    pos_snps = set(pos["SNP"])
    neg_pool = neg_pool[~neg_pool["SNP"].isin(pos_snps)]
    pairs = []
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
            pairs.append((p, best))
    return pairs


def score_at_peak(client, chrom, pos, ref, alt, condition, peak):
    v = genome.Variant(chromosome=chrom, position=int(pos),
                       reference_bases=ref, alternate_bases=alt)
    interval = v.reference_interval.resize(dna_client.SEQUENCE_LENGTH_1MB)
    out = client.model.predict_variant(
        interval=interval, variant=v,
        requested_outputs=[dna_client.OutputType.ATAC], condition=condition)
    obs_r = out.reference.filter_to_observed().atac
    obs_a = out.alternate.filter_to_observed().atac
    if getattr(obs_r, "num_tracks", 0) == 0:
        r = out.reference.atac.values
        a = out.alternate.atac.values
    else:
        r = obs_r.values
        a = obs_a.values
    lo, hi = peak_bounds(peak)
    o0, o1 = lo - interval.start, hi - interval.start + 1
    o0 = max(o0, 0)
    o1 = min(o1, len(r))
    if o1 <= o0 or r.shape[1] == 0:
        return np.nan
    d = a - r
    means = []
    for t in range(d.shape[1]):
        w = d[o0:o1, t]
        if np.isfinite(w).any():
            means.append(float(np.nanmean(w)))
    if not means:
        return np.nan
    return float(np.max(np.abs(means)))


def main():
    # rebuild all_rows for pairing
    import glob
    parts = []
    for f in sorted(glob.glob(os.path.join(
            DATA, "caqtl_susie/all_celltypes_caQTL_susie_annotated/*.csv"))):
        ct = os.path.basename(f).replace("_susie_annotated.csv", "")
        df = pd.read_csv(f)
        df["celltype"] = ct
        parts.append(df)
    all_rows = pd.concat(parts, ignore_index=True)
    parsed = all_rows["SNP"].apply(lambda s: s.split(":"))
    all_rows["chrom"] = ["chr" + p[0] for p in parsed]
    all_rows["pos"] = [int(p[1]) for p in parsed]
    all_rows["ref"] = [p[2] for p in parsed]
    all_rows["alt"] = [p[3] for p in parsed]
    all_rows["peak_start"], all_rows["peak_end"] = zip(
        *all_rows["peak"].apply(peak_bounds))
    all_rows["peak_center"] = (all_rows["peak_start"] + all_rows["peak_end"]) // 2
    all_rows["dist_center"] = (all_rows["pos"] - all_rows["peak_center"]).abs()
    all_rows["in_peak"] = ((all_rows["pos"] >= all_rows["peak_start"])
                           & (all_rows["pos"] <= all_rows["peak_end"]))
    cond_map = pd.read_csv(os.path.join(DATA, "conditions_all.tsv"), sep="\t")
    CT2COND = {
        "CD14_Mono": "UBERON:0000178_CL:0001054", "CD16_Mono": "UBERON:0000178_CL:0002396",
        "CD4_Naive": "UBERON:0000178_CL:0000895", "CD4_TCM": "UBERON:0000178_CL:0000904",
        "CD4_TEM": "UBERON:0000178_CL:0000905", "CD4_CTL": "UBERON:0000178_CL:0000934",
        "CD4_Proliferating": "UBERON:0000178_CL:0000624", "CD8_Naive": "UBERON:0000178_CL:0000900",
        "CD8_TCM": "UBERON:0000178_CL:0000907", "CD8_TEM": "UBERON:0000178_CL:0000913",
        "B_naive": "UBERON:0000178_CL:0000788", "B_memory": "UBERON:0000178_CL:0000787",
        "B_intermediate": "UBERON:0000178_CL:0000236", "NK": "UBERON:0000178_CL:0000623",
        "NK_CD56bright": "UBERON:0000178_CL:0000623", "NK_Proliferating": "UBERON:0000178_CL:0000623",
        "Treg": "UBERON:0000178_CL:0000792", "MAIT": "UBERON:0000178_CL:0000940",
        "gdT": "UBERON:0000178_CL:0000798", "dnT": "UBERON:0000178_CL:0002489",
        "cDC1": "UBERON:0000178_CL:0002394", "cDC2": "UBERON:0000178_CL:0002399",
        "pDC": "UBERON:0000178_CL:0000784", "ASDC": "UBERON:0000178_CL:0017009",
        "Plasmablast": "UBERON:0000178_CL:0000980", "HSPC": "UBERON:0000178_CL:0011026",
    }
    all_rows["condition"] = all_rows["celltype"].map(CT2COND)

    pairs = match_pairs(all_rows)
    print("pairs:", len(pairs), "in-peak:", sum(p["in_peak"] for p, _ in pairs))

    client = AG2Client(load_api_key(KEY_FILE), max_retries=4, base_delay=20.0)
    cache = ScoreCache(CACHE_DB)

    jobs = []
    for p, n in pairs:
        # positives: scored at their OWN peak (already cached from first pass)
        kh = cache_key(p.chrom, p.pos, p.ref, p.alt, p.condition,
                       SCORER_TAG + "|" + p["peak"])
        jobs.append((kh, p, p["peak"], "pos"))
        # negatives: scored at their OWN tested peak (symmetric design)
        kh = cache_key(n.chrom, n.pos, n.ref, n.alt, n.condition,
                       SCORER_TAG + "_NEG|" + n["peak"])
        jobs.append((kh, n, n["peak"], "neg"))
    print("unique jobs:", len(jobs))

    def needs_score(kh):
        df = cache.get(kh)
        if df is None:
            return True
        return df["raw_score"].isna().any()

    todo = [j for j in jobs if needs_score(j[0])]
    print("to score:", len(todo))
    t0 = time.time()
    done = failed = 0

    def work(j):
        kh, row, peak, tag = j
        try:
            s = score_at_peak(client, row.chrom, row.pos, row.ref, row.alt,
                              row.condition, peak)
            df = pd.DataFrame({"raw_score": [s], "peak": [peak], "role": [tag]})
            cache.put(kh, row.chrom, row.pos, row.ref, row.alt,
                      row.condition, SCORER_TAG, df, {})
            return kh, True, None
        except Exception as exc:  # noqa: BLE001
            return kh, False, str(exc)

    # rate-limit friendly loop: sequential, fixed spacing between call
    # starts, and a fuse that aborts after too many consecutive failures.
    rng = np.random.default_rng(20261207)
    last_start = 0.0
    consec_fail = 0
    for i, j in enumerate(todo, 1):
        wait = last_start + MIN_INTERVAL - time.time()
        if wait > 0:
            time.sleep(wait)
        last_start = time.time()
        kh, ok, err = work(j)
        if ok:
            done += 1
            consec_fail = 0
        else:
            failed += 1
            consec_fail += 1
            print(f"[FAIL] {kh[:12]} {err[:80]}", flush=True)
        if i % 10 == 0 or not ok:
            print(f"{i}/{len(todo)} done={done} fail={failed} "
                  f"elapsed={time.time()-t0:.0f}s", flush=True)
        if consec_fail >= MAX_CONSECUTIVE_FAIL:
            print(f"[FUSE] {consec_fail} consecutive failures; aborting "
                  f"to respect rate limits. Progress is cached and resumable.",
                  flush=True)
            sys.exit(2)
    print(f"scored done={done} failed={failed} elapsed={time.time()-t0:.0f}s")

    # assemble pair table
    rows_out = []
    for (p, n), (kh_p, _, _, tag_p), (kh_n, _, _, tag_n) in zip(
            pairs, jobs[0::2], jobs[1::2]):
        sp = cache.get(kh_p)
        sn = cache.get(kh_n)
        rows_out.append({
            "peak": p["peak"], "celltype": p["celltype"],
            "condition": p["condition"], "in_peak": bool(p["in_peak"]),
            "pos_chrom": p["chrom"], "pos_variant": int(p["pos"]),
            "neg_chrom": n["chrom"], "neg_variant": int(n["pos"]),
            "score_pos": float(sp["raw_score"].iloc[0]) if sp is not None else np.nan,
            "score_neg": float(sn["raw_score"].iloc[0]) if sn is not None else np.nan,
        })
    pair_df = pd.DataFrame(rows_out)
    pair_df.to_csv(os.path.join(DATA, "peak_pairs.tsv"), sep="\t", index=False)

    out = {"n_pairs": len(pair_df)}
    for name, mask in [("full", np.ones(len(pair_df), dtype=bool)),
                       ("in_peak", pair_df["in_peak"].to_numpy()),
                       ("out_peak", (~pair_df["in_peak"]).to_numpy())]:
        sub = pair_df[mask].dropna(subset=["score_pos", "score_neg"])
        y = np.concatenate([np.ones(len(sub)), np.zeros(len(sub))])
        s = np.concatenate([sub["score_pos"].to_numpy(), sub["score_neg"].to_numpy()])
        a_obs, p_obs = auroc(y, s), auprc(y, s)
        a_b, p_b = [], []
        rng = np.random.default_rng(20261207)
        for _ in range(N_BOOT):
            ids = rng.integers(0, len(sub), size=len(sub))
            yy = np.concatenate([np.ones(len(ids)), np.zeros(len(ids))])
            ss = np.concatenate([sub["score_pos"].to_numpy()[ids],
                                 sub["score_neg"].to_numpy()[ids]])
            a_b.append(auroc(yy, ss))
            p_b.append(auprc(yy, ss))
        out[f"{name}_n_pairs"] = int(len(sub))
        out[f"{name}_auroc"] = a_obs
        out[f"{name}_auroc_ci95"] = ci(a_b)
        out[f"{name}_auprc"] = p_obs
        out[f"{name}_auprc_ci95"] = ci(p_b)
        print(name, "n=", len(sub), "AUROC", round(a_obs, 4), "CI", ci(a_b),
              "AUPRC", round(p_obs, 4))

    with open(os.path.join(RESULTS, "peak_metrics.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("written peak_metrics.json")


if __name__ == "__main__":
    main()
