"""Batch-score all benchmark variants with the AlphaGenome 2 ATAC scorer.

Inputs: gold_standard.tsv + candidates.tsv (deduplicated by
chrom:pos:ref:alt:condition). Scorer = RECOMMENDED_VARIANT_SCORERS['ATAC']
(CenterMaskScorer, DIFF_LOG2_SUM), conditioned on each variant's mapped
cell-type condition. Results cached in SQLite+parquet (cellprior cache).
Concurrency: 8 threads, resume-safe.
"""
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

import pandas as pd

sys.path.insert(0, "/work/houhaiyang1/BGI/paper/AIphaGenome2/cellprior/src")
from cellprior.ag2_client import AG2Client, load_api_key  # noqa: E402
from cellprior.cache import ScoreCache, cache_key  # noqa: E402

DATA = "/work/houhaiyang1/BGI/paper/AIphaGenome2/benchmark/data"
KEY_FILE = "/work/houhaiyang1/BGI/paper/AIphaGenome2/api-key.txt"
CACHE_DB = os.path.join(DATA, "scores.db")
SCORER = "ATAC"
WORKERS = 8


def load_keys():
    gs = pd.read_csv(os.path.join(DATA, "gold_standard.tsv"), sep="\t")
    cand = pd.read_csv(os.path.join(DATA, "candidates.tsv"), sep="\t")
    cols = ["chrom", "pos", "ref", "alt", "condition"]
    merged = pd.concat([gs[cols], cand[cols]], ignore_index=True)
    merged = merged.drop_duplicates()
    print("unique variant-condition keys:", len(merged))
    return merged


def main():
    keys = load_keys()
    client = AG2Client(load_api_key(KEY_FILE))
    cache = ScoreCache(CACHE_DB)

    todo = []
    for row in keys.itertuples():
        kh = cache_key(row.chrom, row.pos, row.ref, row.alt,
                       row.condition, SCORER)
        if cache.get(kh) is None:
            todo.append((kh, row))

    print("to score:", len(todo), "of", len(keys))
    t0 = time.time()
    done = failed = 0

    def work(item):
        kh, row = item
        try:
            tidy = client.score(chrom=row.chrom, position=int(row.pos),
                                ref=row.ref, alt=row.alt,
                                condition=row.condition, scorer=SCORER)
            manifest = client.manifest()
            manifest["cellprior_version"] = "0.1.0"
            cache.put(kh, row.chrom, row.pos, row.ref, row.alt,
                      row.condition, SCORER, tidy, manifest)
            return (kh, True, None)
        except Exception as exc:  # noqa: BLE001
            return (kh, False, str(exc))

    with ThreadPoolExecutor(max_workers=WORKERS) as ex:
        futs = [ex.submit(work, it) for it in todo]
        for i, fut in enumerate(as_completed(futs), 1):
            kh, ok, err = fut.result()
            if ok:
                done += 1
            else:
                failed += 1
                print(f"[FAIL] {kh[:12]}... {err[:120]}")
            if i % 25 == 0:
                el = time.time() - t0
                rate = i / max(el, 1e-6)
                print(f"progress {i}/{len(todo)} done={done} fail={failed} "
                      f"elapsed={el:.0f}s rate={rate:.2f}/s")

    print(f"finished: done={done} failed={failed} "
          f"elapsed={time.time()-t0:.0f}s cache={cache.stats()}")


if __name__ == "__main__":
    main()
