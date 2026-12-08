"""End-to-end example: score the GLB1L variant with CellPrior.

Mirrors the verified reference run (ag2_example/run_ag2_real.py) but goes
through the cellprior package, exercising client + cache + prior + export.

    export ALPHA_GENOME_API_KEY="<your-key>"
    python examples/score_glb1l.py --cache /tmp/cellprior.db
"""
from __future__ import annotations

import argparse
import os
import tempfile

import pandas as pd

from cellprior.ag2_client import AG2Client, load_api_key
from cellprior.cache import ScoreCache, cache_key
from cellprior.export import export
from cellprior.priors import build_prior_table, variant_strength

CONDITION = "UBERON:0000178_CL:0001054"  # blood CD14+ monocyte


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", default=os.path.join(tempfile.gettempdir(), "cellprior.db"))
    ap.add_argument("--key-file", default=None)
    args = ap.parse_args()

    client = AG2Client(load_api_key(args.key_file))
    cache = ScoreCache(args.cache)

    variant = dict(chrom="chr2", position=219243701, ref="C", alt="T")
    kh = cache_key(variant["chrom"], variant["position"], variant["ref"],
                   variant["alt"], CONDITION, "RNA_SEQ")
    tidy = cache.get(kh)
    if tidy is None:
        tidy = client.score(condition=CONDITION, scorer="RNA_SEQ", **variant)
        cache.put(kh, variant["chrom"], variant["position"], variant["ref"],
                  variant["alt"], CONDITION, "RNA_SEQ", tidy, client.manifest())

    strength = variant_strength(tidy)
    glb = tidy[tidy.gene_name.str.contains("GLB1L", na=False)]
    print("GLB1L rows:")
    print(glb.to_string(index=False))
    print(f"\nvariant strength (max |raw_score|): {strength:.4f}")

    rows = pd.DataFrame([variant])
    prior_table = build_prior_table(rows, {f"{variant['chrom']}:{variant['position']}:{variant['ref']}:{variant['alt']}": strength})
    export(prior_table, "json", "glb1l_prior.json")
    print("\nprior exported -> glb1l_prior.json")


if __name__ == "__main__":
    main()
