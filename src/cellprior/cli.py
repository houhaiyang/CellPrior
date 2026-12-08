"""Command-line interface.

Subcommands:
  conditions  dump supported cell-type conditions to a TSV
  score       batch-score variants in a TSV (chrom/pos/ref/alt), cached
  prior       aggregate cached scores into a prior table
  export      write a prior table in susie/json/tsv format
"""
from __future__ import annotations

import argparse
import os

import pandas as pd

from . import __version__
from .ag2_client import AG2Client, load_api_key
from .cache import ScoreCache, cache_key
from .export import export
from .priors import build_prior_table, variant_strength


def _client(args) -> AG2Client:
    key = load_api_key(args.key_file)
    return AG2Client(key)


def cmd_conditions(args):
    client = _client(args)
    cond = client.conditions()
    cond.to_csv(args.out, sep="\t", index=False, encoding="utf-8")
    print(f"wrote {len(cond)} conditions -> {args.out}")


def cmd_score(args):
    client = _client(args)
    cache = ScoreCache(args.cache)
    variants = pd.read_csv(args.variants, sep="\t")
    required = {"chrom", "pos", "ref", "alt"}
    missing = required - set(variants.columns)
    if missing:
        raise SystemExit(f"variants table missing columns: {sorted(missing)}")
    os.makedirs(args.out, exist_ok=True)
    n_hit = n_miss = 0
    for row in variants.itertuples():
        kh = cache_key(row.chrom, row.pos, row.ref, row.alt,
                       args.condition, args.scorer)
        tidy = cache.get(kh)
        if tidy is None:
            tidy = client.score(
                chrom=row.chrom, position=int(row.pos),
                ref=row.ref, alt=row.alt,
                condition=args.condition, scorer=args.scorer,
            )
            manifest = client.manifest()
            manifest["cellprior_version"] = __version__
            cache.put(kh, row.chrom, row.pos, row.ref, row.alt,
                      args.condition, args.scorer, tidy, manifest)
            n_miss += 1
        else:
            n_hit += 1
        tidy.to_csv(os.path.join(args.out, f"{kh}.csv"), index=False,
                    encoding="utf-8")
    print(f"scored {n_miss} new, {n_hit} from cache; cache stats: {cache.stats()}")


def cmd_prior(args):
    import glob

    cache = ScoreCache(args.cache)
    variants = pd.read_csv(args.variants, sep="\t")
    strengths: dict[str, float] = {}
    for row in variants.itertuples():
        kh = cache_key(row.chrom, row.pos, row.ref, row.alt,
                       args.condition, args.scorer)
        tidy = cache.get(kh)
        if tidy is None:
            raise SystemExit(
                f"no cached score for {row.chrom}:{row.pos}; run 'score' first"
            )
        key = f"{row.chrom}:{row.pos}:{row.ref}:{row.alt}"
        strengths[key] = variant_strength(tidy, args.target_genes, args.aggregation)
    prior_table = build_prior_table(variants, strengths, method=args.method)
    prior_table.to_csv(args.out, sep="\t", index=False, encoding="utf-8")
    print(f"wrote {len(prior_table)} rows -> {args.out}")
    print(prior_table[["chrom", "pos", "ref", "alt", "prior"]].head().to_string())


def cmd_export(args):
    prior_table = pd.read_csv(args.prior, sep="\t")
    export(prior_table, args.format, args.out)
    print(f"wrote {args.format} -> {args.out}")


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="cellprior", description=__doc__)
    p.add_argument("--version", action="version", version=__version__)
    p.add_argument("--key-file", default=None,
                   help="path to a file containing the AlphaGenome API key")
    sub = p.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("conditions", help="dump supported conditions")
    s.add_argument("--out", default="conditions.tsv")
    s.set_defaults(fn=cmd_conditions)

    s = sub.add_parser("score", help="batch-score variants (cached)")
    s.add_argument("--variants", required=True)
    s.add_argument("--condition", required=True)
    s.add_argument("--scorer", default="RNA_SEQ")
    s.add_argument("--cache", required=True)
    s.add_argument("--out", required=True)
    s.set_defaults(fn=cmd_score)

    s = sub.add_parser("prior", help="aggregate scores into priors")
    s.add_argument("--variants", required=True)
    s.add_argument("--condition", required=True)
    s.add_argument("--scorer", default="RNA_SEQ")
    s.add_argument("--cache", required=True)
    s.add_argument("--out", required=True)
    s.add_argument("--aggregation", default="max_abs")
    s.add_argument("--method", default="rank")
    s.add_argument("--target-genes", nargs="*", default=None)
    s.set_defaults(fn=cmd_prior)

    s = sub.add_parser("export", help="export priors")
    s.add_argument("--prior", required=True)
    s.add_argument("--format", choices=["susie", "json", "tsv"], default="susie")
    s.add_argument("--out", required=True)
    s.set_defaults(fn=cmd_export)

    return p


def main(argv=None):
    args = build_parser().parse_args(argv)
    args.fn(args)


if __name__ == "__main__":
    main()
