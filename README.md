# CellPrior

Cell-type-resolved fine-mapping priors from the AlphaGenome 2.

![CellPrior pipeline overview](figs/docs_overview.png)

Fine-mapping at GWAS loci is limited by linkage disequilibrium: dozens of correlated variants are statistically indistinguishable. **CellPrior** converts cell-type-conditioned variant effect scores from the [AlphaGenome 2](https://deepmind.google/blog/alphagenome-2-deciphering-how-cells-read-dna-to-better-understand-disease/) (AG2) API into per-variant, per-cell-type **rank-normalized fine-mapping priors**, and exports them in **SuSiE / FINEMAP-ready formats** to break the tie.

On TenK10K single-cell caQTLs, AG2 priors discriminate causal from matched non-causal variants **inside accessibility peaks (AUROC 0.890)** where a plain distance-to-peak prior is uninformative (0.515). The companion manuscript is a *Bioinformatics* Application Note (submitted).

## Highlights

- **Zero-GPU, pure-API workflow** — no model weights, no accelerator; the model runs on AlphaGenome's servers.
- **Local, resumable score cache** — SQLite + parquet keyed by `(chrom, pos, ref, alt, condition, scorer)`; interrupted batch runs continue without re-spending API quota.
- **Rate-limit-friendly scheduling** — single worker, ≥12 s spacing, exponential backoff (20 s base), circuit-breaker after 15 consecutive failures.
- **Score-scale-agnostic priors** — rank normalization `prior_i = (r_i + 1) / Σ_j (r_j + 1)` is invariant to monotone rescaling of raw model scores and yields a proper probability vector with a hard floor on the weakest candidate.
- **SuSiE / FINEMAP-ready export** — `prior_weights` JSON (per credible set), long TSV, and wide matrix; drop-in replacement for the uniform prior in `susieR`.
- **Reproducible benchmark** — fixed scoring run, SHA-256-pinned score archives, bootstrap 95% CIs (2,000 resamples, seed 20261207).

## Install

```bash
git clone https://github.com/houhaiyang/CellPrior.git
cd CellPrior
pip install .
```

Requires Python ≥ 3.10 and a free AlphaGenome API key (non-commercial research use). The `alphagenome` client (≥ 2.0.0) is installed automatically.

## Quickstart

```bash
export ALPHA_GENOME_API_KEY="<your-key>"

# 1. Discover cell-type conditions
cellprior conditions --out conditions.tsv

# 2. Batch-score variants (chrom/pos/ref/alt TSV); cached and resumable
cellprior score \
    --variants variants.tsv \
    --condition UBERON:0000178_CL:0001054 \
    --cache cache.db \
    --out scores/

# 3. Aggregate scores into per-locus rank-normalized priors
cellprior prior \
    --scores scores/ \
    --loci loci.tsv \
    --out priors.tsv

# 4. Export in SuSiE / JSON / TSV format
cellprior export \
    --priors priors.tsv \
    --format prior_weights \
    --out priors_susie.json
```

Run `cellprior <subcommand> --help` for the full option set. A worked example (scoring GLB1L variants in blood CD14+ monocytes) is in [`examples/score_glb1l.py`](examples/score_glb1l.py) with the expected output in [`examples/output/glb1l_prior.json`](examples/output/glb1l_prior.json).

## How it works

1. **Score.** Each variant is sent to the AG2 ATAC scorer (`CenterMaskScorer`, 501 bp mask, `DIFF_LOG2_SUM`) in 1 Mb sequence context under a cell-state condition. The API returns a tidy table with one row per (gene, track) and `raw_score = log2(ALT/REF)`.
2. **Collapse.** The table is folded into one strength scalar per variant: `max |raw_score|` across genes and tracks (`sum_abs` and target-gene aggregation are optional).
3. **Normalize.** Within each locus, strengths become rank-normalized priors that sum to one.
4. **Export.** Priors are written in `susieR` `prior_weights` format, a long TSV, or a wide matrix.

Cell-type labels are mapped to AG2 composite conditions (e.g. blood CD14+ monocyte → `UBERON:0000178_CL:0001054`) by text matching; the 26-type map used in the benchmark is released as [`benchmark/results/S1_celltype_condition_map.tsv`](benchmark/results/S1_celltype_condition_map.tsv).

## Benchmark

The benchmark evaluates AG2-derived priors against SuSiE fine-mapped single-cell caQTLs from the TenK10K Phase 1 study (26 PBMC immune cell types; 168 causal + 166 matched negative variants; 150 loci with ≥2 candidates), with **random** and **distance-to-peak** baselines. Table 1 below is identical to Table 1 of the companion Application Note; brackets are bootstrap 95% CIs (2,000 resamples, seed 20261207).

| Metric | CellPrior (AG2) | Distance-to-peak | Random/chance |
|---|---|---|---|
| **Ranking (within-locus)** | | | |
| Top-1 hit rate (150 loci) | 40.7% [33.3, 48.7] | 91.3% | 12.1% (mean 1/k) |
| Top-3 hit rate (150 loci) | 64.0% [56.7, 71.3] | 98.0% | 35.3% (mean min(k,3)/k) |
| Top-1, causal in-peak (10 loci) | 90.0% | 100.0% | 10.0% |
| Top-1, causal out-of-peak (140 loci) | 37.1% | 90.7% | 12.3% |
| Mean causal rank percentile (lower is better) | 0.372 | 0.141 | 0.5 |
| **Classification (causal vs matched)** | | | |
| AUROC, in-peak (20 variants) | 0.890 [0.710, 1.000] | 0.515 | 0.5 |
| AUROC, out-of-peak (314 variants) | 0.468 [0.404, 0.533] | 0.499 | 0.5 |
| AUROC, all pairs (334 variants) | 0.484 [0.421, 0.546] | 0.499 | 0.5 |
| AUROC, peak-centric, out-of-peak (142 pairs) | 0.446 [0.386, 0.508] | --- | 0.5 |
| AUROC, peak-centric, in-peak (10 pairs) | 0.850 [0.600, 1.000] | --- | 0.5 |
| AUROC, high-confidence subset (141 causal) | 0.500 | --- | 0.5 |
| AUPRC, in-peak | 0.924 | 0.607 | 0.500 (positive rate) |
| AUPRC, all pairs | 0.517 | 0.509 | 0.503 (positive rate) |

Notes: chance baselines are mean(1/k) for Top-1, mean(min(k,3)/k) for Top-3, 0.5 for AUROC and rank percentile, and the positive rate for AUPRC; for the in-peak/out-of-peak Top-1 rows the chance value is the stratum-specific mean(1/k). The distance prior has no peak-centric counterpart (`---`), and the high-confidence subset's negatives are distance-matched, so a distance classifier is uninformative by construction (0.499 on all pairs). All numbers come from one fixed scoring run (client `alphagenome` 2.0.0), archived with SHA-256.

**Positioning.** AG2 scores **discriminate causal from matched non-causal variants inside accessibility peaks** (AUROC 0.890), where a distance prior cannot (0.515). As a *within-locus ranking* prior, however, they are dominated by a plain distance-to-peak baseline (40.7% vs 91.3%), and **out-of-peak signal is absent** (0.468); peak-centric re-scoring does not recover it (0.446). Scores should therefore be used as within-locus relative ranks for in-peak variants, not as absolute cross-locus evidence (all-pairs AUROC 0.484, AUPRC 0.517 vs 0.503 baseline).

See [`benchmark/README.md`](benchmark/README.md) for data sources, the script order to reproduce every number, and the data-archiving checklist (GitCode Datasets).

## Repository layout

```
.
├── src/cellprior/          # package (client, cache, priors, export, CLI)
├── tests/                  # pytest suite
├── examples/               # worked GLB1L example
├── benchmark/              # gold standard, scripts, results, data-archive checklist
├── figs/docs_overview.png  # pipeline schematic (embedded in this README)
├── pyproject.toml
├── LICENSE                 # MIT
└── CITATION.cff
```

## Citing

```bibtex
@article{hou2026cellprior,
  title = {CellPrior: cell-type-conditioned AlphaGenome 2 scores as fine-mapping priors},
  author = {Hou, Haiyang and Fang, Shuangsang and Cao, Lei},
  journal = {Bioinformatics},
  year = {2026},
  note = {Application Note; submitted}
}
```

A machine-readable [`CITATION.cff`](CITATION.cff) is included.

## License

MIT. Scoring requires an AlphaGenome API key under AlphaGenome's non-commercial research terms; raw scores are model units and are released for ranking use only.

## AI-use disclosure

CellPrior *uses* AlphaGenome 2, a machine-learning model, as its scoring engine; the model's outputs are treated as ranking evidence, not as ground truth. All benchmark numbers were computed deterministically from a fixed, version-pinned scoring run (client `alphagenome` 2.0.0, queries 2026-12-04/12-07).
