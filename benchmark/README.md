# CellPrior benchmark

Reproducible evaluation of CellPrior (AG2-derived fine-mapping priors) against TenK10K single-cell caQTLs. Every number in the companion Application Note comes from the fixed scoring run archived here.

## Data sources

| Item | Source | License |
|---|---|---|
| TenK10K Phase 1 SuSiE fine-mapping tables (26 PBMC immune cell types) | Hugging Face dataset `anglixue/TenK10K_multiome` | CC-BY-4.0 |
| Reference paper | Xue et al., medRxiv 2025, doi:10.1101/2025.08.27.25334533 | preprint |
| Score archives (variant-local / peak-centric) | AG2 API queries 2026-12-04 / 2026-12-07 (client `alphagenome` 2.0.0) | see ZENODO_ARCHIVE.md |
| Conservation annotations (optional) | UCSC phyloP100way / phastCons100way (hg38) | UCSC |

The gold standard (`data/gold_standard.tsv`, 168 causal + 166 matched negatives) and the score caches (`data/scores.db`, `data/peak_scores.db`) are **large** and are therefore not stored in Git; they are part of the Zenodo archive (see [ZENODO_ARCHIVE.md](ZENODO_ARCHIVE.md)). Small, human-readable products are committed under `results/`.

## Reproduce

```bash
pip install cellprior            # from the repository root
cd benchmark

# 1. Gold standard and candidate sets
python scripts/build_gold_standard.py

# 2. AG2 scoring (or reuse the archived scores.db instead of re-scoring)
python scripts/score_variants.py --key-file /path/to/key

# 3-5. Metrics, bootstrap CIs, distance baseline
python scripts/metrics.py
python scripts/boot_ci.py          # 2,000 resamples, seed 20261207
python scripts/distance_prior.py

# 6. Peak-centric control (rate-limit friendly: single worker + spacing + fuse)
python scripts/peak_centric.py

# 7. Optional conservation baseline (needs local bigWig download)
python scripts/conservation_prior.py
```

Requires an AlphaGenome API key (non-commercial) for step 2 only; all later steps read the archived score caches, so they run without new API credits.

## Pinned archives

| Archive | SHA-256 |
|---|---|
| `data/scores.db` + `data/cache_store/` (variant-local, 1,555 keys) | `82d9536e13e956a6574b76d1765af92226254d326fbb981d06d752534f058bd0` |
| `data/peak_scores.db` (peak-centric, 332 keys) | `c74a991ff895c3ebeebfe06c3c46ae13a7c2ce33b53531e62bdfdc1bccd18b73` |

## Key results (all intervals are bootstrap 95% CIs)

- Top-1 hit rate (150 loci): CellPrior 40.7% [33.3, 48.7] vs distance-to-peak 91.3% vs chance 12.1%.
- AUROC in-peak (20 variants): 0.890 [0.710, 1.000] vs distance 0.515 vs chance 0.5 — AG2's unique value.
- AUROC out-of-peak (314 variants): 0.468 [0.404, 0.533] — no distal signal.
- Peak-centric re-scoring does not rescue out-of-peak signal (0.446 [0.386, 0.508], 142 pairs); in-peak stays strong (0.850 [0.600, 1.000]).
- Full Table 1 appears in the companion Application Note.

## Archive & submission checklist

See [ZENODO_ARCHIVE.md](ZENODO_ARCHIVE.md) for the exact file list, hashes, and the upload procedure; the DOI placeholder (`<doi>`) in the manuscript is filled after the Zenodo upload.
