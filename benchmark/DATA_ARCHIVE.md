# CellPrior Benchmark - data archiving checklist

Version: v0.1.0 (companion to the CellPrior Application Note)
Generated: 2026-12-08
License: MIT (code) / CC-BY-4.0 (data and scores; underlying data from anglixue/TenK10K_multiome)

Data are archived in a public dataset repository at
https://gitcode.com/datasets/<dataset-name>
(a single tarball `CellPrior_zenodo_DCS_*.tar.gz` uploaded as one file,
or its extracted contents).

## Files in the archive

| Path | Description |
|---|---|
| data/gold_standard.tsv | Gold standard: 168 causal + 166 matched negatives (334 rows) |
| data/candidates.tsv | Per-locus ranking candidates (top-10 per locus, 1420 rows) |
| data/scores.db + cache_store/ | Variant-local score cache (1,555 keys), SHA-256 `82d9536e13e956a6574b76d1765af92226254d326fbb981d06d752534f058bd0` |
| data/peak_scores.db | Peak-centric score cache (332 keys), SHA-256 `c74a991ff895c3ebeebfe06c3c46ae13a7c2ce33b53531e62bdfdc1bccd18b73` |
| data/peak_pairs.tsv | Peak-centric pairs (166 pairs with scores) |
| results/ | All metric tables, bootstrap CIs, rankings, S1 map |
| scripts/ | All reproduction scripts |
| paper/ | LaTeX source and compiled PDF for the Application Note |

## Procedure

1. Create a public dataset repository at https://gitcode.com/datasets/ (e.g. `CellPrior-benchmark`).
2. Upload the tarball (or its extracted contents listed above).
3. Re-run `sha256sum` on both score databases and confirm they match the pinned hashes.
4. Fill the resulting dataset URL into the manuscript `<dataset-name>` placeholder
   (Abstract Availability and Discussion) and re-render the PDF.

## Reproduction note

All metrics can be recomputed from the archive without new AG2 API credits;
only re-scoring (scripts/score_variants.py) requires an API key.
