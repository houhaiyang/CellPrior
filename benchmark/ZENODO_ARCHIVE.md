# CellPrior Benchmark - Zenodo archiving checklist

Version: v0.1.0 (companion to the CellPrior Application Note)
Generated: 2026-12-07
License: MIT (code) / CC-BY-4.0 (data and scores; underlying data from anglixue/TenK10K_multiome)

## Files to upload to Zenodo

| Path | Description |
|---|---|
| benchmark/data/gold_standard.tsv | Gold standard: 168 causal + 166 matched negatives (334 rows) |
| benchmark/data/candidates.tsv | Per-locus ranking candidates (top-10 per locus, 1420 rows) |
| benchmark/data/scores.db + cache_store/ | Variant-local score cache (1,555 keys), SHA-256 `82d9536e13e956a6574b76d1765af92226254d326fbb981d06d752534f058bd0` |
| benchmark/data/peak_scores.db | Peak-centric score cache (332 keys), SHA-256 `c74a991ff895c3ebeebfe06c3c46ae13a7c2ce33b53531e62bdfdc1bccd18b73` |
| benchmark/data/peak_pairs.tsv | Peak-centric pairs (166 pairs with scores) |
| benchmark/results/ | All metric tables, bootstrap CIs, rankings, S1 map |
| benchmark/scripts/ | All reproduction scripts |
| paper/ (LaTeX source) | Manuscript source for the Application Note |

## Procedure

1. Re-run `sha256sum` on both score archives and confirm they match the pinned hashes above.
2. Pack `benchmark/` into a single archive (excluding nothing; the files listed above are the complete set).
3. Upload, set license to MIT (code) / CC-BY-4.0 (data), link the GitHub repository, and freeze the record.
4. Fill the returned DOI into the manuscript `<doi>` placeholder (Availability section) and re-render the PDF.

## Reproduction note

All metrics can be recomputed from the archives without new AG2 API credits; only re-scoring requires an API key.
