"""Fetch the full supported_conditions table and pick target cell types.

Target: immune lineage (monocyte/T/B/NK/dendritic/macrophage...) and
erythroid lineage (erythroblast/erythroid). Outputs:
  conditions_all.tsv   full table (2799 rows expected)
  conditions_target.tsv  filtered candidates
"""
import sys

import pandas as pd

from alphagenome.models.v2 import dna_client

sys.path.insert(0, "/work/houhaiyang1/BGI/paper/AIphaGenome2/cellprior/src")
from cellprior.ag2_client import load_api_key  # noqa: E402

OUT = "/work/houhaiyang1/BGI/paper/AIphaGenome2/benchmark/data"
KEY_FILE = "/work/houhaiyang1/BGI/paper/AIphaGenome2/api-key.txt"


def main():
    import os
    os.makedirs(OUT, exist_ok=True)
    key = load_api_key(KEY_FILE)
    model = dna_client.create(key)
    cond = model.supported_conditions()
    cond.to_csv(f"{OUT}/conditions_all.tsv", sep="\t", index=False)
    print("total conditions:", len(cond))
    print("columns:", list(cond.columns))
    print(cond.head(10).to_string())

    # inspect text columns for lineage keywords
    txt = cond.astype(str)
    mask = txt.apply(
        lambda col: col.str.contains(
            r"monocyte|macrophage|T cell|CD4|CD8|B cell|NK|natural killer|"
            r"dendritic|erythro|myeloid|lymphoid|neutrophil",
            case=False, regex=True, na=False),
    ).any(axis=1)
    target = cond[mask]
    target.to_csv(f"{OUT}/conditions_target.tsv", sep="\t", index=False)
    print(f"\ntarget candidates: {len(target)}")


if __name__ == "__main__":
    main()
