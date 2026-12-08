"""Thin wrapper around the AlphaGenome 2 API client.

The call chain mirrors the verified reference run in the project's
ag2_example/ directory (alphagenome 2.0.0, 2026-11-23):

    dna_client.create(key)
    -> supported_conditions()
    -> predict_variant(interval, variant, requested_outputs, condition)
    -> score_variant(interval, variant, variant_scorers, condition)
    -> tidy_scores()

score_variant returns a gene-level tidy table (gene_name, raw_score, ...),
where raw_score is log2(ALT/REF) for the requested output modality.
"""
from __future__ import annotations

import os
import time

from alphagenome.data import genome
from alphagenome.models.v2 import dna_client, variant_scorers

from . import AG2_CLIENT_VERSION, API_KEY_ENV_VARS, SEQUENCE_LENGTH_1MB


class AG2Error(RuntimeError):
    pass


def load_api_key(key_file: str | None = None) -> str:
    """Read the API key from env or from a key file (one line, trimmed)."""
    for name in API_KEY_ENV_VARS:
        key = os.environ.get(name)
        if key:
            return key.strip()
    if key_file:
        with open(key_file, encoding="utf-8") as fh:
            return fh.read().strip()
    raise AG2Error(
        "No AlphaGenome API key found. Set ALPHA_GENOME_API_KEY or pass --key-file."
    )


class AG2Client:
    """Stateful wrapper: holds the key, the client and retry/backoff policy."""

    def __init__(self, key: str, max_retries: int = 5, base_delay: float = 5.0):
        self.key = key
        self.max_retries = max_retries
        self.base_delay = base_delay
        self._model = None

    @property
    def model(self):
        if self._model is None:
            self._model = dna_client.create(self.key)
        return self._model

    def conditions(self):
        return self.model.supported_conditions()

    def _retry(self, fn, *args, **kwargs):
        last = None
        for attempt in range(self.max_retries):
            try:
                return fn(*args, **kwargs)
            except Exception as exc:  # noqa: BLE001 - retry on any transport error
                last = exc
                delay = self.base_delay * (2**attempt)
                time.sleep(delay)
        raise AG2Error(f"AG2 API call failed after {self.max_retries} retries: {last}") from last

    def interval_around(self, chrom: str, position: int):
        v = genome.Variant(
            chromosome=chrom, position=position,
            reference_bases="N", alternate_bases="N",
        )
        # placeholder variant only to build the interval; real ref/alt set later
        return v.reference_interval.resize(SEQUENCE_LENGTH_1MB)

    def score(
        self,
        chrom: str,
        position: int,
        ref: str,
        alt: str,
        condition: str,
        scorer: str = "RNA_SEQ",
        interval=None,
    ):
        """Score one variant under one condition. Returns the tidy DataFrame."""
        v = genome.Variant(
            chromosome=chrom, position=position,
            reference_bases=ref, alternate_bases=alt,
        )
        if interval is None:
            interval = v.reference_interval.resize(SEQUENCE_LENGTH_1MB)
        sc = variant_scorers.RECOMMENDED_VARIANT_SCORERS[scorer]
        scores = self._retry(
            self.model.score_variant,
            interval=interval,
            variant=v,
            variant_scorers=[sc],
            condition=condition,
        )
        return variant_scorers.tidy_scores(scores)

    def manifest(self) -> dict:
        """Metadata recorded with every output for reproducibility."""
        return {
            "cellprior_version": None,  # filled by caller to avoid circular import
            "alphagenome_client_version": AG2_CLIENT_VERSION,
            "api_condition_fetch_time": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        }
