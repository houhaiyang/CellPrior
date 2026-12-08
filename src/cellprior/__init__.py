"""CellPrior: cell-type-resolved fine-mapping priors from the AlphaGenome 2 API."""

__version__ = "0.1.0"

# AlphaGenome client version verified against the reference run (2026-11-23).
AG2_CLIENT_VERSION = "2.0.0"

# The 1 Mb context window required by the API.
SEQUENCE_LENGTH_1MB = 2**20

# Environment variable names accepted for the API key.
API_KEY_ENV_VARS = ("ALPHA_GENOME_API_KEY", "ALPHAGENOME_API_KEY")
