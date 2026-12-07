"""
Editions of the studio. ``REGNETLAB_EDITION=small`` turns on the *small* edition for a shared host (the ``regnetlab-small`` image):

* networks of at most ``REGNETLAB_MAX_GENES`` genes (default 30);
* only the algorithms in :data:`SMALL_ALGORITHMS`, the ones measured to finish well within 2 minutes at that size on 2 cores
  (``docs/results/regnetlab_small_timings.md``); every other algorithm is neither listed nor accepted;
* no downloads of real data sets, no Perturb-seq screens, no Virtual Cell benchmark, no cell-level exports;
* process pools of at most 2 workers, whatever the host has.

Without the variable (or with ``full``) nothing changes. The full edition is the default.
"""

from __future__ import annotations

import os
from typing import Dict, Tuple

EDITION = os.environ.get("REGNETLAB_EDITION", "full").strip().lower() or "full"
SMALL = EDITION == "small"

MAX_GENES = int(os.environ.get("REGNETLAB_MAX_GENES", "30")) if SMALL else 2000
MAX_WORKERS = 2

# Measured on 2 CPUs / 2 GB at 30 genes: every one of the 25 algorithms finishes in under 2 s (slowest: GRNBoost 1.5 s).
# The allow-list is explicit so that an algorithm added later is excluded until it has been timed.
SMALL_ALGORITHMS: Tuple[str, ...] = (
    "s2g", "g2s", "vote", "score_vote", "nir", "fast", "by_chance", "atlasshift", "cellbox", "genie3", "netdeconv",
    "ridge_cv", "cpa_lite", "arachne", "causalgrn", "dmdgrn", "deeprig", "sfinn", "notears", "inspre", "llc_mean",
    "mean_difference", "pearson", "grnboost", "gene_features",
)

# Endpoints that download or generate large data (real data sets, single-cell screens, the Virtual Cell benchmark).
BLOCKED_PATHS: Tuple[str, ...] = (
    "/api/benchmark/dataset", "/api/benchmark/download_raw", "/api/benchmark/load_to_studio", "/api/benchmark/sos_full",
    "/api/benchmark/vcc_atlasshift", "/api/perturbseq/", "/api/export/perturb_seq_h5ad", "/api/vcc/",
)


def is_blocked(path: str) -> bool:
    return SMALL and any(path == p or (p.endswith("/") and path.startswith(p)) for p in BLOCKED_PATHS)


def describe() -> Dict[str, object]:
    return {"name": "small" if SMALL else "full", "max_genes": MAX_GENES, "max_workers": MAX_WORKERS if SMALL else None,
            "algorithms": len(SMALL_ALGORITHMS) if SMALL else None}
