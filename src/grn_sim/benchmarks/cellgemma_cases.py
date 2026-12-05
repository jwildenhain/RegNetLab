"""
Curated, biologically motivated networks around the application examples of the CellGemma report (Google DeepMind / UPenn):
raising the tumour antigen GPNMB on thyroid-carcinoma cells so that GPNMB CAR T cells can kill them, and the signalling inside the
CAR T cell itself.

The edge tables (``grn_sim/data/cases/*.tsv``) were written by hand from the report's text and standard signalling biology, checked against
OmniPath (``scripts/check_cases_against_omnipath.py``, ``docs/results/cellgemma_cases_database_check.md``) and revised with it
(``scripts/revise_cases_from_omnipath.py``: hypothesis edges dropped to ``*_dropped_edges.tsv``, well-supported database edges added). The pre-revision
tables are kept in ``data/cases/original/``. Each edge carries an evidence tier:

* ``T1`` stated in the report (its discussion of cited prior work, or a measured effect),
* ``T2`` standard signalling biology (curated here from general knowledge),
* ``T3`` hypothesis: a model prediction or an effect the report measured whose mechanism is open (none are left after the revision),
* ``DB`` added from OmniPath (at least five independent resource families),

a confidence (``high``, ``medium``, ``low``) and the database verdict (``database``: ``supported``, ``supported_mixed``, ``unsigned``, ``indirect``,
``absent``, ``reverse_only``, ``not_applicable`` for the protein-level readout, ``added``). Variant ``supported`` keeps the edges with a direct database
edge, the added ones and the protein-level readout edges the database cannot judge; ``extended`` also keeps the T1/T2 edges the database does not cover
(absent, two-step only or reverse direction). Nodes named ``*_surf`` or ``CAR_*`` are protein-level or construct nodes, not host genes.

``build_case`` turns a table into a :class:`GeneNetwork` with anchored kinetics, ``run_case`` simulates a knockdown screen on it.
"""
from __future__ import annotations

import csv
from dataclasses import dataclass
from importlib import resources
from typing import Any, Dict, List, Tuple

import numpy as np

from grn_sim.core.network import GeneNetwork
from grn_sim.core.topology import NetworkTopology, TopologyType
from grn_sim.perturbseq.calibration import calibrate_kinetics

CASES = {
    "gpnmb_thyroid": "Tumour-cell side: signalling that sets surface GPNMB in thyroid carcinoma (CellGemma report, Section 3)",
    "car_t_signaling": "T-cell side: signalling inside a 4-1BB/CD3-zeta CAR T cell, from engagement to effector and exhaustion genes",
}
VARIANTS = ("supported", "extended")
DIRECT_VERDICTS = ("supported", "supported_mixed", "unsigned", "added", "not_applicable")
READOUTS = {"gpnmb_thyroid": ("GPNMB", "GPNMB_surf"), "car_t_signaling": ("IL2", "IFNG", "GZMB", "PDCD1", "TOX")}


@dataclass
class CaseEdge:
    regulator: str
    target: str
    sign: int
    tier: str
    confidence: str
    basis: str
    database: str = ""
    db_families: int = 0


def load_edges(case: str) -> List[CaseEdge]:
    if case not in CASES:
        raise ValueError(f"case must be one of {sorted(CASES)}, got {case!r}")
    text = resources.files("grn_sim").joinpath("data").joinpath("cases").joinpath(f"{case}_edges.tsv").read_text(encoding="utf-8")
    edges = [CaseEdge(r["regulator"], r["target"], int(r["sign"]), r["tier"], r["confidence"], r["basis"], r.get("database") or "",
                      int(r.get("db_families") or 0)) for r in csv.DictReader(text.splitlines(), delimiter="\t")]
    seen = set()
    for e in edges:
        if e.regulator == e.target or e.sign not in (-1, 1) or e.tier not in ("T1", "T2", "T3", "DB") or e.confidence not in ("high", "medium", "low"):
            raise ValueError(f"bad edge {e}")
        if (e.regulator, e.target) in seen:
            raise ValueError(f"duplicate edge {e.regulator} -> {e.target}")
        seen.add((e.regulator, e.target))
    return edges


def select_edges(case: str, variant: str) -> List[CaseEdge]:
    if variant not in VARIANTS:
        raise ValueError(f"variant must be one of {VARIANTS}, got {variant!r}")
    edges = load_edges(case)
    if variant == "extended":
        return edges
    return [e for e in edges if e.tier == "DB" or e.database in DIRECT_VERDICTS]


def case_adjacency(case: str, variant: str) -> Tuple[List[str], np.ndarray, List[CaseEdge]]:
    """``(names, A, edges)`` with ``A[regulator, target]`` in {-1, 0, +1}; names are in order of first appearance."""
    edges = select_edges(case, variant)
    names: List[str] = []
    for e in edges:
        for g in (e.regulator, e.target):
            if g not in names:
                names.append(g)
    idx = {g: i for i, g in enumerate(names)}
    A = np.zeros((len(names), len(names)))
    for e in edges:
        A[idx[e.regulator], idx[e.target]] = e.sign
    return names, A, edges


def build_case(case: str, variant: str = "supported", seed: int = 1, spread: float = 0.5) -> Tuple[GeneNetwork, List[str], List[CaseEdge], Dict[str, Any]]:
    """The curated network with anchored kinetics (every edge near the responsive middle of its Hill curve)."""
    names, A, edges = case_adjacency(case, variant)
    n_act = float((A > 0).sum())
    topo = NetworkTopology(adjacency=A, topology_type=TopologyType.HIERARCHICAL, k_av=float((A != 0).sum()) / len(names),
                           ratio=n_act / max(1.0, float((A != 0).sum())))
    net = GeneNetwork(topo, rng=np.random.default_rng(seed))
    diag = calibrate_kinetics(net, spread=spread, seed=seed)
    return net, names, edges, diag


def run_case(case: str, variant: str = "supported", seed: int = 1, cells: int = 100, mode: str = "knockdown"):
    """Builds the network and simulates a screen that perturbs every gene. Returns ``(run, names, edges, diag)``."""
    from grn_sim.perturbseq.pipeline import run_screen

    net, names, edges, diag = build_case(case, variant, seed)
    run = run_screen(net, mode=mode, cells_per_condition=cells, gene_names=names, seed=seed)
    return run, names, edges, diag


def edge_tier_masks(names: List[str], edges: List[CaseEdge]) -> Dict[str, np.ndarray]:
    """Boolean ``[regulator, target]`` masks of the edges of each tier."""
    idx = {g: i for i, g in enumerate(names)}
    out = {t: np.zeros((len(names), len(names)), dtype=bool) for t in ("T1", "T2", "T3", "DB")}
    for e in edges:
        out[e.tier][idx[e.regulator], idx[e.target]] = True
    return out
