"""
Matched simulation for the four CellGemma pathway sets (tRNA synthetases / ISR, NF-kB, DNA damage response, JAK-STAT): the OmniPath edges between each set's genes become a
network, a knockdown screen of that network is simulated, and the 25 algorithms are scored against the same edges. Result 6 of ``docs/results/CELLGEMMA_PATHWAYS_FINDINGS.md`` says
the algorithms do far better on simulations than on CellGemma's or Replogle's data; this is the test that separates "the OmniPath topology is hard" from "the data are".

    python -I scripts/cellgemma_pathway_matched_simulation.py --analysis docs/results/cellgemma_pathways.json --seeds 3 --out docs/results/cellgemma_pathways_matched_simulation

For every set: the genes and the OmniPath edges are those of the CellGemma source of ``cellgemma_pathways.json`` (so the reference, the gene set and the AUPR / prevalence
definition are the ones the CellGemma and measured lifts were computed with). Edge signs are OmniPath's (stimulation +1, inhibition -1; edges without a recorded sign
count as +1, which is a choice, not data). The network gets the simulator's anchored Hill kinetics (``calibrate_kinetics``, as for the curated CAR T / GPNMB networks) and a
100-cell-per-knockdown screen with the calibrated ACE estimate; all registered algorithms are fitted on the same (X, U) and scored with the same code as
``benchmark_cellgemma_cases.py``. Seeds 1..N (network kinetics and the screen). cellbox and cpa_lite are fitted once per seed.
Writes ``<out>.json`` and ``<out>.md``; ``--render-only`` rebuilds the markdown. Input files are data (read, never executed).
"""
from __future__ import annotations

import argparse
import json
import sys
import time
import warnings
from pathlib import Path
from typing import Any, Dict, List

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "src"))

import benchmark_cellgemma_cases as bc  # noqa: E402

from grn_sim.core.network import GeneNetwork  # noqa: E402
from grn_sim.core.topology import NetworkTopology, TopologyType  # noqa: E402
from grn_sim.evaluation import screen_benchmark as sb  # noqa: E402
from grn_sim.inference import registry  # noqa: E402
from grn_sim.perturbseq.calibration import calibrate_kinetics  # noqa: E402
from grn_sim.perturbseq.pipeline import run_screen  # noqa: E402


def adjacency(analysis: Dict[str, Any], sid: str) -> Dict[str, Any]:
    s = analysis["sets"][sid]
    src = s["sources"]["cellgemma"]
    genes: List[int] = list(src["genes"])
    pos = {g: i for i, g in enumerate(genes)}
    A = np.zeros((len(genes), len(genes)))
    for i, j, _, sign, _ in s["db"]:
        if i in pos and j in pos and i != j:
            A[pos[i], pos[j]] = sign if sign else 1.0
    assert int((A != 0).sum()) == src["db_edges"], (sid, int((A != 0).sum()), src["db_edges"])
    return {"names": [s["nodes"][g] for g in genes], "A": A, "prevalence": src["prevalence"], "title": s["title"]}


def source_median(analysis: Dict[str, Any], sid: str, source: str) -> Dict[str, Any]:
    src = analysis["sets"][sid]["sources"].get(source)
    if not src:
        return {}
    rnd = set(analysis["random"])
    x = [a["aupr_lift"] for k, a in src["algorithms"].items() if k not in rnd and a.get("aupr_lift") is not None]
    return {"median": float(np.median(x)), "best": float(max(x)), "genes": src["n_genes"], "edges": src["db_edges"]}


def simulate(sid: str, adj: Dict[str, Any], keys: List[str], seeds: int, cells: int) -> Dict[str, Any]:
    names, A = adj["names"], adj["A"]
    n_edges = int((A != 0).sum())
    per_seed: List[Dict[str, Any]] = []
    for seed in range(1, seeds + 1):
        topo = NetworkTopology(adjacency=A.copy(), topology_type=TopologyType.HIERARCHICAL, k_av=n_edges / len(names), ratio=float((A > 0).sum()) / max(1, n_edges))
        net = GeneNetwork(topo, rng=np.random.default_rng(seed))
        diag = calibrate_kinetics(net, spread=0.5, seed=seed)
        t0 = time.time()
        run = run_screen(net, mode="knockdown", cells_per_condition=cells, gene_names=names, seed=seed)
        ace = sb.screen_inputs(run, "cells", seed)
        X, U = ace.to_xu()
        direct, _, _ = sb.truth_matrices(run.screen)
        row: Dict[str, Any] = {"seed": seed, "direct_edges": int(direct.sum()), "base": float(direct.sum()) / (len(names) * (len(names) - 1)),
                               "calibration": {k: (float(v) if isinstance(v, (int, float, np.floating)) else str(v)) for k, v in (diag or {}).items() if isinstance(v, (int, float, np.floating, str))},
                               "algorithms": {}}
        for key, f in bc.fit_all(X, U, keys).items():
            if "error" in f:
                row["algorithms"][key] = {"error": f["error"]}
                continue
            sc = sb.evaluate_scores(run.screen, f["S"])
            row["algorithms"][key] = {"aupr": float(sc["aupr_direct"]), "base": float(sc["base_direct"]), "lift": float(sc["aupr_direct"] / sc["base_direct"])}
        print(f"  {sid} seed {seed}: {row['direct_edges']} direct edges, simulated and fitted in {time.time() - t0:.0f} s", flush=True)
        per_seed.append(row)
    return {"genes": len(names), "edges": n_edges, "prevalence": adj["prevalence"], "title": adj["title"], "seeds": per_seed}


def render_text(res: Dict[str, Any]) -> str:
    rnd = set(res["random"])
    L = ["# Matched simulation of the four CellGemma pathway sets", "",
         f"Generated {res['generated']} by `scripts/cellgemma_pathway_matched_simulation.py` ({res['seeds']} seeds, {res['cells']} cells per knockdown). "
         "Each set's OmniPath edges between the genes of its CellGemma source are simulated as a network with anchored Hill kinetics and a full knockdown screen, and the 25 algorithms are scored against those edges "
         "(lift = AUPR / share of true pairs, as in `cellgemma_pathways.md`). Edges without a recorded sign are simulated as activating. Median over the 22 algorithms that are not direction-blind baselines.", "",
         "| set | genes | OmniPath edges | simulated screen: median / best lift | CellGemma knockdowns: median / best | measured Replogle knockdowns: median / best |", "|---|---|---|---|---|---|"]
    for sid, r in res["sets"].items():
        if "error" in r:
            L.append(f"| {sid} | | | simulation failed: {r['error']} | | |")
            continue
        per_alg: Dict[str, List[float]] = {}
        for sd in r["seeds"]:
            for k, a in sd["algorithms"].items():
                if "lift" in a and k not in rnd:
                    per_alg.setdefault(k, []).append(a["lift"])
        means = {k: float(np.mean(v)) for k, v in per_alg.items()}
        r["_median"], r["_best"] = float(np.median(list(means.values()))), max(means.values())
        cg, ms = res["reference"][sid].get("cellgemma", {}), res["reference"][sid].get("measured", {})
        fmt = lambda d: f"{d['median']:.2f}x / {d['best']:.2f}x ({d['genes']} genes)" if d else "-"  # noqa: E731
        L.append(f"| {r['title']} | {r['genes']} | {r['edges']} (share of pairs {r['prevalence']:.3f}) | {r['_median']:.2f}x / {r['_best']:.2f}x | {fmt(cg)} | {fmt(ms)} |")
    L += ["", "Per algorithm, mean lift over the seeds:", ""]
    ok = [sid for sid, r in res["sets"].items() if "seeds" in r]
    L += ["| algorithm | " + " | ".join(ok) + " |", "|---|" + "---|" * len(ok)]
    for k in res["algorithms"]:
        cells = []
        for sid in ok:
            v = [sd["algorithms"][k]["lift"] for sd in res["sets"][sid]["seeds"] if "lift" in sd["algorithms"].get(k, {})]
            cells.append(f"{np.mean(v):.2f}x" if v else "-")
        L.append(f"| `{k}`{' (baseline)' if k in rnd else ''} | " + " | ".join(cells) + " |")
    return "\n".join(L) + "\n"


def main() -> None:
    warnings.filterwarnings("ignore")
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--analysis", type=Path, default=Path("docs/results/cellgemma_pathways.json"))
    ap.add_argument("--out", type=Path, default=Path("docs/results/cellgemma_pathways_matched_simulation"))
    ap.add_argument("--seeds", type=int, default=3)
    ap.add_argument("--cells", type=int, default=100)
    ap.add_argument("--sets", nargs="*", default=None)
    ap.add_argument("--render-only", action="store_true")
    a = ap.parse_args()
    out = Path(str(a.out))
    if a.render_only:
        out.with_suffix(".md").write_text(render_text(json.load(open(f"{out}.json"))))
        return
    analysis = json.load(open(a.analysis))
    keys = registry.keys()
    res: Dict[str, Any] = {"generated": time.strftime("%Y-%m-%d"), "algorithms": keys, "random": sorted(analysis["random"]), "seeds": a.seeds, "cells": a.cells, "sets": {}, "reference": {}}
    for sid in a.sets or list(analysis["sets"]):
        adj = adjacency(analysis, sid)
        print(f"== {sid}: {len(adj['names'])} genes, {int((adj['A'] != 0).sum())} edges", flush=True)
        res["reference"][sid] = {"cellgemma": source_median(analysis, sid, "cellgemma"), "measured": source_median(analysis, sid, "measured")}
        try:
            res["sets"][sid] = simulate(sid, adj, keys, a.seeds, a.cells)
        except Exception as e:                                              # a network that cannot be simulated is reported, not dropped
            res["sets"][sid] = {"error": f"{type(e).__name__}: {e}"[:200]}
    for r in res["sets"].values():
        r.pop("_median", None)
        r.pop("_best", None)
    Path(f"{out}.json").write_text(json.dumps(res, indent=1, sort_keys=True))
    out.with_suffix(".md").write_text(render_text(json.load(open(f"{out}.json"))))


if __name__ == "__main__":
    main()
