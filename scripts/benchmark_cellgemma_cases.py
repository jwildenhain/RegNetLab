"""
Every registered algorithm on the CellGemma-report networks (``grn_sim.benchmarks.cellgemma_cases``), scored against the curated edges.

    python scripts/benchmark_cellgemma_cases.py --seeds 3 --out docs/results/cellgemma_cases.json
    python scripts/benchmark_cellgemma_cases.py --render docs/results/cellgemma_cases.json > docs/results/cellgemma_cases.md

Per (case, variant, seed): one simulated knockdown screen (100 cells per knockdown, anchored kinetics, calibrated ACE estimate), every
algorithm fitted on the same (X, U), scores oriented to S[regulator, target] as on any ACE screen, direct-edge AUPR over all perturbed
genes. Besides the overall AUPR: recall of the evidence tiers among the top-K edges (K = number of true edges), the AUPR for the direct
regulators of each readout gene, and the same algorithm on a random modular network of the same size (``replogle_like``) for context.
"""
from __future__ import annotations

import argparse
import collections
import json
import sys
import time
import warnings
from typing import Any, Dict, List

import numpy as np

from grn_sim.benchmarks import cellgemma_cases as cc
from grn_sim.evaluation import screen_benchmark as sb
from grn_sim.evaluation.metrics import compute_aupr
from grn_sim.inference import orientation, registry
from grn_sim.perturbseq.pipeline import build_network, run_screen

ABS_DIRECT = {"inspre", "mean_difference", "llc_mean"}      # already S[regulator, target]


def score_matrix(key: str, A: np.ndarray) -> np.ndarray:
    A = np.abs(np.real(A))
    if key in ABS_DIRECT:
        return A
    return np.abs(orientation.orient_prediction(key, A, orientation.screen_data_model(key), target_regulator=False))


def fit_all(X: np.ndarray, U: np.ndarray, keys: List[str]) -> Dict[str, Any]:
    out: Dict[str, Any] = {}
    for key in keys:
        t = time.perf_counter()
        try:
            res = registry.build(key, registry.BuildContext(k_est=3, use_reg=False)).fit(X, U)
            out[key] = {"S": score_matrix(key, res.A_est), "seconds": round(time.perf_counter() - t, 2)}
        except Exception as exc:                                      # one failing algorithm must not stop the table
            out[key] = {"error": repr(exc)[:80], "seconds": round(time.perf_counter() - t, 2)}
    return out


def main() -> None:
    warnings.filterwarnings("ignore")
    if "--render" in sys.argv:
        render(sys.argv[sys.argv.index("--render") + 1])
        return
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cases", nargs="+", default=list(cc.CASES))
    ap.add_argument("--variants", nargs="+", default=list(cc.VARIANTS))
    ap.add_argument("--seeds", type=int, default=3)
    ap.add_argument("--cells", type=int, default=100)
    ap.add_argument("--algs", default="", help="comma separated (default: every registered algorithm)")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    keys = [k for k in a.algs.split(",") if k] or [s.key for s in registry.specs()]
    rows: List[Dict[str, Any]] = []
    for case in a.cases:
        for variant in a.variants:
            for seed in range(1, a.seeds + 1):
                run, names, edges, _ = cc.run_case(case, variant, seed=seed, cells=a.cells)
                ace = sb.screen_inputs(run, "cells", seed)
                X, U = ace.to_xu()
                direct, total, _ = sb.truth_matrices(run.screen)
                tiers = cc.edge_tier_masks(names, edges)
                k_top = int(direct.sum())
                readouts = [names.index(r) for r in cc.READOUTS[case] if r in names]
                ctx = run_screen(build_network("replogle_like", len(names), seed=seed), mode="knockdown", cells_per_condition=a.cells, seed=seed)
                ctx_ace = sb.screen_inputs(ctx, "cells", seed)
                ctx_fit = fit_all(*ctx_ace.to_xu(), keys)
                for key, f in fit_all(X, U, keys).items():
                    row: Dict[str, Any] = {"case": case, "variant": variant, "seed": seed, "genes": len(names), "edges": k_top,
                                           "method": key, "seconds": f["seconds"]}
                    if "error" in f:
                        row["status"] = "error: " + f["error"]
                        rows.append(row)
                        continue
                    S = f["S"]
                    sc = sb.evaluate_scores(run.screen, S)
                    top = np.argsort(-np.where(np.eye(len(names), dtype=bool), -np.inf, S).ravel(), kind="mergesort")[:k_top]
                    hit = np.zeros(S.size, dtype=bool)
                    hit[top] = True
                    hit = hit.reshape(S.shape)
                    row.update({"status": "ok", "aupr": sc["aupr_direct"], "base": sc["base_direct"], "p_at_k": sc["p_at_k_direct"],
                                "aupr_total": sc["aupr_total"], "base_total": sc["base_total"]})
                    for t, m in tiers.items():
                        row[f"recall_{t}"] = float(hit[m].mean()) if m.any() else None
                        row[f"n_{t}"] = int(m.sum())
                    for r in readouts:
                        d = direct[:, r].copy()
                        mask = np.arange(len(names)) != r
                        row[f"aupr_into_{names[r]}"] = compute_aupr(d[mask].astype(float), S[mask, r]) if d[mask].any() else None
                        row[f"regulators_of_{names[r]}"] = int(d[mask].sum())
                    cf = ctx_fit.get(key, {})
                    if "S" in cf:
                        row["aupr_random_same_size"] = sb.evaluate_scores(ctx.screen, cf["S"])["aupr_direct"]
                        row["base_random_same_size"] = sb.evaluate_scores(ctx.screen, cf["S"])["base_direct"]
                    rows.append(row)
                print(case, variant, seed, "done", flush=True)
                if a.out:
                    json.dump(rows, open(a.out, "w"), indent=1)
    if a.out:
        json.dump(rows, open(a.out, "w"), indent=1)


def render(path: str) -> None:
    rows = [r for r in json.load(open(path)) if r.get("status") == "ok"]
    errors = [r for r in json.load(open(path)) if r.get("status") != "ok"]
    groups: Dict[Any, List[Dict[str, Any]]] = collections.defaultdict(list)
    for r in rows:
        groups[(r["case"], r["variant"])].append(r)

    def ms(v: List[float]) -> str:
        v = [x for x in v if x is not None]
        return f"{np.mean(v):.2f} ± {np.std(v):.2f}" if v else "-"
    for (case, variant), g in groups.items():
        seeds = sorted({r["seed"] for r in g})
        first = g[0]
        print(f"\n### {case} / {variant}: {first['genes']} genes, {first['edges']} edges, {len(seeds)} seeds\n")
        ro = [k[len('aupr_into_'):] for k in first if k.startswith("aupr_into_")]
        tiers = [t for t in ("T1", "T2", "T3", "DB") if any(x.get(f"n_{t}") for x in g)]
        head = "| algorithm | AUPR | base rate | lift | precision at K |" + "".join(f" recall {t} |" for t in tiers) + " random network of same size (AUPR) |"
        print(head + "".join(f" into {r} |" for r in ro))
        print("|---" * (6 + len(tiers) + len(ro)) + "|")
        by: Dict[str, List[Dict[str, Any]]] = collections.defaultdict(list)
        for r in g:
            by[r["method"]].append(r)
        for m, rs in sorted(by.items(), key=lambda kv: -np.mean([x["aupr"] for x in kv[1]])):
            base = np.mean([x["base"] for x in rs])
            lift = np.mean([x["aupr"] for x in rs]) / base if base else float("nan")
            line = (f"| `{m}` | {ms([x['aupr'] for x in rs])} | {base:.3f} | {lift:.1f}x | {ms([x['p_at_k'] for x in rs])} | "
                    + "".join(f"{ms([x.get('recall_' + t) for x in rs])} | " for t in tiers) +
                    f"{ms([x.get('aupr_random_same_size') for x in rs])} |")
            print(line + "".join(f" {ms([x.get('aupr_into_' + r) for x in rs])} |" for r in ro))
    if errors:
        print("\nAlgorithms that failed:", sorted({(r['method'], r['status']) for r in errors}))


if __name__ == "__main__":
    main()
