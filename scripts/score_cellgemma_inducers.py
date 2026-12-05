"""
Inducer ranking on the CellGemma-report networks: which knockdowns raise a readout gene (GPNMB, surface GPNMB; IL2, IFNG, GZMB, PDCD1, TOX)?

    python scripts/score_cellgemma_inducers.py --seeds 5 --out docs/results/cellgemma_inducers.json
    python scripts/score_cellgemma_inducers.py --render docs/results/cellgemma_inducers.json > docs/results/cellgemma_inducers.md

The report's task is a ranking of perturbations by how much they raise a surface antigen. Here the truth is the simulator's steady-state total effect
of every single-gene knockdown on the readout (``screen.total_effects``); a knockdown is an *inducer* when that effect is at least ``+effect_threshold``
(0.1, the simulator's own cut-off for an effect). Every registered algorithm is fitted on the simulated screen (100 cells per knockdown, calibrated
ACE estimate) and its **signed** network S[regulator, target] is turned into a ranking of the knockdowns two ways:

* ``direct``: minus the signed edge from the knocked-down gene to the readout (a knockdown of an activator lowers the readout, of a repressor raises it);
* ``propagated``: minus the response of the readout to a unit drive on the knocked-down gene in the linear model x = W^T x + drive, with W the
  algorithm's strongest K edges rescaled to spectral radius 0.8. K is the number of true edges (as for precision at K), which an analyst would not know;
  ``--edges-kept 2n`` (twice the number of genes) and ``dense`` (every edge) show how much that matters.

References on the same screen: the measured log-fold change of the readout (what one reads off the screen without any network), the true signed
network used the same two ways (oracle), and chance. Metrics per (readout, seed): AUROC of the inducers against the other knockdowns; recall of the inducers in
the top five (of min(5, number of inducers)); the rank of the strongest true inducer; Spearman correlation with the true effects of all knockdowns; the
AUROC of the unsigned score for knockdowns that move the readout in either direction ("movers"); and, per algorithm, how often the sign of a recovered
true edge (true edge among the algorithm's top K) is right.

Sign convention: the algorithms do not share one (``mean_difference`` returns the effect of the knockdown, which has the opposite sign of the edge; the
Jacobian-type fits return the edge sign; some return no sign). Per seed each algorithm is also fitted on a random modular network of the same size
(``replogle_like``, a different network from the one scored), and its output is multiplied by -1 when fewer than half of the true edges it recovers there have the
right sign. This fixes a convention without looking at the truth of the scored network, like the orientation table; the raw agreement on the scored
network is reported as well.

A knockdown that was never measured cannot be ranked by these algorithms: they identify the outgoing edges of a gene only from its own knockdown
(``grn_sim.inference.partial``), so there is no held-out version of this task.
"""
from __future__ import annotations

import argparse
import collections
import json
import sys
import time
import warnings
from typing import Any, Dict, List, Optional

import numpy as np
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score

from grn_sim.benchmarks import cellgemma_cases as cc
from grn_sim.evaluation import screen_benchmark as sb
from grn_sim.inference import orientation, registry
from grn_sim.perturbseq.pipeline import build_network, run_screen

ABS_DIRECT = {"inspre", "mean_difference", "llc_mean"}      # already S[regulator, target]
RHO = 0.8


def signed_scores(key: str, A: np.ndarray) -> np.ndarray:
    """The algorithm's matrix as signed S[regulator, target] (the benchmark of ``benchmark_cellgemma_cases`` keeps only its absolute value)."""
    A = np.real(np.asarray(A, dtype=float))
    if key in ABS_DIRECT:
        return A
    return orientation.orient_prediction(key, A, orientation.screen_data_model(key), target_regulator=False)


def response_matrix(S: np.ndarray, k: Optional[int], rho: float = RHO) -> np.ndarray:
    """``T[target, driven gene]`` of x = W^T x + drive: W = the strongest ``k`` off-diagonal entries of S, scaled to spectral radius ``rho``."""
    W = np.array(S, dtype=float)
    np.fill_diagonal(W, 0.0)
    if k is not None and 0 < k < W.size:
        cut = np.partition(np.abs(W).ravel(), -k)[-k]
        W = np.where(np.abs(W) >= max(cut, 1e-300), W, 0.0)
    radius = float(np.max(np.abs(np.linalg.eigvals(W)))) if W.any() else 0.0
    if radius > 0:
        W = W * (rho / radius)
    return np.linalg.inv(np.eye(W.shape[0]) - W.T)


def auroc(truth: np.ndarray, score: np.ndarray) -> Optional[float]:
    if truth.sum() == 0 or truth.sum() == len(truth):
        return None
    return float(roc_auc_score(truth, score))


def ranking_metrics(true_eff: np.ndarray, pred: np.ndarray, thr: float) -> Dict[str, Any]:
    """``pred``: predicted effect of each knockdown on the readout (positive = raises it); ``true_eff`` the true total effect."""
    ind = true_eff >= thr
    mov = np.abs(true_eff) >= thr
    out: Dict[str, Any] = {"auroc": auroc(ind, pred), "mover_auroc": auroc(mov, np.abs(pred))}
    if ind.any():
        order = np.argsort(-pred, kind="mergesort")
        top = order[:5]
        out["top5_recall"] = float(ind[top].sum() / min(5, int(ind.sum())))
        best = int(np.argmax(true_eff))
        out["best_rank"] = int(np.flatnonzero(order == best)[0]) + 1
    else:
        out["top5_recall"] = None
        out["best_rank"] = None
    if np.ptp(pred) > 0 and np.ptp(true_eff) > 0:
        out["spearman"] = float(spearmanr(true_eff, pred)[0])
    else:
        out["spearman"] = 0.0
    return out


def sign_agreement(S: np.ndarray, A_true: np.ndarray, k: int) -> Dict[str, Any]:
    """Share of the true edges among the top-``k`` entries of |S| whose sign is right."""
    off = ~np.eye(S.shape[0], dtype=bool)
    flat = np.where(off, np.abs(S), -np.inf).ravel()
    top = np.argsort(-flat, kind="mergesort")[:k]
    hit = np.zeros(flat.shape, dtype=bool)
    hit[top] = True
    hit = hit.reshape(S.shape) & (A_true != 0)
    if not hit.any():
        return {"sign_agreement": None, "edges_in_top_k": 0}
    return {"sign_agreement": float((np.sign(S[hit]) == np.sign(A_true[hit])).mean()), "edges_in_top_k": int(hit.sum())}


def fit_signed(keys: List[str], X: np.ndarray, U: np.ndarray) -> Dict[str, Any]:
    out: Dict[str, Any] = {}
    for key in keys:
        try:
            res = registry.build(key, registry.BuildContext(k_est=3, use_reg=False)).fit(X, U)
            out[key] = {"S": signed_scores(key, res.A_est)}
        except Exception as exc:                                              # one failing algorithm must not stop the table
            out[key] = {"error": repr(exc)[:80]}
    return out


def sign_conventions(keys: List[str], n: int, cells: int, seed: int) -> Dict[str, int]:
    """+1 / -1 per algorithm, from a screen of a random network of ``n`` genes."""
    ctx = run_screen(build_network("replogle_like", n, seed=seed), mode="knockdown", cells_per_condition=cells, seed=seed)
    X, U = sb.screen_inputs(ctx, "cells", seed).to_xu()
    A = np.asarray(ctx.screen.adjacency, dtype=float)
    k = int((A != 0).sum())
    conv: Dict[str, int] = {}
    for key, f in fit_signed(keys, X, U).items():
        agree = sign_agreement(f["S"], A, k)["sign_agreement"] if "S" in f else None
        conv[key] = -1 if (agree is not None and agree < 0.5) else 1
    return conv


def dump(rows: List[Dict[str, Any]], path: str) -> None:
    """Compact JSON with the metrics rounded to four decimals."""
    clean = [{k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()} for r in rows]
    with open(path, "w") as fh:
        json.dump(clean, fh, separators=(",", ":"))


def main() -> None:
    warnings.filterwarnings("ignore")
    if "--render" in sys.argv:
        render(sys.argv[sys.argv.index("--render") + 1])
        return
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cases", nargs="+", default=list(cc.CASES))
    ap.add_argument("--variants", nargs="+", default=list(cc.VARIANTS))
    ap.add_argument("--seeds", type=int, default=5)
    ap.add_argument("--cells", type=int, default=100)
    ap.add_argument("--algs", default="", help="comma separated (default: every registered algorithm)")
    ap.add_argument("--edges-kept", default="true", choices=["true", "2n", "dense"],
                    help="edges of each fitted network used for the propagated ranking: as many as the true network has (default; the K of precision at K), 2n, or all")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    keys = [k for k in a.algs.split(",") if k] or [s.key for s in registry.specs()]
    rows: List[Dict[str, Any]] = []
    for case in a.cases:
        for variant in a.variants:
            for seed in range(1, a.seeds + 1):
                t0 = time.time()
                run, names, edges, _ = cc.run_case(case, variant, seed=seed, cells=a.cells)
                s = run.screen
                ace = sb.screen_inputs(run, "cells", seed)
                X, U = ace.to_xu()
                A_true = np.asarray(s.adjacency, dtype=float)
                k_top = int((A_true != 0).sum())
                k_of = {c[0]: k for k, c in enumerate(s.conditions) if len(c) == 1}
                thr = float(s.effect_threshold)
                conv = sign_conventions(keys, len(names), a.cells, seed + 1000)
                sources: Dict[str, Dict[str, Any]] = {"oracle": {"S": A_true}}
                fitted: Dict[str, Any] = {}
                for key, f in fit_signed(keys, X, U).items():
                    if "S" not in f:
                        sources[key] = f
                        continue
                    raw = sign_agreement(f["S"], A_true, k_top)
                    S = f["S"] * conv[key]
                    sources[key] = {"S": S}
                    fitted[key] = {**sign_agreement(S, A_true, k_top), "sign_agreement_raw": raw["sign_agreement"], "sign_flipped": conv[key] < 0}
                k_keep = {"true": k_top, "2n": 2 * len(names), "dense": None}[a.edges_kept]
                T_cache = {m: response_matrix(v["S"], k_keep if m != "oracle" else k_top) for m, v in sources.items() if "S" in v}
                for rname in cc.READOUTS[case]:
                    if rname not in names:
                        continue
                    r = names.index(rname)
                    cand = [(j, int(n)) for j, n in enumerate(ace.nodes) if int(n) != r and int(n) in k_of]
                    true_eff = np.array([s.total_effects[r, k_of[n]] for _, n in cand])
                    base = {"case": case, "variant": variant, "seed": seed, "readout": rname, "candidates": len(cand),
                            "inducers": int((true_eff >= thr).sum()), "movers": int((np.abs(true_eff) >= thr).sum())}
                    measured = np.array([ace.lfc[j, r] for j, _ in cand])
                    rows.append({**base, "method": "measured", "status": "ok", **{f"direct_{k}": v for k, v in ranking_metrics(true_eff, measured, thr).items()}})
                    rng = np.random.default_rng(seed)
                    rows.append({**base, "method": "chance", "status": "ok", **{f"direct_{k}": v for k, v in ranking_metrics(true_eff, rng.normal(size=len(cand)), thr).items()}})
                    for m, v in sources.items():
                        row = {**base, "method": m}
                        if "S" not in v:
                            row["status"] = "error: " + v["error"]
                            rows.append(row)
                            continue
                        S, T = v["S"], T_cache[m]
                        nodes = [n for _, n in cand]
                        direct = -S[nodes, r]
                        prop = -T[r, nodes]
                        row["status"] = "ok"
                        row.update({f"direct_{k}": x for k, x in ranking_metrics(true_eff, direct, thr).items()})
                        row.update({f"prop_{k}": x for k, x in ranking_metrics(true_eff, prop, thr).items()})
                        row.update(fitted.get(m, {}))
                        rows.append(row)
                print(case, variant, seed, "done in %.0fs" % (time.time() - t0), flush=True)
                if a.out:
                    dump(rows, a.out)
    if a.out:
        dump(rows, a.out)


def render(path: str) -> None:
    allrows = json.load(open(path))
    rows = [r for r in allrows if r.get("status") == "ok"]
    groups: Dict[Any, List[Dict[str, Any]]] = collections.defaultdict(list)
    for r in rows:
        groups[(r["case"], r["variant"])].append(r)

    def mean(v: List[Optional[float]]) -> Optional[float]:
        v = [x for x in v if x is not None]
        return float(np.mean(v)) if v else None

    def seedmean(rs: List[Dict[str, Any]], key: str) -> Optional[float]:
        """Mean over seeds of the mean over the readouts of a seed (the same unit as the intervals)."""
        per: Dict[int, List[float]] = collections.defaultdict(list)
        for x in rs:
            if x.get(key) is not None:
                per[x["seed"]].append(x[key])
        return float(np.mean([np.mean(v) for v in per.values()])) if per else None

    def fmt(v: Optional[float], nd: int = 2) -> str:
        return "-" if v is None else f"{v:.{nd}f}"
    for (case, variant), g in groups.items():
        seeds = sorted({r["seed"] for r in g})
        print(f"\n### {case} / {variant}: {len(seeds)} seeds\n")
        pairs = {(r["seed"], r["readout"]): r for r in g if r["method"] == "chance"}
        info = collections.defaultdict(list)
        for (sd, ro), r in pairs.items():
            info[ro].append(r["inducers"])
        print("Inducers per readout (true total effect >= +0.1, knockdowns other than the readout itself): "
              + "; ".join(f"{ro} {np.mean(v):.1f} (range {min(v)}-{max(v)}, {r['candidates']} knockdowns)" for ro, v in sorted(info.items())) + "\n")
        print("| ranking | AUROC direct | AUROC propagated (95% CI over seeds) | AUROC propagated minus measured (95% CI) | top-5 recall (prop.) | top-5 recall minus measured (95% CI) | rank of the strongest inducer (prop.) | Spearman (prop.) | movers AUROC (prop.) | sign right among recovered edges (raw / after the convention) |")
        print("|---|---|---|---|---|---|---|---|---|---|")
        by: Dict[str, List[Dict[str, Any]]] = collections.defaultdict(list)
        for r in g:
            by[r["method"]].append(r)

        def key_of(m: str) -> float:
            v = seedmean(by[m], "prop_auroc" if m not in ("measured", "chance") else "direct_auroc")
            return -(v if v is not None else -1.0)
        meas = {(r["seed"], r["readout"]): r for r in by["measured"]}

        def paired(rs: List[Dict[str, Any]], key: str, mkey: str) -> str:
            """Mean over seeds of (algorithm - measured), readouts averaged within a seed; bootstrap 95% interval over seeds."""
            per_seed: Dict[int, List[float]] = collections.defaultdict(list)
            for x in rs:
                mr = meas.get((x["seed"], x["readout"]))
                if mr is not None and x.get(key) is not None and mr.get(mkey) is not None:
                    per_seed[x["seed"]].append(x[key] - mr[mkey])
            d = np.array([np.mean(v) for v in per_seed.values()])
            if len(d) < 3:
                return "-"
            rng = np.random.default_rng(0)
            boots = np.sort([rng.choice(d, len(d)).mean() for _ in range(2000)])
            return f"{d.mean():+.2f} [{boots[50]:+.2f}, {boots[1949]:+.2f}]"
        def with_ci(rs: List[Dict[str, Any]], key: str) -> str:
            per_seed: Dict[int, List[float]] = collections.defaultdict(list)
            for x in rs:
                if x.get(key) is not None:
                    per_seed[x["seed"]].append(x[key])
            d = np.array([np.mean(v) for v in per_seed.values()])
            if len(d) < 3:
                return "-"
            rng = np.random.default_rng(0)
            boots = np.sort([rng.choice(d, len(d)).mean() for _ in range(2000)])
            return f"{d.mean():.2f} [{boots[50]:.2f}, {boots[1949]:.2f}]"
        ref = {"measured": "measured log-fold change (no network)", "oracle": "oracle: the true signed network", "chance": "chance"}
        for m in sorted(by, key=key_of):
            rs = by[m]
            name = ref.get(m, f"`{m}`")
            if m not in ref and mean([1.0 if x.get("sign_flipped") else 0.0 for x in rs]) > 0.5:
                name += " (sign flipped)"
            if m in ("measured", "chance"):
                print(f"| {name} | {with_ci(rs, 'direct_auroc')} | - | - | {fmt(seedmean(rs, 'direct_top5_recall'))} | - | {fmt(seedmean(rs, 'direct_best_rank'), 1)} | "
                      f"{fmt(seedmean(rs, 'direct_spearman'))} | {fmt(seedmean(rs, 'direct_mover_auroc'))} | - |")
                continue
            print(f"| {name} | {fmt(seedmean(rs, 'direct_auroc'))} | {with_ci(rs, 'prop_auroc')} | {paired(rs, 'prop_auroc', 'direct_auroc')} | "
                  f"{fmt(seedmean(rs, 'prop_top5_recall'))} | {paired(rs, 'prop_top5_recall', 'direct_top5_recall')} | "
                  f"{fmt(seedmean(rs, 'prop_best_rank'), 1)} | {fmt(seedmean(rs, 'prop_spearman'))} | {fmt(seedmean(rs, 'prop_mover_auroc'))} | "
                  f"{fmt(seedmean(rs, 'sign_agreement_raw'))} / {fmt(seedmean(rs, 'sign_agreement'))} |")
    errors = [r for r in allrows if r.get("status") != "ok"]
    if errors:
        print(f"\n{len(errors)} fits failed: " + ", ".join(sorted({f"{r['method']} ({r['status']})" for r in errors})))


if __name__ == "__main__":
    main()
