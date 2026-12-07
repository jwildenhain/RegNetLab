"""
Regulon-style CellGemma test (docs/TODO.md, "regulon-style test of stress-response regulators"): CellGemma predicts the knockdown of 9 stress-response transcription regulators
(ATF4, DDIT3, ATF3, ATF6, XBP1, TP53, NFE2L2, FOXO3, CEBPB); 150 of their OmniPath targets are only read. Do the 25 algorithms recover the signed regulator -> target edges from this partial screen?

    python -I scripts/cellgemma_stress_regulons.py --pilot data/downloads/cellgemma/pilot --selection examples/cellgemma_stress_regulators --out docs/results/cellgemma_stress_regulons

Fixed before the generation and not changed afterwards (``examples/cellgemma_stress_regulators/``, ``docs/TODO.md``): the regulators, the 150 readouts, the reference (``reference_edges.tsv``: 327 signed
OmniPath TF-target edges regulator -> readout) and the decision rule. Decisions of this script, taken before any score was computed (the first run of this script is the one in the repository):
  * M[regulator, gene] = predicted change of the gene, mean over the 3 control cells (cells 0 to 2 of K562 ``controls_sample.json``); X = M^T [159 genes, 9 knockdowns];
    the regulators' own entry of X and U is the model's own predicted response. Where the model did not lower the regulator (own response >= 0, so the knockdown is not in the data at all), the entry is set to minus the median
    own response of the regulators it did lower (the convention of the drug sources of ``cellgemma_pathway_graphs.py``); the number of replaced entries is reported per prompt.
  * scoring: the 9 x 150 pairs regulator -> readout (1,350 pairs, 327 true: 24 % of pairs, so the best possible lift is 4.1); the other pairs are not ranked. AUPR and its lift over the share of true pairs, AUROC, precision of the top K
    pairs (K = 327), and p = share of 2,000 permutations of the readout labels of the reference (the same out-degree per regulator) whose AUPR is at least as high (+1 estimate).
  * algorithms: ``fit_partial`` of ``cellgemma_pathway_graphs.py`` (Jacobian-like algorithms through the PartialAdapter, inspre and llc_mean natively), cellbox and cpa_lite averaged over 10 seeds. Five baselines that read nothing
    about direction are reported but not counted in medians: the registered ``by_chance``, ``gene_features``, ``pearson`` and two own ones (``target_responsiveness``: mean |response| of the readout over the 9 knockdowns,
    ``regulator_strength``: mean |response| caused by the regulator): a method that only finds the genes that move whenever anything is perturbed is the failure mode of Result 2.
  * controls: the same 81 generations with the bare gene symbol (``symbol``) and with the knowledge-graph partners shuffled (``shuffled``); the difference of the lifts is paired over the 22 algorithms
    (one-sided sign-flip test, 20,000 flips, +1 estimate).
  * shared response: the analysis is repeated with the mean response of every gene over the 9 knockdowns removed (``centred``) and with the first principal component of M removed (``no_pc1``).
  * simulated counterpart: the 327-edge regulator -> readout graph (159 genes) simulated as a partial screen (the 9 regulators knocked down, 100 cells each, all genes read) with the simulator's anchored Hill kinetics
    (``calibrate_kinetics``), seeds 1 to 3, the same algorithms and scoring (cellbox / cpa_lite fitted once per seed).
  * decision rule (fixed in the TODO): **success** = median lift of the 22 algorithms >= 3 on the knowledge-graph prompt and above both controls (paired p < 0.05); **partial** = simulated median >= 3 and CellGemma between
    1.5 and 3; otherwise **no recovery**.
Writes ``<out>.json`` and ``<out>.md``; ``--render-only`` rebuilds the markdown. Input files are data (read, never executed).
"""
from __future__ import annotations

import argparse
import json
import sys
import time
import warnings
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "src"))

import cellgemma_pathway_graphs as cpg  # noqa: E402

from grn_sim.inference import registry  # noqa: E402

SOURCES = ("links", "symbol", "shuffled")
VARIANTS = ("as_predicted", "centred", "no_pc1")
N_NULL, N_FLIP, SEEDS, SIM_SEEDS, SIM_CELLS = 2000, 20000, 10, 3, 100
BASELINES = sorted(cpg.RANDOM | {"target_responsiveness", "regulator_strength"})


def load(pilot: Path, sel: Path) -> Dict[str, Any]:
    s = json.load(open(sel / "selection.json"))
    regs = [r["gene"] for r in s["regulators"]]
    readouts = list(s["readouts"])
    genes = regs + readouts
    ref = [ln.split("\t") for ln in open(sel / "reference_edges.tsv").read().split("\n")[1:] if ln]
    T = np.zeros((len(regs), len(readouts)), dtype=bool)
    sign = np.zeros((len(regs), len(readouts)))
    for g, t, sg in ref:
        T[regs.index(g), readouts.index(t)] = True
        sign[regs.index(g), readouts.index(t)] = float(sg)
    by: Dict[Tuple[str, str], List[Dict[str, Any]]] = defaultdict(list)
    for line in open(pilot / "stress_regulons.jsonl"):
        r = json.loads(line)
        by[(r["condition"], r["gene"])].append(r)
    M, facts = {}, {}
    for c in SOURCES:
        M[c] = np.array([[np.mean([r["delta"][h] for r in by[(c, g)]]) for h in genes] for g in regs])
        rows = [r for g in regs for r in by[(c, g)]]
        facts[c] = {"generations": len(rows), "cells_per_regulator": sorted({len(by[(c, g)]) for g in regs}), "hit_limit": int(sum(bool(r["hit_limit"]) for r in rows)),
                    "own_listed_lowered": int(sum(r["listed"].get(r["gene"]) == "down" for r in rows)),
                    "own_delta_negative": int(sum(r["delta"][r["gene"]] < 0 for r in rows)),
                    "genes_listed_mean": round(float(np.mean([r["n_up"] + r["n_down"] for r in rows])), 1),
                    "own_delta_mean_per_regulator": {g: round(float(np.mean([r["delta"][g] for r in by[(c, g)]])), 4) for g in regs}}
    return {"regs": regs, "readouts": readouts, "genes": genes, "T": T, "sign": sign, "M": M, "facts": facts, "selection": s}


def variant_matrix(M: np.ndarray, variant: str) -> np.ndarray:
    if variant == "centred":
        return M - M.mean(0, keepdims=True)
    if variant == "no_pc1":
        u, s, vt = np.linalg.svd(M, full_matrices=False)
        return M - s[0] * np.outer(u[:, 0], vt[0])
    return M.copy()


def partial_inputs(M: np.ndarray, n_regs: int) -> Tuple[np.ndarray, np.ndarray, int, float]:
    """M [9 knockdowns, 159 genes] -> X [genes, knockdowns], U (own entry only). Own entries >= 0 are replaced by minus the median own response of the lowered ones."""
    own = np.array([M[i, i] for i in range(n_regs)])
    neg = own[own < 0]
    typical = float(np.median(np.abs(neg))) if len(neg) else float(np.median(np.abs(M)))
    M = M.copy()
    n_rep = 0
    for i in range(n_regs):
        if M[i, i] >= 0:
            M[i, i] = -typical
            n_rep += 1
    X = M.T.copy()
    U = np.zeros_like(X)
    for i in range(n_regs):
        U[i, i] = M[i, i]
    return X, U, n_rep, typical


def baseline_scores(X: np.ndarray, n_regs: int) -> Dict[str, np.ndarray]:
    n = X.shape[0]
    resp = np.abs(X).mean(1)
    strength = np.zeros((n, n))
    for c in range(n_regs):
        strength[c, :] = np.abs(X[:, c]).mean()
    return {"target_responsiveness": np.tile(resp[None, :], (n, 1)), "regulator_strength": strength}


def evaluate(S: np.ndarray, T: np.ndarray, n_regs: int, rng: np.random.Generator | None) -> Dict[str, Any]:
    """S [genes, genes] |A| [regulator, target]; the pairs are regulator (rows 0..n_regs-1) -> readout (columns n_regs..)."""
    sub = S[:n_regs, n_regs:]
    y, s = T.ravel(), sub.ravel()
    k = int(y.sum())
    base = k / len(y)
    s = s + 1e-12 * np.random.default_rng(0).random(len(s))                  # break exact ties the same way for every score
    aupr = cpg.avg_precision(y, s)
    order = np.argsort(-s, kind="stable")
    res: Dict[str, Any] = {"edges": k, "pairs": len(y), "base": base, "aupr": aupr, "lift": aupr / base, "auroc": cpg.auroc(y, s), "p_at_k": float(y[order[:k]].mean())}
    if rng is not None:
        null = np.empty(N_NULL)
        for i in range(N_NULL):
            null[i] = cpg.avg_precision(T[:, rng.permutation(T.shape[1])].ravel(), s)
        res["p"] = float((1 + (null >= aupr).sum()) / (N_NULL + 1))
        res["null_lift"] = float(null.mean() / base)
    return res


def score_matrix(X: np.ndarray, U: np.ndarray, T: np.ndarray, n_regs: int, keys: List[str], rng: np.random.Generator, n_seeds: int) -> Dict[str, Any]:
    fits = cpg.fit_partial(X, U, keys, n_seeds=n_seeds)
    out: Dict[str, Any] = {}
    for k in keys:
        out[k] = {"error": fits[k]["error"]} if fits[k]["error"] else evaluate(fits[k]["S"], T, n_regs, rng)
    for k, S in baseline_scores(X, n_regs).items():
        out[k] = evaluate(S, T, n_regs, rng)
    return out


def med(res: Dict[str, Any], key: str = "lift") -> float:
    v = [r[key] for k, r in res.items() if k not in BASELINES and key in r]
    return float(np.median(v)) if v else float("nan")


def paired_p(a: Dict[str, Any], b: Dict[str, Any], rng: np.random.Generator) -> Dict[str, float]:
    ks = [k for k in a if k not in BASELINES and "lift" in a[k] and "lift" in b.get(k, {})]
    d = np.array([a[k]["lift"] - b[k]["lift"] for k in ks])
    obs = d.mean()
    flips = rng.choice([-1.0, 1.0], size=(N_FLIP, len(d)))
    null = (flips * d).mean(1)
    return {"n": len(ks), "mean_diff": float(obs), "median_diff": float(np.median(d)), "p": float((1 + (null >= obs).sum()) / (N_FLIP + 1)), "links_higher": int((d > 0).sum())}


def simulate(d: Dict[str, Any], keys: List[str]) -> Dict[str, Any]:
    from grn_sim.core.network import GeneNetwork
    from grn_sim.core.topology import NetworkTopology, TopologyType
    from grn_sim.evaluation import screen_benchmark as sb
    from grn_sim.perturbseq.calibration import calibrate_kinetics
    from grn_sim.perturbseq.pipeline import run_screen
    regs, genes, T, sign = d["regs"], d["genes"], d["T"], d["sign"]
    n, nr = len(genes), len(regs)
    A = np.zeros((n, n))
    A[:nr, nr:] = np.where(T, sign, 0.0)
    n_edges = int((A != 0).sum())
    per: List[Dict[str, Any]] = []
    for seed in range(1, SIM_SEEDS + 1):
        topo = NetworkTopology(adjacency=A.copy(), topology_type=TopologyType.HIERARCHICAL, k_av=n_edges / n, ratio=float((A > 0).sum()) / n_edges)
        net = GeneNetwork(topo, rng=np.random.default_rng(seed))
        calibrate_kinetics(net, spread=0.5, seed=seed)
        t0 = time.time()
        run = run_screen(net, mode="knockdown", cells_per_condition=SIM_CELLS, gene_names=genes, seed=seed, genes=list(range(nr)))
        X, U = sb.screen_inputs(run, "cells", seed).to_xu()
        print(f"  simulated seed {seed}: X {X.shape}, U {U.shape} in {time.time() - t0:.0f} s", flush=True)
        per.append({"seed": seed, "shape": list(X.shape), "algorithms": score_matrix(X, U, T, nr, keys, np.random.default_rng(100 + seed), 1)})
    return {"seeds": per}


def sim_median(res: Dict[str, Any]) -> float:
    per_alg: Dict[str, List[float]] = defaultdict(list)
    for sd in res["simulated"]["seeds"]:
        for k, r in sd["algorithms"].items():
            if k not in BASELINES and "lift" in r:
                per_alg[k].append(r["lift"])
    return float(np.median([np.mean(v) for v in per_alg.values()]))


def verdict(res: Dict[str, Any]) -> Dict[str, Any]:
    m = med(res["sources"]["as_predicted"]["links"]["algorithms"])
    pp = res["paired"]["as_predicted"]
    sm = sim_median(res)
    above = all(pp[c]["p"] < 0.05 and pp[c]["mean_diff"] > 0 for c in ("symbol", "shuffled"))
    outcome = "success" if m >= 3 and above else "partial" if sm >= 3 and 1.5 <= m < 3 else "no recovery"
    return {"median_lift_links": m, "above_both_controls": above, "simulated_median_lift": sm, "outcome": outcome}


def run(a: argparse.Namespace) -> Dict[str, Any]:
    warnings.filterwarnings("ignore")
    d = load(a.pilot, a.selection)
    keys = registry.keys()
    nr = len(d["regs"])
    rng = np.random.default_rng(20261207)
    res: Dict[str, Any] = {"generated": time.strftime("%Y-%m-%d"), "algorithms": keys, "baselines": BASELINES, "regulators": d["regs"], "readouts": len(d["readouts"]), "edges": int(d["T"].sum()),
                           "edges_per_regulator": {g: int(d["T"][i].sum()) for i, g in enumerate(d["regs"])}, "facts": d["facts"], "dropped": d["selection"]["dropped"],
                           "sources": {}, "paired": {}, "simulated": {}}
    for v in VARIANTS:
        res["sources"][v] = {}
        for c in SOURCES:
            X, U, n_rep, typical = partial_inputs(variant_matrix(d["M"][c], v), nr)
            print(f"== {v} / {c}: X {X.shape}, own entries replaced {n_rep} of {nr} (typical {typical:.3f})", flush=True)
            res["sources"][v][c] = {"own_replaced": n_rep, "own_typical": typical, "algorithms": score_matrix(X, U, d["T"], nr, keys, rng, SEEDS)}
        res["paired"][v] = {c: paired_p(res["sources"][v]["links"]["algorithms"], res["sources"][v][c]["algorithms"], rng) for c in ("symbol", "shuffled")}
    print("== simulated counterpart", flush=True)
    res["simulated"] = simulate(d, keys)
    res["verdict"] = verdict(res)
    return res


def render_text(res: Dict[str, Any]) -> str:
    L = ["# Stress-response regulators: 25 algorithms on CellGemma's predicted knockdowns (regulon-style test)", "",
         f"Generated {res['generated']} by `scripts/cellgemma_stress_regulons.py` from `data/downloads/cellgemma/pilot/stress_regulons.jsonl`. {len(res['regulators'])} regulators ({', '.join(res['regulators'])}) are knocked down "
         f"in CellGemma's K562 decoder (3 control cells each), {res['readouts']} of their OmniPath targets are only read; the reference is the {res['edges']} signed regulator -> target edges among them "
         "(the 9 x 150 = 1,350 regulator-target pairs are ranked; 24 % are true, so the best possible lift is 4.1). The design, the decisions and the decision rule were fixed before the generation "
         "(`docs/TODO.md`, `examples/cellgemma_stress_regulators/`); how everything is computed is in the script's docstring. All numbers: `cellgemma_stress_regulons.json`.", ""]
    v = res["verdict"]
    L += [f"**Outcome by the pre-set rule: {v['outcome']}.** Median lift of the 22 algorithms on the knowledge-graph prompt {v['median_lift_links']:.2f}x (success needs 3x and a paired p < 0.05 above both controls: "
          f"{'met' if v['above_both_controls'] else 'not met'}); simulated counterpart median {v['simulated_median_lift']:.2f}x.", "",
          "## What was run", "", "| prompt | generations | hit the 8,192-token limit | own gene listed as lowered | own response negative | genes listed per generation | own entries replaced |", "|---|---|---|---|---|---|---|"]
    for c in SOURCES:
        f = res["facts"][c]
        L.append(f"| {c} | {f['generations']} | {f['hit_limit']} | {f['own_listed_lowered']} | {f['own_delta_negative']} | {f['genes_listed_mean']} | {res['sources']['as_predicted'][c]['own_replaced']} of {len(res['regulators'])} |")
    L += ["", "Reference edges per regulator: " + ", ".join(f"{g} {n}" for g, n in res["edges_per_regulator"].items()) + ". Dropped by the rule: "
          + (", ".join(f"{x['gene']} ({x['reason']})" for x in res["dropped"]) or "none") + ".", "",
          "## Summary (median over the 22 algorithms that read the data; baselines are in the tables only)", "",
          "| variant | prompt | median lift | chance lift | median AUROC | best algorithm (lift) | algorithms with p < 0.05 |", "|---|---|---|---|---|---|---|"]
    for var in VARIANTS:
        for c in SOURCES:
            al = res["sources"][var][c]["algorithms"]
            ok = {k: r for k, r in al.items() if k not in BASELINES and "lift" in r}
            b = max(ok, key=lambda k: ok[k]["lift"])
            L.append(f"| {var} | {c} | {med(al):.2f}x | {med(al, 'null_lift'):.2f}x | {med(al, 'auroc'):.2f} | `{b}` ({ok[b]['lift']:.2f}x) | {sum(r['p'] < 0.05 for r in ok.values())} of {len(ok)} |")
    sim: Dict[str, List[float]] = defaultdict(list)
    for sd in res["simulated"]["seeds"]:
        for k, r in sd["algorithms"].items():
            if "lift" in r:
                sim[k].append(r["lift"])
    simm = {k: float(np.mean(x)) for k, x in sim.items()}
    sv = [x for k, x in simm.items() if k not in BASELINES]
    L += ["", f"Simulated counterpart (same graph, partial screen of the 9 regulators, {SIM_SEEDS} seeds): median {np.median(sv):.2f}x, best {max(sv):.2f}x.", "",
          "## Knowledge-graph prompt against the controls (paired over the 22 algorithms)", "", "| variant | control | mean lift difference | algorithms with links higher | p (one-sided) |", "|---|---|---|---|---|"]
    for var in VARIANTS:
        for c in ("symbol", "shuffled"):
            p = res["paired"][var][c]
            L.append(f"| {var} | {c} | {p['mean_diff']:+.3f} | {p['links_higher']} of {p['n']} | {p['p']:.4f} |")
    L += ["", "## Per algorithm (variant `as_predicted`): lift (p)", "", "| algorithm | links | symbol | shuffled | simulated |", "|---|---|---|---|---|"]
    order = sorted(res["algorithms"] + BASELINES, key=lambda k: -res["sources"]["as_predicted"]["links"]["algorithms"][k].get("lift", -1))
    for k in dict.fromkeys(order):
        cells = []
        for c in SOURCES:
            r = res["sources"]["as_predicted"][c]["algorithms"][k]
            cells.append(f"{r['lift']:.2f}x ({r['p']:.3f})" if "lift" in r else "-")
        L.append(f"| `{k}`{' (baseline)' if k in BASELINES else ''} | {' | '.join(cells)} | {f'{simm[k]:.2f}x' if k in simm else '-'} |")
    return "\n".join(L) + "\n"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pilot", type=Path, default=Path("data/downloads/cellgemma/pilot"))
    ap.add_argument("--selection", type=Path, default=Path("examples/cellgemma_stress_regulators"))
    ap.add_argument("--out", type=Path, default=Path("docs/results/cellgemma_stress_regulons"))
    ap.add_argument("--render-only", action="store_true")
    a = ap.parse_args()
    out = Path(str(a.out))
    if a.render_only:
        out.with_suffix(".md").write_text(render_text(json.load(open(f"{out}.json"))))
        return
    res = run(a)
    Path(f"{out}.json").write_text(json.dumps(res, indent=1, sort_keys=True))
    out.with_suffix(".md").write_text(render_text(json.load(open(f"{out}.json"))))


if __name__ == "__main__":
    main()
