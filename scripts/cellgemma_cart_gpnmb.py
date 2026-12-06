"""
The CAR T and GPNMB CellGemma knockdown runs (66 genes, K562 decoder, one control cell): do the 25 registered algorithms recover the curated edges of the two case networks
from CellGemma's predicted knockdowns, and does the knowledge-graph prompt matter?

    python -I scripts/cellgemma_cart_gpnmb.py --pilot data/downloads/cellgemma/pilot --omnipath data/downloads/omnipath \
        --cases docs/results/cellgemma_cases.json --out docs/results/cellgemma_cart_gpnmb

Writes ``<out>.json`` (every number) and ``<out>.md``; ``--render-only`` rebuilds the markdown from an existing json.

Input: ``cart_gpnmb.jsonl``, one record per knockdown and prompt condition: ``links`` (symbols plus knowledge-graph partner sentences) and ``shuffled`` (the same
prompt with the partners shuffled between genes, the control). The 66 genes are the union of the ``extended`` node lists of ``car_t_signaling`` and ``gpnmb_thyroid``
that CellGemma's K562 panel has; the protein-level nodes (``GPNMB_surf``, ``CAR_CD3Z``, ``CAR_41BB``) and the genes outside the panel (PTEN, ID3, ZAP70, TNF) are not in the matrices.

Per case, source and algorithm: M[knockdown, response] = predicted change of the response gene (one cell, so nothing is averaged), X = M^T and U = diag(diag(X)) (the
convention of ``cellgemma_pathway_graphs.py``, whose ``fit_all`` fits the algorithm and orients its output to |A|[regulator, target]; cellbox and cpa_lite are averaged over 20 seeds).
Scores are compared with three references, each over the ordered pairs of its own gene set (no self edges):
  supported / extended   the curated edge tables of ``grn_sim.benchmarks.cellgemma_cases`` (edges whose two genes are in the matrices; the sign is not scored)
  omnipath               every directed OmniPath edge (signalling and TF-target tables) between two genes of the extended set (the curated tables were revised with
                         OmniPath, so this reference is not independent of them)
Metrics: AUPR and its lift over the share of true pairs, AUROC, precision of the top K pairs (K = number of true edges), and p = share of 2,000 permutations of the
gene labels of the reference (same number of edges, same degrees) whose AUPR is at least as high (the +1 estimate); p values are not corrected for the number of tests.
A lift of 1 is slightly below chance on networks this small: the mean AUPR of a random ranking is 1.03 to 1.13 times the share of true pairs here (``null_lift``, the mean of the
permutation AUPRs over the share), and a single random ranking scatters widely around that (the ``by_chance`` row: 1.1 to 1.4), so judge a lift against its ``null_lift`` and p.
The simulated comparison is ``docs/results/cellgemma_cases.json`` (the same networks, simulated knockdown screens, three seeds).
All inputs are data files (read as data, never executed).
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
from check_cases_against_omnipath import load_db  # noqa: E402

from grn_sim.benchmarks import cellgemma_cases as cc  # noqa: E402
from grn_sim.inference import registry  # noqa: E402

SOURCES = ("links", "shuffled")
N_NULL = 2000
NULL_SEED = {"gpnmb_thyroid": 20261206, "car_t_signaling": 20261207}      # one stream per case; sources and references follow in a fixed order
RANDOM = sorted(cpg.RANDOM)                                              # baselines that know nothing about the data's direction


def load_runs(path: Path) -> Tuple[Dict[str, Dict[str, Dict[str, float]]], Dict[str, Dict[str, Any]]]:
    """delta[source][gene][response] and per-source run facts (rows, token-limit hits, own gene listed as lowered)."""
    delta: Dict[str, Dict[str, Dict[str, float]]] = {s: {} for s in SOURCES}
    facts: Dict[str, Dict[str, Any]] = {s: defaultdict(int) for s in SOURCES}
    for line in open(path):
        r = json.loads(line)
        s = r["condition"]
        delta[s][r["gene"]] = {h: float(v) for h, v in r["delta"].items()}
        facts[s]["rows"] += 1
        facts[s]["hit_limit"] += int(bool(r["hit_limit"]))
        facts[s]["own_lowered"] += int(r["listed"].get(r["gene"]) == "down")
        facts[s]["own_delta_negative"] += int(r["delta"][r["gene"]] < 0)
        facts[s]["genes_listed_mean"] += (r["n_up"] + r["n_down"]) / 1.0
    for s in SOURCES:
        facts[s]["genes_listed_mean"] = round(facts[s]["genes_listed_mean"] / max(1, facts[s]["rows"]), 1)
        facts[s] = dict(facts[s])
    return delta, facts


def reference_masks(case: str, nodes: List[str], sig: Dict, tfdb: Dict) -> Dict[str, Dict[str, Any]]:
    """For each reference: the genes it covers (a list of indices into ``nodes``), the boolean [regulator, target] truth over ``nodes`` and the edges dropped."""
    idx = {g: i for i, g in enumerate(nodes)}
    out: Dict[str, Dict[str, Any]] = {}
    for variant in cc.VARIANTS:
        names, _, edges = cc.case_adjacency(case, variant)
        cover = [idx[g] for g in names if g in idx]
        T = np.zeros((len(nodes), len(nodes)), dtype=bool)
        kept = 0
        for e in edges:
            if e.regulator in idx and e.target in idx:
                T[idx[e.regulator], idx[e.target]] = True
                kept += 1
        out[variant] = {"cover": cover, "T": T, "edges": kept, "edges_dropped": len(edges) - kept, "genes_dropped": [g for g in names if g not in idx],
                        "tiers": {t: cc.edge_tier_masks(nodes, [e for e in edges if e.regulator in idx and e.target in idx])[t] for t in ("T1", "T2", "T3", "DB")}}
    cover = [idx[g] for g in cc.case_adjacency(case, "extended")[0] if g in idx]
    T = np.zeros((len(nodes), len(nodes)), dtype=bool)
    for (a, b) in list(sig) + list(tfdb):
        if a in idx and b in idx and a != b and idx[a] in cover and idx[b] in cover:
            T[idx[a], idx[b]] = True
    out["omnipath"] = {"cover": cover, "T": T, "edges": int(T.sum()), "edges_dropped": 0, "genes_dropped": [], "tiers": {}}
    return out


def evaluate(S: np.ndarray, ref: Dict[str, Any], rng: np.random.Generator) -> Dict[str, Any]:
    cover = ref["cover"]
    sub = np.ix_(cover, cover)
    Ssub, Tsub = S[sub], ref["T"][sub]
    n = len(cover)
    off = ~np.eye(n, dtype=bool)
    s, y = Ssub[off], Tsub[off]
    k = int(y.sum())
    base = k / (n * (n - 1))
    res: Dict[str, Any] = {"n": n, "edges": k, "base": base}
    if k == 0 or k == len(y):
        return res
    order = np.argsort(-s, kind="stable")
    aupr = cpg.avg_precision(y, s)
    res.update({"aupr": aupr, "lift": aupr / base, "auroc": cpg.auroc(y, s), "p_at_k": float(y[order[:k]].mean())})
    null = np.empty(N_NULL)
    for i in range(N_NULL):
        perm = rng.permutation(n)
        null[i] = cpg.avg_precision(Tsub[np.ix_(perm, perm)][off], s)
    res["p"] = float((1 + (null >= aupr).sum()) / (N_NULL + 1))
    res["null_lift"] = float(null.mean() / base)
    for t, m in ref["tiers"].items():
        mt = m[sub][off]
        if mt.any():
            hit = np.zeros(len(y), dtype=bool)
            hit[order[:k]] = True
            res[f"recall_{t}"] = float(hit[mt].mean())
            res[f"n_{t}"] = int(mt.sum())
    return res


def simulated_lifts(path: Path) -> Dict[str, Dict[str, Dict[str, float]]]:
    """case -> variant -> algorithm -> lift (mean AUPR over the seeds / mean base rate), from the simulated screens."""
    by: Dict[Tuple[str, str, str], List[Dict[str, Any]]] = defaultdict(list)
    for r in json.load(open(path)):
        if r.get("status") == "ok":
            by[(r["case"], r["variant"], r["method"])].append(r)
    out: Dict[str, Dict[str, Dict[str, float]]] = defaultdict(lambda: defaultdict(dict))
    for (case, variant, m), rs in by.items():
        out[case][variant][m] = float(np.mean([x["aupr"] for x in rs]) / np.mean([x["base"] for x in rs]))
    return out


def run(a: argparse.Namespace) -> Dict[str, Any]:
    warnings.filterwarnings("ignore")
    delta, facts = load_runs(a.pilot / "cart_gpnmb.jsonl")
    sig = load_db([a.omnipath / "signaling_interactions.tsv"])
    tfdb = load_db([a.omnipath / "tf_target_interactions.tsv"])
    sim = simulated_lifts(a.cases)
    keys = registry.keys()
    panel = set(delta["links"])
    res: Dict[str, Any] = {"generated": time.strftime("%Y-%m-%d"), "algorithms": keys, "random": RANDOM, "n_null": N_NULL, "facts": facts, "genes": len(panel), "cases": {}}
    for case in cc.CASES:
        names = cc.case_adjacency(case, "extended")[0]
        nodes = [g for g in names if g in panel]
        refs = reference_masks(case, nodes, sig, tfdb)
        rng = np.random.default_rng(NULL_SEED[case])
        block: Dict[str, Any] = {"nodes": nodes, "dropped_genes": [g for g in names if g not in panel],
                                 "references": {k: {"genes": len(v["cover"]), "edges": v["edges"], "edges_dropped": v["edges_dropped"], "genes_dropped": v["genes_dropped"]} for k, v in refs.items()},
                                 "sources": {}}
        for src in SOURCES:
            M = np.array([[delta[src][g][h] for h in nodes] for g in nodes])
            print(f"== {case} / {src}: {len(nodes)} genes", flush=True)
            fits = cpg.fit_all(M, keys)
            per: Dict[str, Any] = {}
            for k in keys:
                if fits[k]["error"]:
                    per[k] = {"error": fits[k]["error"]}
                    continue
                per[k] = {"refs": {name: evaluate(fits[k]["S"], ref, rng) for name, ref in refs.items()}}      # run times are not stored: the json must be the same on every run
            off = ~np.eye(len(nodes), dtype=bool)
            block["sources"][src] = {"algorithms": per, "mean_abs_delta": float(np.abs(M[off]).mean()), "own_delta_mean": float(np.diag(M).mean())}
        a_, b_ = (np.array([[delta[s][g][h] for h in nodes] for g in nodes]) for s in SOURCES)
        offm = ~np.eye(len(nodes), dtype=bool)
        block["links_vs_shuffled_pearson"] = float(np.corrcoef(a_[offm], b_[offm])[0, 1])
        block["simulated_lift"] = {v: sim[case].get(v, {}) for v in cc.VARIANTS}
        res["cases"][case] = block
    return res


def _med(v: List[float]) -> float:
    return float(np.median(v)) if v else float("nan")


def summary(res: Dict[str, Any], case: str, ref: str, src: str) -> Dict[str, Any]:
    ok = [k for k in res["algorithms"] if k not in res["random"] and "refs" in res["cases"][case]["sources"][src]["algorithms"][k]]
    rows = {k: res["cases"][case]["sources"][src]["algorithms"][k]["refs"][ref] for k in ok}
    lifts = [r["lift"] for r in rows.values() if "lift" in r]
    ps = [r["p"] for r in rows.values() if "p" in r]
    best = max(rows, key=lambda k: rows[k].get("lift", -1))
    return {"median_lift": _med(lifts), "chance_lift": _med([r["null_lift"] for r in rows.values() if "null_lift" in r]), "best": best, "best_lift": rows[best].get("lift", float("nan")), "n_p05": int(sum(p < 0.05 for p in ps)), "n": len(ps)}


def render_text(res: Dict[str, Any]) -> str:
    L: List[str] = []
    f = res["facts"]
    L += ["# CAR T and GPNMB: 25 algorithms on CellGemma's predicted knockdowns", "",
          f"Generated {res['generated']} by `scripts/cellgemma_cart_gpnmb.py` from `data/downloads/cellgemma/pilot/cart_gpnmb.jsonl` ({res['genes']} genes, K562 decoder, one control cell per prompt). "
          "All numbers are in `cellgemma_cart_gpnmb.json`. What is compared and how is in the script's docstring. A lift is AUPR divided by the share of true gene pairs; "
          "on networks this small the mean of a random ranking is a little above 1 (the 'chance' column: the mean over 2,000 permutations of the reference's gene labels), and one random ranking scatters widely around it (see the `by_chance` row), so a lift counts against its chance value and its p.", "",
          "## What was run", "",
          "| prompt | knockdowns | hit the 8,192-token limit | own gene listed as lowered | own response negative | genes listed per knockdown |", "|---|---|---|---|---|---|"]
    for s in SOURCES:
        L.append(f"| {'knowledge-graph partners' if s == 'links' else 'partners shuffled (control)'} | {f[s]['rows']} | {f[s]['hit_limit']} | {f[s]['own_lowered']} | {f[s]['own_delta_negative']} | {f[s]['genes_listed_mean']} |")
    L += ["", "Reference sets (genes of the extended network that CellGemma's K562 panel has; edges whose two genes are in the matrices):", "",
          "| case | genes in the matrices | not in the panel | supported edges | extended edges | OmniPath edges between the genes |", "|---|---|---|---|---|---|"]
    for case, b in ((c, res["cases"][c]) for c in cc.CASES):
        r = b["references"]
        L.append(f"| `{case}` | {len(b['nodes'])} | {', '.join(b['dropped_genes'])} | {r['supported']['edges']} of {r['supported']['edges'] + r['supported']['edges_dropped']} | "
                 f"{r['extended']['edges']} of {r['extended']['edges'] + r['extended']['edges_dropped']} | {r['omnipath']['edges']} |")
    L += ["", "## Summary (22 algorithms that read the data; the three direction-blind baselines are in the tables but not in these numbers)", "",
          "| case | reference | prompt | median lift | chance lift | best algorithm (lift) | algorithms with p < 0.05 | simulated screen: median / best lift |", "|---|---|---|---|---|---|---|---|"]
    for case, b in ((c, res["cases"][c]) for c in cc.CASES):
        for ref in ("supported", "extended", "omnipath"):
            for s in SOURCES:
                sm = summary(res, case, ref, s)
                simv = b["simulated_lift"].get(ref, {})
                sims = [v for k, v in simv.items() if k not in res["random"]]
                simtxt = f"{_med(sims):.1f}x / {max(sims):.1f}x" if sims else "-"
                L.append(f"| `{case}` | {ref} | {s} | {sm['median_lift']:.2f}x | {sm['chance_lift']:.2f}x | `{sm['best']}` ({sm['best_lift']:.2f}x) | {sm['n_p05']} of {sm['n']} | {simtxt if s == 'links' else ''} |")
    L += ["", "With 22 algorithms and a threshold of 0.05, about one algorithm per row is expected below it by chance; the algorithms are not independent, so read the count as a rough guide, not a test.", ""]
    for case, b in ((c, res["cases"][c]) for c in cc.CASES):
        L += [f"## {case}", "", f"Correlation of CellGemma's predicted changes with and without the partner sentences (off-diagonal, {len(b['nodes'])} genes): {b['links_vs_shuffled_pearson']:.2f}.", ""]
        for ref in ("extended", "omnipath"):
            e = b["references"][ref]
            L += [f"### against `{ref}` ({e['edges']} edges among {e['genes']} genes)", "",
                  "| algorithm | knowledge-graph prompt: AUPR (lift, p) | shuffled partners: AUPR (lift, p) | simulated screen lift |", "|---|---|---|---|"]
            order = sorted(res["algorithms"], key=lambda k: -(b["sources"]["links"]["algorithms"][k].get("refs", {}).get(ref, {}).get("lift", -1)))
            for k in order:
                cells = []
                for s in SOURCES:
                    r = b["sources"][s]["algorithms"][k].get("refs", {}).get(ref, {})
                    cells.append(f"{r['aupr']:.3f} ({r['lift']:.2f}x, chance {r['null_lift']:.2f}x, p {r['p']:.3f})" if "aupr" in r else "-")
                sim_ref = ref if ref in b["simulated_lift"] else None
                sv = b["simulated_lift"].get(sim_ref, {}).get(k) if sim_ref else None
                L.append(f"| `{k}`{' (baseline)' if k in res['random'] else ''} | {cells[0]} | {cells[1]} | {f'{sv:.1f}x' if sv else '-'} |")
            L.append("")
    return "\n".join(L) + "\n"


def render(res: Dict[str, Any], out: Path) -> None:
    out.with_suffix(".md").write_text(render_text(res))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pilot", type=Path)
    ap.add_argument("--omnipath", type=Path)
    ap.add_argument("--cases", type=Path, default=Path("docs/results/cellgemma_cases.json"))
    ap.add_argument("--out", type=Path, default=Path("docs/results/cellgemma_cart_gpnmb"))
    ap.add_argument("--render-only", action="store_true")
    a = ap.parse_args()
    out = Path(str(a.out))
    if a.render_only:
        render(json.load(open(f"{out}.json")), out)
        return
    res = run(a)
    Path(f"{out}.json").write_text(json.dumps(res, indent=1, sort_keys=True))
    render(res, out)


if __name__ == "__main__":
    main()
