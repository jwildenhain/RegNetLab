"""
Does choosing different genes within a pathway set improve CellGemma's results?

    python -I scripts/cellgemma_gene_selection.py --consolidated docs/results/cellgemma_consolidated \
        --triggered docs/results/cellgemma_triggered_genes.json --out docs/results/cellgemma_gene_selection

Reads the consolidated data only (``consolidate_cellgemma_data.py``; no other data). For every set that has measured Replogle K562 knockdowns, the pool is the genes with both a
CellGemma prediction and a measured knockdown. Gene subsets are defined by criteria fixed before looking at any result:
  all          every gene of the pool (the baseline)
  triggered    measured knockdown moves more genes (|z| >= 5) than 99% of non-targeting rows (cellgemma_triggered_genes.py)
  lowered      CellGemma lists the knocked-down gene itself as lowered
  no_limit     none of CellGemma's generations for the gene hit the 8,192-token limit
  specific     CellGemma's response is less generic than the median (Spearman with the mean response of all other knockdowns below the median)
  triggered+lowered   both of the first two
Outcomes per subset:
  agreement   mean over the subset's genes of Spearman(CellGemma row, measured row) over the other genes of the set, both centred on the mean of their kind
  retrieval   mean normalised rank of the gene's own measured profile among all measured profiles of the pool when ranked by similarity to CellGemma's profile (0.5 = chance, lower is better)
  edges       25 registered algorithms fitted on the subset x subset matrix (one training seed; CellBox / CPA-Lite are not averaged), AUPR x against OmniPath edges among the subset:
              median over the 22 non-baseline algorithms and the best of them, for the CellGemma matrix and for the measured matrix
Each subset statistic is compared with the same statistic on ``--null`` random subsets of the same size drawn from the pool (agreement / retrieval: 10,000 draws), one-sided p.
Many subsets and outcomes are tested here: read p values as exploratory (about one in twenty comes out below 0.05 by chance).
"""
from __future__ import annotations

import argparse
import contextlib
import io
import json
import sys
import time
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cellgemma_pathway_graphs as G  # noqa: E402

G.SEEDS = 1                                                               # one training seed per fit (the same for the subset and for its random draws)
RAND = G.RANDOM
N_DRAW = 10000


def rho(a: np.ndarray, b: np.ndarray) -> float:
    ok = ~(np.isnan(a) | np.isnan(b))
    if ok.sum() < 8 or np.ptp(a[ok]) == 0 or np.ptp(b[ok]) == 0:
        return float("nan")
    return float(spearmanr(a[ok], b[ok])[0])


def per_gene(cg: np.ndarray, me: np.ndarray, pool: List[int]) -> Dict[str, np.ndarray]:
    """agreement and retrieval rank of every pool gene (matrices restricted to the pool rows, columns centred on the pool mean)."""
    C, M = cg[pool].copy(), me[pool].copy()
    C -= np.nanmean(C, axis=0, keepdims=True)
    M -= np.nanmean(M, axis=0, keepdims=True)
    k = len(pool)
    agree, retr = np.full(k, np.nan), np.full(k, np.nan)
    for a, g in enumerate(pool):
        keep = np.ones(C.shape[1], bool)
        keep[g] = False
        agree[a] = rho(C[a][keep], M[a][keep])
        sims = np.full(k, np.nan)
        for b, j in enumerate(pool):
            kk = keep.copy()
            kk[j] = False
            sims[b] = rho(C[a][kk], M[b][kk])
        ok = ~np.isnan(sims)
        if ok[a] and ok.sum() >= 5:
            retr[a] = (1 + int((sims[ok] > sims[a]).sum()) - 0.5) / ok.sum()
    return {"agreement": agree, "retrieval": retr}


def edge_stat(M: np.ndarray, edge: np.ndarray, keys: List[str]) -> Dict[str, float] | None:
    """AUPR x of the algorithms fitted on the square matrix M against edge [regulator, target]: median over non-baseline algorithms and the best one."""
    off = ~np.eye(len(M), dtype=bool)
    y = edge[off].astype(bool)
    if y.sum() < 3 or y.all() or np.isnan(M).any():
        return None
    with contextlib.redirect_stdout(io.StringIO()):
        fits = G.fit_all(M, keys)
    prev = float(y.mean())
    rng = np.random.default_rng(0)
    vals = []
    for k, f in fits.items():
        if f["S"] is None or k in RAND:
            continue
        vals.append(G.avg_precision(y, f["S"][off] + 1e-12 * rng.random(off.sum())) / prev)
    return {"median": float(np.median(vals)), "best": float(np.max(vals))} if vals else None


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--consolidated", type=Path, required=True)
    ap.add_argument("--triggered", type=Path, required=True)
    ap.add_argument("--out", type=Path, default=Path("docs/results/cellgemma_gene_selection"))
    ap.add_argument("--null", type=int, default=40, help="random subsets per size for the edge-recovery statistics")
    ap.add_argument("--min-size", type=int, default=8)
    a = ap.parse_args()
    Z = np.load(a.consolidated / "profiles.npz")
    trig = json.load(open(a.triggered))
    keys = G.registry.keys()
    rng = np.random.default_rng(7)
    out: Dict[str, Any] = {"generated": time.strftime("%Y-%m-%d"), "null_draws_edges": a.null, "sets": {}}
    for sid in trig["sets"]:
        if f"{sid}__cg_links" not in Z.files or f"{sid}__measured" not in Z.files:
            continue
        cg, me, edge = Z[f"{sid}__cg_links"], Z[f"{sid}__measured"], Z[f"{sid}__omnipath_edge"]
        inputs, names = list(Z[f"{sid}__inputs"]), list(Z[f"{sid}__genes"])
        tg = {g["input"]: g for g in trig["sets"][sid]["genes"]}
        pool = [i for i in range(len(inputs)) if not np.isnan(cg[i]).all() and not np.isnan(me[i]).all()]
        if len(pool) < 2 * a.min_size:
            out["sets"][sid] = {"pool": len(pool), "note": f"pool below {2 * a.min_size} genes: no subset analysis"}
            print(sid, out["sets"][sid]["note"], flush=True)
            continue
        pg = per_gene(cg, me, pool)
        def flag(g: str, k: str) -> bool:
            return bool(tg.get(g, {}).get(k))
        generic = np.array([tg.get(inputs[i], {}).get("cellgemma", {}).get("rho_generic", np.nan) for i in pool], float)
        crit = {"all": np.ones(len(pool), bool),
                "triggered": np.array([flag(inputs[i], "triggered") for i in pool]),
                "lowered": np.array([bool(tg.get(inputs[i], {}).get("cellgemma", {}).get("own_lowered")) for i in pool]),
                "no_limit": np.array([tg.get(inputs[i], {}).get("cellgemma", {}).get("hit_limit", 1.0) == 0 for i in pool]),
                "specific": generic < np.nanmedian(generic)}
        crit["triggered+lowered"] = crit["triggered"] & crit["lowered"]
        res: Dict[str, Any] = {"pool": len(pool), "criteria": {}}
        for name, m in crit.items():
            sub = np.flatnonzero(m)
            rec: Dict[str, Any] = {"n": int(len(sub)), "genes": [names[pool[b]] for b in sub]}
            if len(sub) >= a.min_size:
                for oc, lower_better in (("agreement", False), ("retrieval", True)):
                    v = pg[oc]
                    obs = round(float(np.nanmean(v[sub])), 9)
                    if len(sub) == len(pool):                          # the subset is the pool: every random draw is the same set, so there is nothing to compare
                        rec[oc] = {"value": round(obs, 3), "random_mean": round(obs, 3), "p": None}
                        continue
                    draws = np.round([np.nanmean(v[rng.choice(len(pool), len(sub), replace=False)]) for _ in range(N_DRAW)], 9)
                    rec[oc] = {"value": round(obs, 3), "random_mean": round(float(draws.mean()), 3),
                               "p": round(float((np.sum(draws <= obs) if lower_better else np.sum(draws >= obs)) + 1) / (N_DRAW + 1), 4)}
                for src, M in (("cellgemma", cg), ("measured", me)):
                    ids = [pool[b] for b in sub]
                    obs = edge_stat(M[np.ix_(ids, ids)], edge[np.ix_(ids, ids)], keys)
                    if obs is None:
                        continue
                    if len(sub) == len(pool):                          # no random subsets of the whole pool
                        rec[f"edges_{src}"] = {"edges_in_subset": int(edge[np.ix_(ids, ids)].sum()), "n_random": 0, **{f"{st}_aupr_x": round(obs[st], 2) for st in ("median", "best")}}
                        continue
                    nul = []
                    for _ in range(a.null * 3):
                        if len(nul) >= a.null:
                            break
                        pick = [pool[b] for b in rng.choice(len(pool), len(sub), replace=False)]
                        s = edge_stat(M[np.ix_(pick, pick)], edge[np.ix_(pick, pick)], keys)
                        if s:
                            nul.append(s)
                    if len(nul) >= 10:
                        rec[f"edges_{src}"] = {"edges_in_subset": int(edge[np.ix_(ids, ids)].sum()), "n_random": len(nul),
                                               **{f"{st}_aupr_x": round(obs[st], 2) for st in ("median", "best")},
                                               **{f"{st}_random_mean": round(float(np.mean([x[st] for x in nul])), 2) for st in ("median", "best")},
                                               **{f"{st}_p": round(float((sum(1 for x in nul if x[st] >= obs[st]) + 1) / (len(nul) + 1)), 3) for st in ("median", "best")}}
            res["criteria"][name] = rec
            print(sid, name, json.dumps({k: v for k, v in rec.items() if k != "genes"}), flush=True)
        res["per_gene"] = {names[pool[b]]: {"agreement": None if np.isnan(pg["agreement"][b]) else round(float(pg["agreement"][b]), 3),
                                            "retrieval": None if np.isnan(pg["retrieval"][b]) else round(float(pg["retrieval"][b]), 3)} for b in range(len(pool))}
        out["sets"][sid] = res
    a.out.parent.mkdir(parents=True, exist_ok=True)
    json.dump(out, open(f"{a.out}.json", "w"), separators=(",", ":"))
    Path(f"{a.out}.md").write_text(render(out))
    print("wrote", f"{a.out}.json and .md")


def _perturbations(folder: Path, sid: str) -> List[Dict[str, str]]:
    import csv
    return [r for r in csv.DictReader(open(folder / "perturbations.tsv"), delimiter="\t") if r["set"] == sid and r["type"] == "knockdown" and r["condition"] == "links"]


def render(out: Dict[str, Any]) -> str:
    L = ["# Does choosing different genes within the sets improve CellGemma's results?", "",
         f"Generated {out['generated']} by `scripts/cellgemma_gene_selection.py` from the consolidated data (`docs/results/cellgemma_consolidated`). Criteria, outcomes and the random-subset "
         "comparison are defined in the script docstring. Agreement and retrieval compare CellGemma's predicted knockdown profiles with the measured Replogle K562 profiles of the same genes; "
         "edges = AUPR x of the 25 registered algorithms against OmniPath on the subset's own matrix (1 = chance). p = share of random subsets of the same size at least as good. "
         "**Many subsets and outcomes are tested: read p values as exploratory.**", ""]
    for sid, S in out["sets"].items():
        L += [f"## {sid} (pool {S['pool']} genes with a CellGemma prediction and a measured knockdown)", ""]
        if "note" in S:
            L += [S["note"], ""]
            continue
        L += ["| subset | n | agreement (random) p | retrieval rank (random) p | edges CellGemma: median / best AUPR x (random) p | edges measured: median / best (random) p |", "|---|---|---|---|---|---|"]
        for name, r in S["criteria"].items():
            def f(k: str) -> str:
                x = r.get(k)
                if not x:
                    return "-"
                return f"{x['value']}" if x["p"] is None else f"{x['value']} ({x['random_mean']}) p {x['p']}"
            def e(k: str) -> str:
                x = r.get(k)
                if not x:
                    return "-"
                if not x.get("n_random"):
                    return f"{x['median_aupr_x']} / {x['best_aupr_x']}"
                return f"{x['median_aupr_x']} / {x['best_aupr_x']} ({x['median_random_mean']} / {x['best_random_mean']}) p {x['median_p']} / {x['best_p']}"
            L.append(f"| {name} | {r['n']} | {f('agreement')} | {f('retrieval')} | {e('edges_cellgemma')} | {e('edges_measured')} |")
        L.append("")
        for name, r in S["criteria"].items():
            if name != "all":
                L.append(f"- {name}: {', '.join(r['genes']) or 'none'}")
        L.append("")
    return "\n".join(L) + "\n"


if __name__ == "__main__":
    main()
