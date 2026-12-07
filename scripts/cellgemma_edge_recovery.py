"""Edge-level view of the CellGemma pathway analysis: how well did the network re-engineering work per pathway, and are there edges or edge subsets that were well predicted?

Reads ``docs/results/cellgemma_pathways.json`` (the predicted and the measured knockdown matrices of the four sets, the OmniPath edges, the prompt-circularity pairs and the
per-gene measured own-knockdown z), refits the registered algorithms on every matrix, and writes ``docs/results/cellgemma_edge_recovery.{json,md}``.

    python -I scripts/cellgemma_edge_recovery.py --pathways docs/results/cellgemma_pathways.json --out docs/results/cellgemma_edge_recovery

Definitions (fixed before looking at the results):
* ``consensus`` of a pair = mean over the non-baseline algorithms of the pair's percentile among all off-diagonal pairs (stochastic algorithms: mean of SEEDS fits).
* ``lift`` = average precision of a ranking / share of true pairs (1 = chance), true = OmniPath edge regulator -> target between the set's genes.
* Null for any consensus statistic: the gene identities of the OmniPath edges are permuted (degree structure kept, identity destroyed), N_PERM draws; p = (1 + #null >= observed) / (1 + N_PERM).
* A true edge is "recovered" when its consensus percentile is in the top 5 % of the pairs of its source; "excess" = recovered - expected under the null.
* Subsets are a fixed list (below), each evaluated inside its own pair population against a within-subset label shuffle. The number of subsets x sets x sources tested is reported;
  a Bonferroni threshold over all of them is the bar for calling a subset "well predicted".
All inputs are files of this repository (read as data, never executed).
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
from scipy.stats import rankdata

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cellgemma_pathway_graphs as G  # noqa: E402

from grn_sim.inference import registry  # noqa: E402

warnings.filterwarnings("ignore")
BASELINES = {"by_chance", "pearson", "target_responsiveness", "gene_features", "regulator_strength"}
N_PERM = 2000
TOP = 0.05
SEEDS = 3                       # stochastic algorithms (cellbox, cpa_lite); the pathway analysis used 20
SOURCES = ("cellgemma", "measured")


def auroc(y: np.ndarray, s: np.ndarray) -> float:
    return G.auroc(y, s)


def lift(y: np.ndarray, s: np.ndarray) -> float:
    p = float(y.mean())
    return G.avg_precision(y, s) / p if 0 < p < 1 else float("nan")


def percentile(S: np.ndarray, off: np.ndarray) -> np.ndarray:
    v = S[off]
    r = (rankdata(v) - 0.5) / len(v)
    out = np.full(S.shape, np.nan)
    out[off] = r
    return out


def subset_defs(set_d: Dict[str, Any], gl: List[int]) -> Dict[str, np.ndarray]:
    """Boolean pair masks (m x m, regulator x target) for the pre-set subsets."""
    m = len(gl)
    pos = {g: k for k, g in enumerate(gl)}
    own = set_d["own_z"]
    lowered = set_d["knocked_down"]
    named = np.zeros((m, m), bool)
    for i, j in set_d["named_in_prompt"]:
        if i in pos and j in pos:
            named[pos[i], pos[j]] = True
    db = {(e[0], e[1]): e for e in set_d["db"]}
    out_deg = np.zeros(m)
    in_deg = np.zeros(m)
    for (i, j) in db:
        if i in pos and j in pos:
            out_deg[pos[i]] += 1
            in_deg[pos[j]] += 1
    reg = lambda f: np.array([f(g) for g in gl])[:, None] & np.ones((1, m), bool)   # noqa: E731
    tgt = lambda f: np.ones((m, 1), bool) & np.array([f(g) for g in gl])[None, :]   # noqa: E731
    z_strong = reg(lambda g: own[g] is not None and own[g] <= -3.0)
    hub = np.ones((m, m), bool) & (out_deg >= np.quantile(out_deg, 2 / 3))[:, None]
    tf = np.zeros((m, m), bool)
    sig = np.zeros((m, m), bool)
    stim = np.zeros((m, m), bool)
    inh = np.zeros((m, m), bool)
    multi = np.zeros((m, m), bool)
    for (i, j), e in db.items():
        if i in pos and j in pos:
            a, b = pos[i], pos[j]
            tf[a, b] = "tf_target" in e[2]
            sig[a, b] = "signalling" in e[2]
            stim[a, b] = e[3] == 1
            inh[a, b] = e[3] == 0
            multi[a, b] = e[4] >= 3
    return {
        "regulator's own knockdown measured and strong (z <= -3)": z_strong,
        "regulator's own knockdown not strong or not measured": ~z_strong,
        "regulator's own gene listed as lowered by CellGemma": reg(lambda g: bool(lowered[g])),
        "regulator's own gene not listed as lowered": reg(lambda g: not lowered[g]),
        "pair named in the prompt (STRING partner sentence)": named,
        "pair not named in the prompt": ~named,
        "regulator is a hub (top third by OmniPath out-degree)": hub,
        "target gene measured in Replogle": tgt(lambda g: own[g] is not None),
    }


def edge_class_masks(set_d: Dict[str, Any], gl: List[int]) -> Dict[str, np.ndarray]:
    """Masks over the TRUE edges only, used to ask whether some kinds of true edge are recovered better than others."""
    m = len(gl)
    pos = {g: k for k, g in enumerate(gl)}
    out = {k: np.zeros((m, m), bool) for k in ("transcription-factor target edge", "signalling edge", "activating edge", "inhibiting edge", "edge with >= 3 OmniPath sources")}
    for e in set_d["db"]:
        if e[0] in pos and e[1] in pos:
            a, b = pos[e[0]], pos[e[1]]
            out["transcription-factor target edge"][a, b] = "tf_target" in e[2]
            out["signalling edge"][a, b] = "signalling" in e[2]
            out["activating edge"][a, b] = e[3] == 1
            out["inhibiting edge"][a, b] = e[3] == 0
            out["edge with >= 3 OmniPath sources"][a, b] = e[4] >= 3
    return out


def permute_true(y: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    p = rng.permutation(y.shape[0])
    return y[np.ix_(p, p)]


def analyse(name: str, src: str, set_d: Dict[str, Any], rng: np.random.Generator, keys: List[str]) -> Dict[str, Any]:
    s = set_d["sources"][src]
    gl = list(s["genes"])
    M = np.array(s["matrix"], float)
    m = len(gl)
    off = ~np.eye(m, dtype=bool)
    db = {(e[0], e[1]) for e in set_d["db"]}
    Y = np.zeros((m, m), bool)
    for a, gi in enumerate(gl):
        for b, gj in enumerate(gl):
            Y[a, b] = (gi, gj) in db and a != b
    y = Y[off]
    prev = float(y.mean())
    t0 = time.time()
    fits = G.fit_all(M, keys + ["gene_features"])
    pc = {}
    per_alg = {}
    for k, f in fits.items():
        if f["S"] is None:
            per_alg[k] = {"error": f["error"]}
            continue
        S = np.asarray(f["S"], float)
        s_off = S[off]
        per_alg[k] = {"auroc": round(auroc(y, s_off), 3), "lift": round(lift(y, s_off), 3)}
        pc[k] = percentile(S, off)
    gf = pc.pop("gene_features", None)                       # hubness-only baseline: what ranking genes by their overall activity gives, without any pair information
    per_alg.pop("gene_features", None)
    cons = np.nanmean(np.stack([pc[k] for k in pc]), 0)
    c_off = cons[off]
    k_top = max(1, int(round(TOP * len(c_off))))
    thr = np.sort(c_off)[::-1][k_top - 1]
    top = (cons >= thr) & off
    hits = int((top & Y).sum())
    obs = {"auroc": auroc(y, c_off), "lift": lift(y, c_off), "hits": hits}
    nul = {"auroc": [], "lift": [], "hits": []}
    for _ in range(N_PERM):
        Yp = permute_true(Y, rng)
        yp = Yp[off]
        nul["auroc"].append(auroc(yp, c_off))
        nul["lift"].append(lift(yp, c_off))
        nul["hits"].append(int((top & Yp).sum()))
    pv = {k: (1 + sum(x >= obs[k] for x in nul[k])) / (1 + N_PERM) for k in obs}
    alg_lifts = [v["lift"] for v in per_alg.values() if "lift" in v]
    # true edges: consensus percentile
    edges = []
    for a in range(m):
        for b in range(m):
            if Y[a, b]:
                edges.append((float(cons[a, b]), a, b))
    edges.sort(reverse=True)
    nodes = set_d["nodes"]
    edge_rows = [{"regulator": nodes[gl[a]], "target": nodes[gl[b]], "percentile": round(c, 3), "in_top": bool(top[a, b]),
                  "named_in_prompt": bool([gl[a], gl[b]] in set_d["named_in_prompt"]),
                  "regulator_own_z": set_d["own_z"][gl[a]]} for c, a, b in edges[:15]]
    # subsets of pairs: lift inside the subset against a within-subset label shuffle; and recovery by true-edge class
    subs = {}
    for sname, mask in subset_defs(set_d, gl).items():
        mm = mask & off
        n_pairs, n_true = int(mm.sum()), int((mm & Y).sum())
        if n_true < 5 or n_pairs - n_true < 5:
            subs[sname] = {"pairs": n_pairs, "true": n_true, "note": "too few true edges to test"}
            continue
        ys, cs = Y[mm], cons[mm]
        o = lift(ys, cs)
        nl = [lift(rng.permutation(ys), cs) for _ in range(N_PERM)]
        subs[sname] = {"pairs": n_pairs, "true": n_true, "prevalence": round(float(ys.mean()), 4), "lift": round(o, 3), "p": round((1 + sum(x >= o for x in nl)) / (1 + N_PERM), 4),
                       "gene_features_lift": round(lift(ys, gf[mm]), 3) if gf is not None else None}
    classes = {}
    for cname, mask in edge_class_masks(set_d, gl).items():
        n_cls = int((mask & Y).sum())
        if n_cls < 5:
            classes[cname] = {"true": n_cls, "note": "too few edges to test"}
            continue
        rec = int((mask & top & Y).sum())
        nl = []
        for _ in range(N_PERM):
            Yp = permute_true(Y, rng)
            nl.append(int((top & Yp).sum()) * n_cls / max(1, int(Yp.sum())))    # expected recovered edges for a class of this size
        exp = float(np.mean(nl))
        classes[cname] = {"true": n_cls, "recovered": rec, "expected": round(exp, 2), "rate": round(rec / n_cls, 3)}
    named_all = float(np.mean([[gl[a], gl[b]] in set_d["named_in_prompt"] for a, b in zip(*np.nonzero(Y))])) if Y.any() else float("nan")
    rec_idx = list(zip(*np.nonzero(top & Y)))
    named_rec = float(np.mean([[gl[a], gl[b]] in set_d["named_in_prompt"] for a, b in rec_idx])) if rec_idx else float("nan")
    return {"genes": m, "pairs": int(off.sum()), "true_edges": int(y.sum()), "prevalence": round(prev, 4), "algorithms": per_alg,
            "gene_features": {"auroc": round(auroc(y, gf[off]), 3), "lift": round(lift(y, gf[off]), 3)} if gf is not None else None,
            "named_share_true_edges": round(named_all, 3), "named_share_recovered": None if not rec_idx else round(named_rec, 3),
            "median_lift_22": round(float(np.median(alg_lifts)), 3), "best_lift_22": round(float(np.max(alg_lifts)), 3),
            "consensus": {"auroc": round(obs["auroc"], 3), "lift": round(obs["lift"], 3), "p_auroc": round(pv["auroc"], 4), "p_lift": round(pv["lift"], 4),
                          "top_pairs": int(top.sum()), "recovered": hits, "expected": round(float(np.mean(nul["hits"])), 2),
                          "null95": float(np.quantile(nul["hits"], 0.95)), "p_hits": round(pv["hits"], 4)},
            "top_true_edges": edge_rows, "subsets": subs, "edge_classes": classes, "seconds": round(time.time() - t0)}


def render(res: Dict[str, Any], out: Path) -> None:
    L = ["# Edge-level view of the CellGemma pathway analysis: what the network re-engineering recovered",
         "", f"Generated {res['generated']} by `scripts/cellgemma_edge_recovery.py` from `docs/results/cellgemma_pathways.json` (all numbers: `cellgemma_edge_recovery.json`). "
         f"The 22 non-baseline algorithms were refitted on every knockdown matrix ({SEEDS} seeds for the two stochastic ones); the **consensus** of a pair is its mean percentile over them. "
         f"Truth = OmniPath edges regulator -> target between the set's genes. Lift = average precision / share of true pairs (1 = chance). "
         f"p values come from {N_PERM} draws that permute the gene identities of the OmniPath edges (degree structure kept); \"recovered\" = a true edge among the top {int(TOP * 100)} % of pairs by consensus.", "",
         "## 1. Overall: how well did the re-engineering work per pathway", "",
         "| pathway | data | genes | true edges (share of pairs) | median lift of 22 | best lift | consensus lift (p) | consensus AUROC (p) | hubness-only baseline lift | true edges in the top 5 % (expected by chance, 95th pct) |",
         "|---|---|---|---|---|---|---|---|---|---|"]
    for sname, sd in res["sets"].items():
        for src, r in sd["sources"].items():
            c = r["consensus"]
            L.append(f"| {sd['title']} | {'CellGemma' if src == 'cellgemma' else 'measured (Replogle)'} | {r['genes']} | {r['true_edges']} ({100 * r['prevalence']:.1f} %) | {r['median_lift_22']:.2f} | {r['best_lift_22']:.2f} | "
                     f"{c['lift']:.2f} ({c['p_lift']:.3f}) | {c['auroc']:.3f} ({c['p_auroc']:.3f}) | {r['gene_features']['lift']:.2f} | {c['recovered']} of {r['true_edges']} ({c['expected']:.1f}, {c['null95']:.0f}) |")
    L += ["", "## 2. Subsets of pairs: where is the consensus better than chance", "",
          "Pre-set subsets (regulator's own measured knockdown, CellGemma listing the own gene as lowered, prompt circularity, hubs). Lift is computed inside the subset and compared with a within-subset label shuffle. "
          f"{res['n_subset_tests']} subset tests were run, so the Bonferroni bar is p < {res['bonferroni']:.4f}; an unmarked p is exploratory.", "",
          "| pathway | data | subset | pairs | true | consensus lift | p | hubness-only baseline lift |", "|---|---|---|---|---|---|---|---|"]
    for sname, sd in res["sets"].items():
        for src, r in sd["sources"].items():
            for k, v in r["subsets"].items():
                if "lift" in v:
                    mark = " **(passes Bonferroni)**" if v["p"] < res["bonferroni"] else ""
                    L.append(f"| {sd['title']} | {src} | {k} | {v['pairs']} | {v['true']} | {v['lift']:.2f} | {v['p']:.4f}{mark} | {v['gene_features_lift']:.2f} |")
    L += ["", "The hubness-only baseline (`gene_features`) ranks pairs by how active the two genes are overall and knows nothing about the pair; a subset whose consensus lift is not above it is explained by hub genes, not by pair-specific prediction.",
          "", "Share of the true edges that were named in the prompt (STRING partner sentences), all against the recovered ones:", "",
          "| pathway | data | named, all true edges | named, recovered edges |", "|---|---|---|---|"]
    for sname, sd in res["sets"].items():
        for src, r in sd["sources"].items():
            if src == "cellgemma":
                rn = r["named_share_recovered"]
                L.append(f"| {sd['title']} | {src} | {100 * r['named_share_true_edges']:.0f} % | {'none recovered' if rn is None else f'{100 * rn:.0f} %'} |")
    L += ["", "## 3. Kinds of true edge: are some recovered more often than others", "",
          "Share of the true edges of a kind that fall in the top 5 % by consensus, against the number expected from the permutation null.", "",
          "| pathway | data | kind of true edge | edges | recovered | expected |", "|---|---|---|---|---|---|"]
    for sname, sd in res["sets"].items():
        for src, r in sd["sources"].items():
            for k, v in r["edge_classes"].items():
                if "recovered" in v:
                    L.append(f"| {sd['title']} | {src} | {k} | {v['true']} | {v['recovered']} ({100 * v['rate']:.0f} %) | {v['expected']:.1f} |")
    L += ["", "## 4. The best-ranked true edges", "",
          "The 15 true edges with the highest consensus percentile per pathway and data source, so the reader can see what, if anything, stands out. Picking the top of a list after the fact always shows high values; "
          "the test of whether there are more of them than chance is in section 1 (\"in the top 5 %\" against the 95th percentile of the null).", ""]
    for sname, sd in res["sets"].items():
        for src, r in sd["sources"].items():
            L += [f"**{sd['title']}, {'CellGemma' if src == 'cellgemma' else 'measured'}** (top 5 % of {r['pairs']} pairs = {r['consensus']['top_pairs']} pairs)", "",
                  "| regulator -> target | consensus percentile | in the top 5 % | named in the prompt | regulator's measured own-knockdown z |", "|---|---|---|---|---|"]
            for e in r["top_true_edges"]:
                z = e["regulator_own_z"]
                L.append(f"| {e['regulator']} -> {e['target']} | {e['percentile']:.3f} | {'yes' if e['in_top'] else 'no'} | {'yes' if e['named_in_prompt'] else 'no'} | {'' if z is None else z} |")
            L.append("")
    L += ["## Limits", "",
          "- Truth is OmniPath, mostly protein-level and incomplete; a miss is not a false prediction, and a hit is not proof that the model knows the mechanism.",
          "- The consensus averages algorithms that share inputs and often agree; its p value is against a gene-identity permutation, not against an independent replicate. There is no independent replicate of the CellGemma matrices (one control cell per knockdown).",
          "- Subsets overlap and were tested together; only the Bonferroni-passing ones are claimed. Edge lists in section 4 are descriptive.",
          "- Stress-regulator, CAR T and GPNMB results (partial or curated screens) are not re-fitted here; their summaries are in `CELLGEMMA_PATHWAYS_FINDINGS.md` results 7 and 9."]
    out.with_suffix(".md").write_text("\n".join(L) + "\n")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pathways", type=Path, default=Path("docs/results/cellgemma_pathways.json"))
    ap.add_argument("--out", type=Path, default=Path("docs/results/cellgemma_edge_recovery"))
    ap.add_argument("--render-only", action="store_true")
    a = ap.parse_args()
    if a.render_only:
        render(json.load(open(f"{a.out}.json")), a.out)
        return
    G.SEEDS = SEEDS
    P = json.load(open(a.pathways))
    keys = [k for k in registry.keys() if k not in BASELINES]
    rng = np.random.default_rng(0)
    res: Dict[str, Any] = {"generated": time.strftime("%Y-%m-%d"), "n_algorithms": len(keys), "algorithms": keys, "sets": {}}
    n_tests = 0
    for sname, sd in P["sets"].items():
        res["sets"][sname] = {"title": sd["title"], "sources": {}}
        for src in SOURCES:
            if src not in sd["sources"]:
                continue
            print(f"== {sname} / {src}", flush=True)
            r = analyse(sname, src, sd, rng, keys)
            n_tests += sum(1 for v in r["subsets"].values() if "lift" in v)
            res["sets"][sname]["sources"][src] = r
    res["n_subset_tests"] = n_tests
    res["bonferroni"] = 0.05 / max(1, n_tests)
    json.dump(res, open(f"{a.out}.json", "w"), indent=1)
    render(res, a.out)
    print("wrote", a.out)


if __name__ == "__main__":
    main()
