"""
Pathway graphs for the CellGemma pilot sets (tRNA synthetase/ISR, NF-kB, DNA damage repair, JAK-STAT): which genes were perturbed,
what the registered algorithms infer from (a) the measured Replogle K562 knockdowns and (b) CellGemma's predicted knockdowns, and how
the inferred edges compare with existing knowledge (OmniPath) and with the measured data.

    python -I scripts/cellgemma_pathway_graphs.py --pilot data/downloads/cellgemma/pilot \
        --replogle data/downloads/replogle/K562_essential_normalized_bulk_01.h5ad --omnipath data/downloads/omnipath \
        --kg data/downloads/cellgemma/model/kg_sentences.json --out docs/results/cellgemma_pathways

Writes ``<out>.json`` (all numbers) and ``<out>.md`` (summary tables); the interactive page is built from the json by build_cellgemma_pathways_page.py.
``--render-only`` rebuilds the summary from an existing ``<out>.json``.
All inputs are third-party data files (read as data, never executed).

Edge categories (predicted edge i -> j; predicted sign = sign of the effect of knocking down i on j in the matrix the algorithm was fit on,
knockdown lowers j = activation). Measured z = Replogle response / sd of the 109 non-targeting pseudobulk rows for gene j;
"specific" z subtracts the average response of j over all 2,057 knockdowns.
  known       OmniPath has i -> j (for a TF-target edge the sign must agree; signalling edges act on proteins, their sign is not checked)
  false       a TF-target edge of the opposite sign; or measured data contradict it (i knocked down and j measured: |z| < 1,
              or |z| >= 3 with the opposite sign)
  related     OmniPath has only the reverse edge j -> i (two-step paths i -> k -> j are listed in the reason but not counted:
              in the dense NF-kB and JAK-STAT graphs most gene pairs have one)
  new         none of the above, and the measured knockdown of i moves j in the predicted direction (|z| >= 3 raw and specific)
  likely false  no database support and no supporting measurement (i not knocked down in Replogle, or only a weak/generic effect)
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
import time
import warnings
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy.stats import hypergeom, rankdata

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_cases_against_omnipath import load_db  # noqa: E402
from revise_cases_from_omnipath import families  # noqa: E402

from grn_sim.inference import orientation, registry  # noqa: E402

warnings.filterwarnings("ignore")
SETS = {"trna": "tRNA synthetases / integrated stress response", "nfkb": "NF-κB signalling",
        "ddr": "DNA damage response and repair", "jakstat": "JAK-STAT signalling"}
EXTRA = {"trna": {"CARS": "CARS1"}}        # in the measured 29-gene set, not in CellGemma's K562 panel
OLD = {"H2AX": "H2AFX", "MRE11": "MRE11A", "PAXX": "C9ORF142"}
RANDOM = {"by_chance", "gene_features", "pearson"}   # registered baselines that know nothing about direction
CATS = ["known", "related", "new", "false", "likely_false"]
Z_STRONG, Z_NONE = 3.0, 1.0
MIN_MEASURED = 6
N_NULL = 2000
STOCH = {"cellbox", "cpa_lite"}      # registered algorithms that train with the global torch RNG and ignore BuildContext.seed; averaged over SEEDS seeds
SEEDS = 20
SRC_NAMES = {"cellgemma": "CellGemma predicted knockdowns", "measured": "Replogle K562 measured knockdowns",
             "drug_tahoe": "CellGemma predicted drug responses, A549 cells (tahoe decoder)",
             "drug_k562": "CellGemma predicted drug responses, K562 cells (k562 decoder)"}


def load_cellgemma(path: Path) -> Tuple[Dict[str, str], Dict[str, Dict[str, float]]]:
    """genes -> current symbol, and the predicted delta per knockdown (mean over cells), condition 'links'."""
    sym: Dict[str, str] = {}
    acc: Dict[str, List[Dict[str, float]]] = defaultdict(list)
    for line in open(path):
        r = json.loads(line)
        sym[r["gene"]] = r["symbol"]
        if r["condition"] == "links":
            acc[r["gene"]].append(r["delta"])
    delta = {g: {h: float(np.mean([d[h] for d in ds])) for h in ds[0]} for g, ds in acc.items()}
    return sym, delta


def replogle(h5: Path):
    import anndata as ad
    a = ad.read_h5ad(h5)
    X = np.asarray(a.X, float)
    names = [str(x) for x in a.obs_names]
    ctrl = np.array(["non-targeting" in n for n in names])
    base, sd = X[ctrl].mean(0), X[ctrl].std(0)
    common = X[~ctrl].mean(0) - base
    col: Dict[str, int] = {}
    for j, s in enumerate(a.var["gene_name"].astype(str)):
        col.setdefault(s.upper(), j)
    rows: Dict[str, List[int]] = defaultdict(list)
    for i, n in enumerate(names):
        if not ctrl[i]:
            rows[n.split("_")[1].upper()].append(i)
    return X, base, sd, common, col, rows


def find(g: str, sym: str, table) -> Any:
    for c in (g, OLD.get(g), sym, g[:-1] if g.endswith("1") else None, sym[:-1] if sym.endswith("1") else None):
        if c and c in table:
            return c
    return None


def seed_all(seed: int) -> None:
    import random
    import torch
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)


def fit_all(M: np.ndarray, keys: List[str]) -> Dict[str, Dict[str, Any]]:
    """M [knockdown, response] -> |A| [regulator, target] per algorithm (off-diagonal), and fit time.
    Algorithms in STOCH are fitted SEEDS times (seeds 0..SEEDS-1) and their |A| averaged, so the ranking does not depend on one training run;
    the per-seed |A| are returned too ("S_seeds")."""
    X = M.T.copy()
    U = np.diag(np.diag(X))
    out = {}
    for k in keys:
        t0 = time.time()
        reps: List[np.ndarray] = []
        try:
            for seed in (range(SEEDS) if k in STOCH else [None]):
                if seed is not None:
                    seed_all(seed)
                A = np.real(registry.build(k, registry.BuildContext(k_est=3, use_reg=False)).fit(X, U).A_est)
                A = orientation.orient_prediction(k, A, orientation.screen_data_model(k))
                reps.append(np.nan_to_num(np.abs(np.asarray(A, float))))
            S, err = np.mean(reps, 0), None
        except Exception as e:                                          # an algorithm that fails is reported, not dropped silently
            S, err = None, f"{type(e).__name__}: {e}"[:200]
        out[k] = {"S": S, "S_seeds": reps if k in STOCH and err is None else None, "seconds": round(time.time() - t0, 2), "error": err}
        print(f"    {k:16s} {out[k]['seconds']:7.2f} s {err or ''}", flush=True)
    return out


JACOBIAN_LIKE = ["s2g", "g2s", "vote", "score_vote", "nir", "fast", "ridge_cv", "dmdgrn", "cellbox", "netdeconv"]   # fitted through PartialAdapter on a partial screen
NEW_PARTIAL = {"inspre", "llc_mean"}                                  # fit partial screens by themselves; A_est[regulator, target]
NSHUF = 10                                                           # target-label shuffles per drug source
DRUG_SRC = ("tahoe", "k562")                                       # CellGemma small-molecule decoders with control cells of their own


def load_drug_runs(path: Path) -> Dict[str, Dict[str, Any]]:
    """drug -> {delta over the pathway genes (mean over cells; keys = the names of the pathway lists), cells, n_up, n_down, hit_limit, seconds}"""
    by: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
    if path.exists():
        for line in open(path):
            r = json.loads(line)
            by[r["drug"]].append(r)
    return {d: {"delta": {g: float(np.mean([r["delta"][g] for r in rs])) for g in rs[0]["delta"]}, "cells": len(rs),
                "n_up": float(np.mean([r["n_up"] for r in rs])), "n_down": float(np.mean([r["n_down"] for r in rs])),
                "hit_limit": float(np.mean([r["hit_limit"] for r in rs])), "seconds": float(np.mean([r["seconds"] for r in rs]))}
            for d, rs in by.items()}


def drug_perturbations(table: List[Dict[str, str]], R: Dict[str, Dict[str, Any]], sid: str, names: Any) -> Dict[str, Dict[str, Any]]:
    """One perturbation per drug target of a set: the gene acted on (the first in-set target of a drug) -> {drugs, usign, delta}.
    ``delta`` is the response of every gene of the decoder panel, averaged over the drugs of that target and centred on the mean response of all
    drugs of the decoder (so the response every drug shares is not read as an effect of the target). usign = -1 for inhibitors, +1 for activators."""
    genes = list(next(iter(R.values()))["delta"])
    mean_all = {g: float(np.mean([R[d]["delta"][g] for d in R])) for g in genes}
    groups: Dict[str, List[Tuple[str, int]]] = defaultdict(list)
    for row in table:
        if sid not in row["pathways"].split(",") or row["drug"] not in R:
            continue
        tg = [t for t in row["targets_in_set"].split(",") if t in names]
        if tg:
            groups[tg[0]].append((row["drug"], 1 if row["action"].startswith("activator") else -1))
    out = {}
    for t, ds in groups.items():
        usign = -1 if sum(u for _, u in ds) <= 0 else 1                # a gene hit by an inhibitor and an activator: majority, ties inhibit
        out[t] = {"drugs": [d for d, _ in ds], "usign": usign,
                  "delta": {g: float(np.mean([R[d]["delta"][g] for d, _ in ds])) - mean_all[g] for g in genes}}
    return out


def fit_partial(X: np.ndarray, U: np.ndarray, keys: List[str], n_seeds: int = SEEDS) -> Dict[str, Dict[str, Any]]:
    """Every algorithm on a partial screen (X [genes, perturbations], U likewise) -> |A| [regulator, target] (rows of unperturbed genes are 0 for the
    adapted algorithms). Jacobian-like algorithms run through PartialAdapter, inspre / llc_mean fit partial screens themselves, the others are fitted as they
    are (a shape error is reported as that algorithm's error). Algorithms in STOCH are averaged over ``n_seeds`` seeds."""
    from grn_sim.inference.partial import PartialAdapter
    out = {}
    for k in keys:
        t0 = time.time()
        reps: List[np.ndarray] = []
        try:
            for seed in (range(n_seeds) if k in STOCH else [None]):
                if seed is not None:
                    seed_all(seed)
                algo = registry.build(k, registry.BuildContext(k_est=3, use_reg=False))
                if k in JACOBIAN_LIKE:
                    A = np.real(PartialAdapter(algo, k).fit(X, U).A_est)
                elif k in NEW_PARTIAL:
                    A = np.real(algo.fit(X, U).A_est)
                else:
                    A = orientation.orient_prediction(k, np.real(algo.fit(X, U).A_est), orientation.screen_data_model(k))
                reps.append(np.nan_to_num(np.abs(np.asarray(A, float))))
            S, err = np.mean(reps, 0), None
        except Exception as e:
            S, err = None, f"{type(e).__name__}: {e}"[:200]
        out[k] = {"S": S, "S_seeds": reps if k in STOCH and err is None and n_seeds > 1 else None, "seconds": round(time.time() - t0, 2), "error": err}
        print(f"    {k:16s} {out[k]['seconds']:7.2f} s {err or ''}", flush=True)
    return out


def auroc(y: np.ndarray, s: np.ndarray) -> float:
    r = rankdata(s)
    p = int(y.sum())
    q = len(y) - p
    return float((r[y].sum() - p * (p + 1) / 2) / (p * q)) if p and q else float("nan")


def avg_precision(y: np.ndarray, s: np.ndarray) -> float:
    o = np.argsort(-s, kind="stable")
    yy = y[o]
    hits = np.cumsum(yy)
    return float((hits[yy] / (np.flatnonzero(yy) + 1)).mean()) if yy.any() else float("nan")


def headline(res: Dict[str, Any]) -> Tuple[str, str]:
    """Title and lede from the numbers: per data source, in how many sets the best algorithm beats the best-of-25-random threshold."""
    above: Dict[str, List[str]] = {"cellgemma": [], "measured": []}
    lifts: Dict[str, List[float]] = {"cellgemma": [], "measured": []}
    for s, S in res["sets"].items():
        for src, x in S["sources"].items():
            if src not in lifts:                                           # drug sources are summarised on their own tab
                continue
            best = x["algorithms"][x["ranking"][0]]["aupr_lift"]
            lifts[src].append(best)
            if best > x["null_best_aupr_lift_95"]:
                above[src].append(S["title"].split(" ")[0])
    title = ("Inferred edges match the pathway databases at about chance level" if not any(above.values())
             else "Inferred edges match the pathway databases barely better than chance")
    def part(src: str) -> str:
        n = len(lifts[src])
        lo, hi = min(lifts[src]), max(lifts[src])
        a = above[src]
        return (f"on {SRC_NAMES[src]} the best of 25 algorithms reaches {lo:.2f}-{hi:.2f}&times; the chance AUPR in the {n} sets, "
                + (f"above the best-of-25-random threshold only for {', '.join(a)}" if a else "never above what the best of 25 random rankings reaches"))
    lede = ("Pathway graphs of four gene sets, laid out top-down from OmniPath, with the edges 25 algorithms infer. "
            f"Against OmniPath, {part('cellgemma')}; {part('measured')}. "
            "Most database edges in these pathways act on proteins, which expression data rarely see.")
    return title, lede


def render(res: Dict[str, Any], out: Path) -> None:
    title, lede = headline(res)
    L = ["# CellGemma pathway graphs: inferred edges vs OmniPath and the Replogle measurements", "",
         f"Generated {res['generated']} by `scripts/cellgemma_pathway_graphs.py`; interactive page: [cellgemma_pathways.html](cellgemma_pathways.html) "
         "(built by `scripts/build_cellgemma_pathways_page.py` with GRN-Sim's own graph, heat-map and chart code); all numbers in `cellgemma_pathways.json`.", "",
         f"**{title}.** " + lede.replace("&times;", "x"), "",
         "**Data.** CellGemma predictions: the pilot runs of 2026-12-05 (condition `links`, mean over cells), one predicted knockdown per gene. "
         "Measured: Replogle K562 essential CRISPRi pseudobulk; only genes both knocked down and measured there enter the measured matrix (NF-kB has 4, too few). "
         "Knowledge: OmniPath directed edges (signalling and TF-target tables, any support). Each algorithm is fit on the square knockdown x response matrix "
         "(BuildContext k_est=3, no regularisation) and its |A| ranks all ordered gene pairs.", "",
         "**Columns.** AUPR x = average precision / prevalence of OmniPath edges (1 = chance). Known in top k: OmniPath edges among the k highest-ranked pairs "
         "(k = number of genes), with the number expected at random and a one-sided hypergeometric p (not corrected for 25 algorithms). "
         "Best-of-25 random: 95th percentile of the best AUPR x among 25 random rankings, the bar the top algorithm has to clear. "
         "Top-k make-up: known / reverse only / new / false / likely false (definitions on the page and in the script docstring).", ""]
    for s, S in res["sets"].items():
        pert = [g for g, k, m in zip(S["nodes"], S["knocked_down"], S["measured"]) if k and m]
        L += [f"## {S['title']}", "",
              f"{len(S['nodes'])} genes, {len(S['db'])} directed OmniPath edges among them. Knocked down and measured in Replogle ({len(pert)}): "
              + (", ".join(pert) if pert else "none") + ".", ""]
        for src, x in S["sources"].items():
            L += [f"**{SRC_NAMES[src]}** ({x['n_genes']} genes, {x['db_edges']} OmniPath edges = {100 * x['prevalence']:.1f}% of ordered pairs, k = {x['k']})", "",
                  "| # | algorithm | AUROC | AUPR x | known in top k (expected) | p | known / reverse / new / false / likely false |",
                  "|---|---|---|---|---|---|---|"]
            for k in x["ranking"][:5]:
                a = x["algorithms"][k]
                c = a["composition"]
                L.append(f"| {a['rank']} | `{k}`{' (baseline)' if k in res['random'] else ''} | {a['auroc']:.2f} | {a['aupr_lift']:.2f} | {a['hits_at_k']} ({x['expected_hits']:.1f}) | "
                         f"{a['p_hits']:.3f} | {' / '.join(str(c[q]) for q in res['categories'])} |")
            ch = x["chance_composition"]
            L.append(f"| | best of 25 random, 95th pct | | {x['null_best_aupr_lift_95']:.2f} | {x['null_best_hits_95']:.0f} | | |")
            L.append(f"| | random pairs | 0.50 | 1.00 | {x['expected_hits']:.1f} | | "
                     + " / ".join(f"{x['k'] * ch[q]:.1f}" for q in res["categories"]) + " |")
            L.append("")
    L += ["## Caveats", "",
          "- Most OmniPath edges in these pathways are protein-level (phosphorylation, ubiquitination, binding) and need not change any mRNA; low recovery is expected even from perfect expression data.",
          "- OmniPath is dense in NF-kB and JAK-STAT (19% and 24% of ordered pairs), so 'known' edges come up by chance too; compare with the random rows.",
          "- CellGemma's prompts list the STRING partners of each knocked-down gene, so edges recovered from its predictions can be recall of those lists (share 'in prompt' on the page).",
          "- 'New' means not in OmniPath and supported by the measured knockdown (|z| >= 3, also after removing the gene's average response to all knockdowns); it can be indirect through genes outside the set.",
          "- K562 is unstimulated: NF-kB and JAK-STAT signalling is largely inactive. Per-algorithm p values are not corrected for the 25 algorithms.", ""]
    Path(f"{out}.md").write_text("\n".join(L))
    print("wrote", f"{out}.md")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pilot", type=Path)
    ap.add_argument("--replogle", type=Path)
    ap.add_argument("--omnipath", type=Path)
    ap.add_argument("--kg", type=Path)
    ap.add_argument("--out", type=Path, default=Path("docs/results/cellgemma_pathways"))
    ap.add_argument("--sets", nargs="*", default=list(SETS))
    ap.add_argument("--algs", nargs="*", default=None)
    ap.add_argument("--render-only", action="store_true")
    ap.add_argument("--drugs-tsv", type=Path, default=None, help="curated drug table; adds the drug-response sources from <pilot>/drugs_{tahoe,k562}.jsonl")
    ap.add_argument("--only-drugs", action="store_true", help="keep the sources of an existing <out>.json and add / replace the drug sources only")
    a = ap.parse_args()
    if a.render_only:
        render(json.load(open(f"{a.out}.json")), a.out)
        return
    keys = a.algs or registry.keys()
    sig = load_db([a.omnipath / "signaling_interactions.tsv"])
    tfdb = load_db([a.omnipath / "tf_target_interactions.tsv"])
    kg = json.load(open(a.kg))
    X, base, sd, common, col, rows = replogle(a.replogle)
    rng = np.random.default_rng(0)
    rng_seed = np.random.default_rng(1)                                    # separate stream: the per-seed spread must not shift the main one
    result: Dict[str, Any] = {"generated": time.strftime("%Y-%m-%d"), "algorithms": keys, "labels": {k: registry.get(k).label for k in keys},
                              "random": sorted(RANDOM), "categories": CATS, "z_strong": Z_STRONG, "z_none": Z_NONE, "sets": {}}
    table = list(csv.DictReader(open(a.drugs_tsv), delimiter="\t")) if a.drugs_tsv else []
    drug_runs = {dec: load_drug_runs(a.pilot / f"drugs_{dec}.jsonl") for dec in DRUG_SRC} if table else {}
    if a.only_drugs:
        assert table, "--only-drugs needs --drugs-tsv"
        result = json.load(open(f"{a.out}.json"))
        rng = np.random.default_rng(2)                                     # the sources already in the json are kept as they are
    if table:
        result["drugs"] = {"table": a.drugs_tsv.name, "n_drugs": len(table), "runs": {d: len(r) for d, r in drug_runs.items()}, "shuffles": NSHUF}
    for s in a.sets:
        print(f"== {s}", flush=True)
        sym, delta = load_cellgemma(a.pilot / f"{s}.jsonl")
        genes = sorted(delta)                                              # CellGemma-predicted knockdowns
        for g, cur in EXTRA.get(s, {}).items():
            sym[g] = cur
        nodes = genes + [g for g in EXTRA.get(s, {}) if g not in genes]
        name = [sym[g] for g in nodes]                                      # current symbols (OmniPath, display)
        ix = {g: i for i, g in enumerate(nodes)}
        n = len(nodes)
        kd = {g: find(g, sym[g], rows) for g in nodes}
        ms = {g: find(g, sym[g], col) for g in nodes}
        # measured response of every pathway gene to every knocked-down pathway gene (z units), raw and specific
        Z = np.full((n, n), np.nan)
        Zs = np.full((n, n), np.nan)
        Rm = np.full((n, n), np.nan)
        for g in nodes:
            if not kd[g]:
                continue
            v = X[rows[kd[g]]].mean(0) - base
            for h in nodes:
                if ms[h]:
                    j = col[ms[h]]
                    Rm[ix[g], ix[h]] = v[j]
                    Z[ix[g], ix[h]] = v[j] / sd[j]
                    Zs[ix[g], ix[h]] = (v[j] - common[j]) / sd[j]
        # knowledge among the set (current symbols)
        N = set(name)
        db: Dict[Tuple[int, int], Dict[str, Any]] = {}
        for src, kind in ((sig, "signalling"), (tfdb, "tf_target")):
            for (u, v), e in src.items():
                if u in N and v in N:
                    i, j = name.index(u), name.index(v)
                    d = db.setdefault((i, j), {"kinds": set(), "stim": False, "inh": False, "tf_stim": False, "tf_inh": False, "sources": set()})
                    d["kinds"].add(kind)
                    d["stim"] |= e["stim"]
                    d["inh"] |= e["inh"]
                    if kind == "tf_target":
                        d["tf_stim"] |= e["stim"]
                        d["tf_inh"] |= e["inh"]
                    d["sources"] |= e["sources"]
        named = np.zeros((n, n), bool)
        for i in range(n):
            words = set(kg.get(name[i], "").replace(",", " ").split())
            for j in range(n):
                named[i, j] = i != j and name[j] in words

        def category(i: int, j: int, sign: int) -> Tuple[str, str]:
            """(class, reason code); the page spells out the codes (see REASONS)."""
            d = db.get((i, j))
            z, zs = Z[i, j], Zs[i, j]
            testable = not np.isnan(z)
            contradicted = testable and (abs(z) < Z_NONE or (abs(z) >= Z_STRONG and np.sign(-z) != sign))
            supported = testable and abs(z) >= Z_STRONG and abs(zs) >= Z_STRONG and np.sign(-z) == sign == np.sign(-zs)
            if d is not None:
                tf_sign = 1 if d["tf_stim"] and not d["tf_inh"] else -1 if d["tf_inh"] and not d["tf_stim"] else 0
                if tf_sign and tf_sign != sign and "signalling" not in d["kinds"]:
                    return "false", "tf_opposite"
                return "known", "db_" + "_".join(sorted(d["kinds"]))
            if contradicted:
                return "false", "no_effect" if abs(z) < Z_NONE else "opposite_effect"
            if (j, i) in db:
                return "related", "reverse"
            if supported:
                return "new", "measured"
            return "likely_false", "weak" if testable else "untested"

        perturbed = [g for g in nodes if kd[g] and ms[g]]
        sources: Dict[str, Dict[str, Any]] = {}
        mats = {}
        mats["cellgemma"] = (genes, np.array([[delta[g][h] for h in genes] for g in genes]))
        if len(perturbed) >= MIN_MEASURED:
            mats["measured"] = (perturbed, Rm[np.ix_([ix[g] for g in perturbed], [ix[g] for g in perturbed])])
        def source_stats(gl: List[str], M: np.ndarray, fits: Dict[str, Dict[str, Any]], reg: Any = None, sign: Any = None,
                         prompt_links: bool = True) -> Dict[str, Any]:
            """Scores of every fitted algorithm against OmniPath for one data source. gl = genes of M [perturbation, response] (square, gl x gl);
            reg = the genes that were perturbed when only some were (partial screen: only pairs with a perturbed regulator are ranked and counted);
            sign = predicted sign of each pair (default: knockdown lowers the target = activation); prompt_links = the prompt listed STRING partners."""
            gi = np.array([ix[g] for g in gl])
            m = len(gl)
            regmask = np.ones(m, bool) if reg is None else np.array([g in reg for g in gl])
            off = ~np.eye(m, dtype=bool) & regmask[:, None]
            pairs_i, pairs_j = np.nonzero(off)
            nm = named if prompt_links else np.zeros_like(named)
            y = np.array([(gi[i], gi[j]) in db for i, j in zip(pairs_i, pairs_j)])
            y_und = np.array([(gi[i], gi[j]) in db or (gi[j], gi[i]) in db for i, j in zip(pairs_i, pairs_j)])
            K = m
            prev = float(y.mean())
            if sign is None:
                sign = -np.sign(M)                                        # knockdown lowers target -> activation (+1)
                sign[sign == 0] = 1
            # category composition of all ordered pairs = what picking edges at random gives
            allcat = [category(int(gi[i]), int(gi[j]), int(sign[i, j]))[0] for i, j in zip(pairs_i, pairs_j)]
            chance = {c: float(np.mean([x == c for x in allcat])) for c in CATS}
            # null: best of len(keys) random rankings (the selection effect of picking the top algorithm)
            null_best_ap, null_best_hits = [], []
            for _ in range(N_NULL // 10):
                aps, hs = [], []
                for _k in range(len(keys)):
                    sc = rng.random(len(y))
                    aps.append(avg_precision(y, sc) / prev if prev else np.nan)
                    hs.append(int(y[np.argsort(-sc)[:K]].sum()))
                null_best_ap.append(max(aps))
                null_best_hits.append(max(hs))
            algs: Dict[str, Any] = {}
            for k, f in fits.items():
                if f["S"] is None:
                    algs[k] = {"error": f["error"], "seconds": f["seconds"]}
                    continue
                sc = f["S"][off] + 1e-12 * rng.random(off.sum())        # break exact ties at random
                order = np.argsort(-sc, kind="stable")
                top = order[:K]
                hits = int(y[top].sum())
                cats = [category(int(gi[pairs_i[e]]), int(gi[pairs_j[e]]), int(sign[pairs_i[e], pairs_j[e]])) for e in order[:3 * K]]
                comp = {c: sum(1 for x, _ in cats[:K] if x == c) for c in CATS}
                testable = [e for e in top if not np.isnan(Z[gi[pairs_i[e]], gi[pairs_j[e]]])]
                seed_range = None                                          # AUPR x of each seed's own |A|, for the algorithms in STOCH
                if f["S_seeds"] and prev:
                    v = [avg_precision(y, q[off] + 1e-12 * rng_seed.random(off.sum())) / prev for q in f["S_seeds"]]
                    seed_range = [round(min(v), 3), round(max(v), 3)]
                algs[k] = {
                    "seconds": f["seconds"], "auroc": auroc(y, sc), "aupr_lift": avg_precision(y, sc) / prev if prev else None,
                    "auroc_undirected": auroc(y_und, sc), "hits_at_k": hits, "precision_at_k": hits / K,
                    "p_hits": float(hypergeom.sf(hits - 1, len(y), int(y.sum()), K)),
                    "composition": comp, "named_in_prompt_share": float(np.mean([nm[gi[pairs_i[e]], gi[pairs_j[e]]] for e in top])),
                    "known_named_in_prompt": int(sum(1 for e in top if y[e] and nm[gi[pairs_i[e]], gi[pairs_j[e]]])),
                    "testable_in_top": len(testable),
                    "seeds": SEEDS if f["S_seeds"] else 1,
                    "seed_aupr_lift_range": seed_range,
                    "edges": [[int(gi[pairs_i[e]]), int(gi[pairs_j[e]]), int(sign[pairs_i[e], pairs_j[e]]), CATS.index(c), why]
                              for e, (c, why) in zip(order[:3 * K], cats)],
                }
            ranked = sorted((k for k in algs if "error" not in algs[k]), key=lambda k: (-(algs[k]["aupr_lift"] or 0), -algs[k]["auroc"]))
            for r, k in enumerate(ranked, 1):
                algs[k]["rank"] = r
            return {
                "genes": [int(ix[g]) for g in gl], "n_genes": m, "k": K, "pairs": int(off.sum()), "db_edges": int(y.sum()),
                "prevalence": prev, "chance_composition": chance,
                "named_in_prompt_share_all": float(np.mean([nm[gi[i], gi[j]] for i, j in zip(pairs_i, pairs_j)])),
                "null_best_aupr_lift_95": float(np.percentile(null_best_ap, 95)),
                "null_best_hits_95": float(np.percentile(null_best_hits, 95)), "expected_hits": K * prev,
                "matrix": np.round(M, 2).tolist(), "algorithms": algs, "ranking": ranked,
                **({} if reg is None else {"regulators": [int(ix[g]) for g in gl if g in reg]}),
            }

        for src_name, (gl, M) in ({} if a.only_drugs else mats).items():
            print(f"  {src_name}: {len(gl)} genes", flush=True)
            sources[src_name] = source_stats(gl, M, fit_all(M, keys))

        def drug_source(dec: str, R: Dict[str, Dict[str, Any]]) -> Dict[str, Any] | None:
            """Drugs as a partial screen. Every drug acts on the first in-set gene it targets; drugs of one target are averaged and the response is centred on
            the mean of all drugs of the decoder. A drug does not change the mRNA of its target, so the target's own entry (the knockdown every Gardner-type
            algorithm needs on the diagonal) is set to a knockdown of the typical strength of this set's predicted knockdowns, with the sign of the drug's action
            (inhibitor: down, activator: up) and U equal to it, exactly as U = diag(diag X) for the knockdown matrices. Only pairs with a drugged regulator are ranked."""
            P = drug_perturbations(table, R, s, set(name) | set(nodes))        # the table uses current symbols or the names of the pathway lists
            panel = set(next(iter(R.values()))["delta"])
            gl = [g for g in nodes if g in panel]
            gpos = {g: i for i, g in enumerate(gl)}
            by_sym = {**{g: g for g in gl}, **{name[ix[g]]: g for g in gl}}
            tg = [t for t in P if t in by_sym]
            if len(tg) < 3:
                print(f"  drug_{dec}: only {len(tg)} drugged genes, skipped", flush=True)
                return None
            own = float(np.median([abs(delta[g][g]) for g in genes if g in delta[g]]))      # typical own response of a predicted knockdown
            m = len(gl)

            def build(assign: Dict[int, Tuple[np.ndarray, int]]):
                """assign: row of the drugged gene -> (response over gl, usign)  ->  M [gene, response] (own entry set), X, U, sign, regulators"""
                M = np.zeros((m, m))
                usign = np.zeros(m)
                for i, (v, u) in assign.items():
                    M[i] = v
                    M[i, i] = u * own
                    usign[i] = u
                rows = sorted(assign)
                X = M[rows].T.copy()
                U = np.zeros((m, len(rows)))
                for c, i in enumerate(rows):
                    U[i, c] = M[i, i]
                sign = usign[:, None] * np.sign(M)
                sign[sign == 0] = 1
                return M, X, U, sign, {gl[i] for i in rows}

            real = {gpos[by_sym[t]]: (np.array([P[t]["delta"][g] for g in gl]), P[t]["usign"]) for t in tg}
            M, X, U, sign, reg = build(real)
            print(f"  drug_{dec}: {len(tg)} drugged genes ({', '.join(tg)}), {sum(len(P[t]['drugs']) for t in tg)} drugs, own response {own:.3f}", flush=True)
            out = source_stats(gl, M, fit_partial(X, U, keys), reg=reg, sign=sign, prompt_links=False)
            out.update({"label": SRC_NAMES[f"drug_{dec}"], "partial": True, "own_response": round(own, 4),
                        "drugs": {t: P[t]["drugs"] for t in tg}, "usign": {t: P[t]["usign"] for t in tg}})
            # control: the same drug responses attributed to random genes of the set (target identity shuffled), same number of drugged genes
            gi_all = np.array([ix[g] for g in gl])
            # degree-matched control: real drug targets are well-connected genes, so the drug responses are moved to genes of similar OmniPath out-degree
            # (a uniformly random gene has fewer edges, fewer hits are possible, and the real labels would look better than they are)
            outdeg = np.array([sum(1 for (u, _v) in db if u == gi_all[q]) for q in range(m)])
            rank_of = np.empty(m, int)
            rank_of[np.argsort(-outdeg, kind="stable")] = np.arange(m)

            def matched_assignment() -> Dict[int, Tuple[np.ndarray, int]]:
                taken: set = set()
                perm_: Dict[int, Tuple[np.ndarray, int]] = {}
                for pos in sorted(real, key=lambda q: (-outdeg[q], q)):       # the most connected real target picks first
                    cand = [q for q in range(m) if q not in real and q not in taken and abs(int(rank_of[q]) - int(rank_of[pos])) <= max(3, m // 15)]
                    if not cand:
                        cand = [q for q in range(m) if q not in real and q not in taken]
                    q = int(rng.choice(cand))
                    taken.add(q)
                    perm_[q] = real[pos]
                return perm_

            best_lift, best_hits, shuf_expected, per_alg = [], [], [], defaultdict(lambda: {"lift": [], "hits": []})
            for r in range(NSHUF):
                perm = matched_assignment()
                Ms, Xs, Us, _sg, regs = build(perm)
                fs = fit_partial(Xs, Us, keys, n_seeds=1)
                msk = np.array([g in regs for g in gl])
                off_s = ~np.eye(m, dtype=bool) & msk[:, None]
                pi, pj = np.nonzero(off_s)
                ys = np.array([(gi_all[i], gi_all[j]) in db for i, j in zip(pi, pj)])
                shuf_expected.append(round(float(m * ys.mean()), 2) if len(ys) else None)
                lifts, hits = [], []
                for k, f in fs.items():
                    if f["S"] is None or not ys.any():
                        continue
                    sc = f["S"][off_s] + 1e-12 * rng.random(off_s.sum())
                    lift = avg_precision(ys, sc) / float(ys.mean())
                    h = int(ys[np.argsort(-sc)[:m]].sum())
                    per_alg[k]["lift"].append(lift)
                    per_alg[k]["hits"].append(h)
                    if k not in RANDOM:
                        lifts.append(lift)
                        hits.append(h)
                best_lift.append(max(lifts) if lifts else None)
                best_hits.append(max(hits) if hits else None)
            for k, v in per_alg.items():
                if k in out["algorithms"] and "error" not in out["algorithms"][k]:
                    out["algorithms"][k]["shuffled"] = {"n": len(v["lift"]), "aupr_lift_mean": round(float(np.mean(v["lift"])), 3), "aupr_lift_max": round(float(np.max(v["lift"])), 3),
                                                        "hits_mean": round(float(np.mean(v["hits"])), 2), "hits_max": int(np.max(v["hits"]))}
            out["shuffle_best_aupr_lift"] = [None if b is None else round(float(b), 3) for b in best_lift]
            out["shuffle_best_hits"] = best_hits
            out["shuffle_expected_hits"] = shuf_expected              # hits a random ranking gives for each degree-matched shuffle (compare with the real expected_hits)
            out["shuffle_degree_matched"] = True
            return out

        drug_sources = {}
        for dec, R in drug_runs.items():
            if R:
                d = drug_source(dec, R)
                if d:
                    drug_sources[f"drug_{dec}"] = d
        if a.only_drugs:
            kept = {k: v for k, v in result["sets"][s]["sources"].items() if not k.startswith("drug_")}
            result["sets"][s]["sources"] = {**kept, **drug_sources}
            continue
        sources.update(drug_sources)
        result["sets"][s] = {
            "title": SETS[s], "nodes": name, "input_names": nodes,
            "cellgemma": [g in delta for g in nodes], "knocked_down": [bool(kd[g]) for g in nodes],
            "measured": [bool(ms[g]) for g in nodes],
            "own_z": [None if np.isnan(Z[i, i]) else round(float(Z[i, i]), 2) for i in range(n)],
            "z": {i: [None if np.isnan(v) else round(float(v), 1) for v in Z[i]] for i in range(n) if not np.isnan(Z[i]).all()},
            "z_specific": {i: [None if np.isnan(v) else round(float(v), 1) for v in Zs[i]] for i in range(n) if not np.isnan(Zs[i]).all()},
            "db": [[i, j, sorted(d["kinds"]), 1 if d["stim"] and not d["inh"] else -1 if d["inh"] and not d["stim"] else 0,
                    len(families(d["sources"]))] for (i, j), d in sorted(db.items())],
            "named_in_prompt": [[int(i), int(j)] for i, j in zip(*np.nonzero(named))],
            "sources": sources,
        }
    a.out.parent.mkdir(parents=True, exist_ok=True)
    json.dump(result, open(f"{a.out}.json", "w"), separators=(",", ":"))
    print("wrote", f"{a.out}.json")
    render(result, a.out)


if __name__ == "__main__":
    main()
