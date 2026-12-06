"""
Build the pathway-graph page (docs/results/cellgemma_pathways.html) from the analysis json with GRN-Sim's own visualisation code.

    python -I scripts/build_cellgemma_pathways_page.py --json docs/results/cellgemma_pathways.json --out docs/results/cellgemma_pathways.html

What is reused from GRN-Sim, not redrawn:
  * the stylesheet of the web app (src/grn_sim/web/static/index.html), copied unchanged;
  * its canvas functions drawGraphOnCanvas / drawDirectedEdge / circularPositions / drawExpressionHeatmap / getThemeColors / drawRoundRect,
    extracted from index.html at build time (one change: the heat-map prints at most one label per 24 genes, because the pathway sets have up to 117);
  * grn_sim.visualization.graph_export: the 9-state edge classes and colours (NINE_STATE_STYLES, compute_new_stats_9state), the 9-state DOT export and
    render_graphviz_svg, i.e. the layered ("hierarchical") and grid views, drawn with Graphviz when installed and otherwise by the built-in layered layout.
Layered / grid SVGs are pre-drawn for the five best algorithms of each data source; the canvas view and all statistics work for every algorithm.
The 9-state counts of the Python build are stored next to each SVG and compared with the page's own JavaScript count when it loads (console warning).

OmniPath edges with a mixed or missing sign are counted as correctly signed whenever the algorithm predicts them.
Missed OmniPath edges (+2/-2) with fewer than ``display_min_families`` resource families are not drawn (the dense NF-kB and JAK-STAT sets have 600+ edges);
the statistics always use all of them.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import re
import time
from pathlib import Path
from typing import Any, Dict, List

import numpy as np

from grn_sim.visualization.graph_export import (
    NINE_STATE_STYLES,
    compute_new_stats_9state,
    export_9state_graphviz_dot,
    render_graphviz_svg,
    renders_graphs,
)

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
INDEX = ROOT / "src/grn_sim/web/static/index.html"
TEMPLATE = HERE / "cellgemma_pathways_page.html"
NTOP = 5
MAX_SHOWN_DB = 150
IORN_FUNCTIONS = ["getResolvedScheme", "isLightMode", "getThemeColors", "circularPositions", "drawDirectedEdge", "drawGraphOnCanvas",
                  "drawRoundRect", "drawExpressionHeatmap"]


def iorn_assets() -> tuple[str, str]:
    src = INDEX.read_text()
    css = src[src.index("<style>") + len("<style>"):src.index("</style>")]

    def fn(name: str) -> str:
        m = re.search(rf"\n    function {name}\(", src)
        assert m, f"{name} not found in {INDEX}"
        start = m.start() + 1
        return src[start:src.index("\n    }\n", start) + len("\n    }\n")]

    js = "\n".join(fn(n) for n in IORN_FUNCTIONS)
    step = "const step = N > 14 ? 2 : 1;"
    assert step in js, "heat-map label step changed in index.html"
    return css, js.replace(step, "const step = Math.max(1, Math.ceil(N / 24));   // changed for this page: at most ~24 labels")


def display_threshold(S: Dict[str, Any]) -> int:
    fam = [d[4] for d in S["db"] if d[0] != d[1]]
    for f in range(1, max(fam, default=1) + 2):
        if sum(1 for v in fam if v >= f) <= MAX_SHOWN_DB:
            return f
    return 1


def local_matrices(S: Dict[str, Any], X: Dict[str, Any], alg: str):
    """True (OmniPath) and predicted signed matrices [target, regulator] over the genes of the source, as in the page's JavaScript."""
    pos = {g: i for i, g in enumerate(X["genes"])}
    n = len(pos)
    P, T, NF = np.zeros((n, n)), np.zeros((n, n)), np.zeros((n, n))
    for reg, tgt, sg, *_ in X["algorithms"][alg]["edges"][:X["k"]]:
        if reg in pos and tgt in pos:
            P[pos[tgt], pos[reg]] = sg
    regs = set(X["regulators"]) if "regulators" in X else None       # partial screen (drugs): only edges of the drugged regulators can be found
    for reg, tgt, _kinds, sg, nfam in S["db"]:
        if reg in pos and tgt in pos and reg != tgt and (regs is None or reg in regs):
            t, r = pos[tgt], pos[reg]
            T[t, r] = sg or (P[t, r] or 1)
            NF[t, r] = nfam
    return T, P, NF


def svg_views(a: np.ndarray, names: List[str], title: str) -> Dict[str, Any]:
    nodes = sorted(set(np.nonzero(a)[0]) | set(np.nonzero(a)[1]))
    if not nodes:
        return {"too_big": False, "hier": "", "grid": "", "dot": ""}
    sub = a[np.ix_(nodes, nodes)]
    nm = [names[i] for i in nodes]
    if not renders_graphs(len(nodes)):
        return {"too_big": True}
    dot = export_9state_graphviz_dot(sub, nm, graph_name=title, layout="dot")
    return {"hier": render_graphviz_svg(dot, engine="dot", matrix=sub, gene_names=nm, is_9state=True),
            "grid": render_graphviz_svg(dot, engine="dot", matrix=sub, gene_names=nm, is_9state=True, layout="grid"), "dot": dot}


def drug_payload(res: Dict[str, Any], dj: Dict[str, Any]) -> Dict[str, Any]:
    """What the Drugs tab needs from the retrieval json (scripts/score_cellgemma_drugs.py): table, per-decoder run statistics, per-set summary and per-drug ranks."""
    sets: Dict[str, Any] = {}
    for sid, S in dj["sets"].items():
        genes = S["genes"]

        def cell(r: Any) -> Any:
            if not r:
                return None
            return {"rank": r["rank"], "candidates": r["candidates"], "rho": r["rho"], "norm_rank": round(r["norm_rank"], 4),
                    "best_target": genes[r["best_target"]], "top": [genes[i] for i in r["top"]]}
        sets[sid] = {"title": S["title"], "summary": S["summary"],
                     "drugs": {d: {dec: {"targets": e["targets"], "cellgemma": cell(e.get("cellgemma")), "measured": cell(e.get("measured"))} for dec, e in by.items()}
                               for d, by in S["drugs"].items()}}
    keep = ("drug", "pathways", "targets_in_set", "secondary_targets_in_set", "action", "evidence")
    n = len(dj["drugs"])
    runs = ", ".join(f"{x['drugs']} on {'A549' if d == 'tahoe' else 'K562'} control cells ({d} decoder)" for d, x in dj["decoders"].items())
    return {
        "table": [{k: r[k] for k in keep} for r in dj["drugs"]], "decoders": dj["decoders"], "sets": sets,
        "intro": (f"{n} small molecules with a known target among the genes of these pathways (curated in examples/cellgemma_pathways/pathway_drugs.tsv, with PubChem structures and the evidence for each target) "
                  f"were given to CellGemma's small-molecule decoders as drug name, SMILES and 0.5 uM: {runs}. A drug is treated as a perturbation of the first of its targets that lies in the pathway "
                  "(other targets are used only to exclude genes from the comparison), so the screens are partial: a few drugged genes, the whole pathway as response."),
        "retrieval_note": ("For every drug the predicted response over the pathway genes is compared (Spearman) with the response to knocking down each candidate gene of the pathway, as predicted by CellGemma "
                           "and, where the gene is in Replogle K562, as measured; the target genes themselves are left out of the comparison and profiles are centred on the mean of their kind. "
                           "'Mean rank' is the rank of the best-matching true target among the candidates scaled to 0-1 (0.5 = chance for one target; lower = better); p compares it with 20,000 random target sets of the same size."),
        "inference_note": ("The algorithms are fitted on the drugged genes' responses as a partial screen (see the notes below for how a drug is entered). Only pairs whose regulator is drugged are ranked and counted, "
                           "k = number of genes of the pathway. The last column repeats the fit with each drug attributed to a random other gene of the pathway with a similar number of OmniPath targets (degree-matched shuffle, "
                           f"{res['drugs']['shuffles']} times): the best algorithm there is what the same responses give when the target label is wrong. Compare hits with those of the shuffles as hits / expected hits, not as raw counts (see cellgemma_drugs.md)."),
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--json", type=Path, default=ROOT / "docs/results/cellgemma_pathways.json")
    ap.add_argument("--out", type=Path, default=ROOT / "docs/results/cellgemma_pathways.html")
    ap.add_argument("--drugs-json", type=Path, default=ROOT / "docs/results/cellgemma_drugs.json", help="retrieval results of score_cellgemma_drugs.py (Drugs tab); skipped if absent")
    a = ap.parse_args()
    spec = importlib.util.spec_from_file_location("cellgemma_pathway_graphs", HERE / "cellgemma_pathway_graphs.py")
    graphs = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(graphs)

    res = json.load(open(a.json))
    css, js = iorn_assets()
    title, lede = graphs.headline(res)
    n_svg = 0
    for sid, S in res["sets"].items():
        F = S["display_min_families"] = display_threshold(S)
        # pathway graph: OmniPath edges with >= F resource families; sign 0 (mixed / unknown) is drawn as the grey +2 class
        use = [d for d in S["db"] if d[0] != d[1] and d[4] >= F]
        ids = sorted({g for d in use for g in d[:2]})
        ix = {g: i for i, g in enumerate(ids)}
        m = np.zeros((len(ids), len(ids)), int)
        for reg, tgt, _k, sg, _n in use:
            m[ix[tgt], ix[reg]] = 1 if sg > 0 else -1 if sg < 0 else 2
        S["views"] = {"gt": svg_views(m, [S["nodes"][g] for g in ids], f"Pathway_{sid}")}
        for src, X in S["sources"].items():
            X["views"] = {}
            for alg in X["ranking"][:NTOP]:
                T, P, NF = local_matrices(S, X, alg)
                st = compute_new_stats_9state(T, P)
                view = np.array(st["a_stats"]).copy()
                view[(np.abs(view) == 2) & (NF < F)] = 0
                v = svg_views(view, [S["nodes"][g] for g in X["genes"]], f"Diff_{sid}_{src}_{alg}")
                v["check"] = st["state_counts"]
                X["views"][alg] = v
                n_svg += 2
            for alg, A in X["algorithms"].items():
                if "edges" in A:
                    A["edges"] = A["edges"][:X["k"]]                 # the page draws the top-k edges only
        for key in ("z_specific", "named_in_prompt", "input_names", "own_z", "cellgemma"):
            S.pop(key, None)
    notes = [
        "AUPR x = average precision against the OmniPath edges among the genes, divided by the share of ordered pairs that are OmniPath edges (1 = chance). "
        "'Known in top k' counts OmniPath edges among the k highest-ranked pairs (k = number of genes) with the number expected at random and a one-sided hypergeometric p, "
        "not corrected for 25 algorithms. 'Best of 25 random rankings' is the 95th percentile of the best AUPR x among 25 random rankings: the bar the top algorithm has to clear.",
        "Class of a predicted edge: in OmniPath (for a TF-target edge the sign must agree); reverse edge only (OmniPath has j -> i); new, measured (no database support, the measured "
        "knockdown of the regulator moves the target in the predicted direction, |z| >= 3 also after removing the target's average response to all 2,057 knockdowns); "
        "contradicted (a TF-target edge of the opposite sign, or the measured knockdown leaves the target unchanged, |z| < 1, or moves it the other way); unsupported (none of these).",
        "The 9-state colours are GRN-Sim's, with OmniPath as the reference network: every predicted edge that is not in OmniPath is drawn as a false positive (+3/-3), also the 'new, measured' ones; "
        "the table gives the finer class. OmniPath edges with a mixed or missing sign count as correctly signed when predicted.",
        "Most OmniPath edges in these pathways are protein-level (phosphorylation, ubiquitination, binding) and need not change any mRNA, so low recovery is expected even from perfect expression data. "
        "OmniPath is dense in NF-kB and JAK-STAT (19% and 24% of ordered pairs), so database edges come up by chance too: compare with the random rows.",
        "CellGemma's prompts list the STRING partners of each knocked-down gene, so edges recovered from its predictions can be recall of those lists.",
        "K562 is unstimulated, so NF-kB and JAK-STAT signalling is largely inactive; the measured NF-kB set has too few knocked-down genes to be used.",
        f"CellBox and CPA-Lite train with the global torch random generator and ignore the seed of the algorithm registry; here each is fitted {graphs.SEEDS} times and the |A| matrices are averaged "
        "(the info mark in the table gives the AUPR range of the single seeds). Without this the ranking of the five best changed from run to run.",
        "Missed OmniPath edges with fewer resource families than the threshold of the pathway are not drawn in the differential graph (dense sets); all statistics use every OmniPath edge.",
    ]
    data_note = ("Data: CellGemma predictions are the pilot runs of 2026-12-05 (condition 'links', one predicted knockdown per gene); measured knockdowns are Replogle K562 essential CRISPRi pseudobulk, "
                 "only genes that are both knocked down and measured. Knowledge: OmniPath signalling and TF-target tables, directed edges. Each algorithm is fitted on the square knockdown x response matrix "
                 "(k_est = 3, no regularisation) and its |A| ranks all ordered gene pairs. The graphs and charts are GRN-Sim's own (see the header of scripts/build_cellgemma_pathways_page.py).")
    drugs = None
    if a.drugs_json.exists() and "drugs" in res:
        drugs = drug_payload(res, json.load(open(a.drugs_json)))
        notes += [
            "Drug sources (partial screens): a drug does not change the mRNA of its target, so the target's own entry, which every Gardner-type algorithm reads as the knockdown, is set to a knockdown of the typical "
            "strength of the pathway's predicted knockdowns (median own response), downwards for inhibitors and upwards for activators (U equal to it, as U = diag(diag X) for the knockdown matrices); "
            "the other entries are the drug's predicted response, centred on the mean of all drugs of the decoder. Drugs on the same target are averaged. The predicted sign of an edge is that of the drug's action times the response.",
            "Drug responses come from small-molecule decoders trained on cell lines other than the pathway's knockdown references where noted: the tahoe decoder uses A549 control cells, the Replogle reference is K562. "
            "The measured z of an edge (class 'new' / 'contradicted') is always from the K562 knockdown of the regulator, a proxy for the drug.",
            "Drug prompts name the drug, its SMILES and a concentration only: unlike the knockdown prompts they carry no STRING partners of the target, so recovered edges are not recall of listed partners.",
        ]
    payload = {"res": res, "styles": {str(k): v for k, v in NINE_STATE_STYLES.items()}, "notes": notes, **({"drugs": drugs} if drugs else {})}
    html = (TEMPLATE.read_text().replace("/*IORN_CSS*/", css).replace("/*IORN_JS*/", js).replace("/*TITLE*/", title).replace("/*LEDE*/", lede)
            .replace("/*DATA_NOTE*/", data_note).replace("/*DATE*/", res.get("generated", time.strftime("%Y-%m-%d")))
            .replace("/*DATA*/", json.dumps(payload, separators=(",", ":")).replace("</", "<\\/")))
    a.out.write_text(html)
    print(f"wrote {a.out} ({len(html) / 1e6:.2f} MB, {n_svg} SVG views)")


if __name__ == "__main__":
    main()
