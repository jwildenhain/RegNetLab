"""
Does CellGemma's predicted response to a pathway drug resemble knocking down the drug's target?

    python -I scripts/score_cellgemma_drugs.py --pilot data/downloads/cellgemma/pilot \
        --replogle data/downloads/replogle/K562_essential_normalized_bulk_01.h5ad \
        --drugs examples/cellgemma_pathways/pathway_drugs.tsv --analysis docs/results/cellgemma_pathways.json \
        --out docs/results/cellgemma_drugs

Inputs (all local; nothing is downloaded): the drug runs of pilot_drugs.py (``drugs_tahoe.jsonl``: A549 control cells, tahoe decoder;
``drugs_k562.jsonl``: K562 control cells, k562 decoder), the curated drug table, CellGemma's own predicted knockdowns of the pathway genes
(``<set>.jsonl``, K562 decoder) and the Replogle K562 CRISPRi pseudobulk (measured knockdowns).

For every drug and every pathway it belongs to: the drug's predicted response over the pathway genes (target genes left out) is compared by Spearman
correlation with the response to knocking down each candidate gene of the pathway (candidate gene left out too), as predicted by CellGemma and, where
the gene was knocked down in Replogle, as measured. Before correlating, the profiles are centred on the mean of their own kind (all drugs of that decoder;
all knockdowns of that source), so the response shared by every perturbation does not count. The retrieval rank of a drug is the rank of its best-matching
true target among the candidates, scaled to 0-1 (0.5 = chance); the p value compares the mean over drugs with 20,000 random draws of target sets of the same size.
Also reported: how similar the predicted responses of different drugs are to each other (median pairwise Spearman, raw), the number of genes the model lists,
and how often the 8,192-token limit was hit.

Writes ``<out>.json`` (all numbers; the Drugs tab of cellgemma_pathways.html reads it) and ``<out>.md`` (tables). The network-inference part (drugs as a partial screen,
shuffled-target control) is computed by cellgemma_pathway_graphs.py --drugs-tsv and summarised here from the analysis json.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
from scipy.stats import rankdata

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cellgemma_pathway_graphs import find, load_cellgemma, load_drug_runs, replogle  # noqa: E402

MIN_COMMON = 10
N_PERM = 20000


def spearman_rows(A: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Spearman correlation of every row of A with b (NaN-free inputs)."""
    ra = np.apply_along_axis(rankdata, 1, A)
    rb = rankdata(b)
    ra = ra - ra.mean(1, keepdims=True)
    rb = rb - rb.mean()
    den = np.sqrt((ra ** 2).sum(1) * (rb ** 2).sum())
    return (ra @ rb) / np.where(den > 0, den, np.nan)


def retrieval(drug_vec: np.ndarray, cand: np.ndarray, resp_ok: np.ndarray, cand_ids: List[int], targets: List[int],
              drop_resp: List[int]) -> Dict[str, Any] | None:
    """rank of the best true target among candidates; profiles centred already. cand [candidate, response gene]."""
    keep = resp_ok.copy()
    keep[drop_resp] = False
    scores = []
    for c, g in enumerate(cand_ids):
        k = keep & ~np.isnan(cand[c])
        k[g] = False                                                        # the candidate's own gene is not a response
        if k.sum() < MIN_COMMON:
            scores.append(np.nan)
            continue
        scores.append(float(spearman_rows(cand[c:c + 1, k], drug_vec[k])[0]))
    scores = np.array(scores)
    ok = ~np.isnan(scores)
    tpos = [i for i, g in enumerate(cand_ids) if g in targets and ok[i]]
    if not tpos or ok.sum() < 5:
        return None
    order = np.argsort(-np.where(ok, scores, -np.inf))
    rank = {int(i): r + 1 for r, i in enumerate(order[:ok.sum()])}
    best = min(tpos, key=lambda i: rank[i])
    return {"candidates": int(ok.sum()), "targets_testable": [int(cand_ids[i]) for i in tpos], "best_target": int(cand_ids[best]), "rho": round(float(scores[best]), 3),
            "rank": rank[best], "norm_rank": (rank[best] - 0.5) / ok.sum(), "top": [int(cand_ids[i]) for i in order[:3]]}


REF = {"cellgemma": "CellGemma-predicted knockdown (K562 decoder)", "measured": "Replogle K562 measured knockdown"}
DEC = {"tahoe": "A549 cells, tahoe decoder", "k562": "K562 cells, k562 decoder"}


def render(out: Dict[str, Any], analysis: Dict[str, Any]) -> str:
    L = ["# CellGemma drug responses as perturbations", "",
         f"Generated {out['generated']} by `scripts/score_cellgemma_drugs.py` from the drug runs of `pilot_drugs.py` (drug name, SMILES, 0.5 uM; control cells of A549 for the tahoe decoder, K562 for the k562 decoder) "
         "and the curated table `examples/cellgemma_pathways/pathway_drugs.tsv`. Interactive version: the *Drugs as perturbations* tab of [cellgemma_pathways.html](cellgemma_pathways.html).", "",
         "## Runs", "", "| decoder | drugs | cells | median genes listed | share hitting the 8,192-token limit | median pairwise Spearman between drugs (raw) |", "|---|---|---|---|---|---|"]
    for dec, x in out["decoders"].items():
        L.append(f"| {DEC[dec]} | {x['drugs']} | {x['cells']} | {x['median_genes_listed']} | {100 * x['hit_limit_share']:.0f}% | {x['median_pairwise_spearman_raw']} |")
    L += ["", "A high pairwise Spearman means the model gives nearly the same response to every drug (a generic drug response), which retrieval cannot see through.", "",
          "## Does the predicted drug response look like knocking down the drug's target?", "",
          "Rank of the best-matching true target among the candidate genes of the pathway (Spearman of the drug response with each candidate's knockdown response, over the other genes of the pathway; "
          "targets and the candidate itself left out; profiles centred on the mean of their kind). Mean normalised rank: 0.5 = chance for one target, 0 = always first. "
          "p = share of 20,000 random target sets of the same sizes with a mean at least as good.", "",
          "| pathway | drug response | compared with | drugs | mean rank | random | p | ranked 1st / top 3 |", "|---|---|---|---|---|---|---|---|"]
    for sid, S in out["sets"].items():
        for key, v in S["summary"].items():
            dec, ref = key.split("/")
            L.append(f"| {S['title']} | {DEC[dec]} | {REF[ref]} | {v['drugs']} | {v['mean_norm_rank']:.3f} | {v['null_mean']:.3f} | {v['p']:.4f} | {v['top1']} / {v['top3']} |")
    L += ["", "Per drug (rank / candidates; `-` = not testable):", "", "| drug | pathway | target | " + " | ".join(f"{d}: vs {r}" for d in out["decoders"] for r in REF) + " |",
          "|---|---|---|" + "---|" * (len(out["decoders"]) * len(REF))]
    for sid, S in out["sets"].items():
        for drug, by in S["drugs"].items():
            first = next(iter(by.values()))
            cells = []
            for dec in out["decoders"]:
                for ref in REF:
                    r = by.get(dec, {}).get(ref)
                    cells.append(f"{r['rank']}/{r['candidates']}" if r else "-")
            L.append(f"| {drug} | {sid} | {', '.join(first['targets'])} | " + " | ".join(cells) + " |")
    srcs = [(sid, k, x) for sid, S in analysis["sets"].items() for k, x in S["sources"].items() if k.startswith("drug_")]
    if srcs:
        L += ["", "## Network inference from the drug perturbations (partial screens)", "",
              "Each drug acts on the first of its targets that lies in the pathway; the drugged genes are the perturbed genes of a partial screen and the whole pathway is the response. Only pairs with a drugged "
              "regulator are ranked (k = number of genes of the pathway). 'Shuffled' repeats the fit with each drug attributed to a random gene of the pathway with a similar number of OmniPath targets (degree-matched; the real targets are excluded): best algorithm per shuffle other than the three baselines (by_chance, gene_features, Pearson), mean (max); the real columns use the same rule. "
              "Hits are compared as hits / expected hits, because drugged genes with many OmniPath edges give many hits whatever the ranking; 'shuffles >= real' counts the shuffles whose best hits / expected is at least the real one. "
              "Detail per algorithm: `cellgemma_pathways.md` and the page.", "",
              "| pathway | data | drugged genes | pairs | OmniPath edges | best algorithm | AUPR x | known in top k (expected) | best of 25 random (95th pct) | shuffled targets: best AUPR x mean (max) | best hits / expected: real | best hits / expected: shuffled mean (shuffles >= real) |", "|---|---|---|---|---|---|---|---|---|---|---|---|"]
        for sid, k, x in srcs:
            base = set(analysis["random"])                      # by_chance, gene_features, pearson: the same exclusion as in the shuffles
            top = next(q for q in x["ranking"] if q not in base)
            a = x["algorithms"][top]
            sb = [v for v in x["shuffle_best_aupr_lift"] if v is not None]
            L.append(f"| {analysis['sets'][sid]['title']} | {k.split('_')[1]} | {len(x['regulators'])} | {x['pairs']} | {x['db_edges']} | {analysis['labels'][top]} | {a['aupr_lift']:.2f} | "
                     f"{a['hits_at_k']} ({x['expected_hits']:.1f}) | {x['null_best_aupr_lift_95']:.2f} | " + (f"{np.mean(sb):.2f} ({max(sb):.2f})" if sb else "-") + " | " + hits_ratio(x, base) + " |")
    return "\n".join(L) + "\n"


def hits_ratio(x: dict, baselines: set) -> str:
    """'real | shuffled mean (n shuffles >= real)' for the best hits / expected hits over the non-baseline algorithms."""
    cand = [v["hits_at_k"] for k, v in x["algorithms"].items() if k not in baselines and v.get("hits_at_k") is not None]
    sh, se = x.get("shuffle_best_hits") or [], x.get("shuffle_expected_hits") or []
    if not cand or not x.get("expected_hits") or not sh or len(sh) != len(se):
        return "- | -"
    real = max(cand) / x["expected_hits"]
    ratios = [h / e for h, e in zip(sh, se) if e]
    return f"{real:.2f} | {np.mean(ratios):.2f} ({sum(r >= real for r in ratios)}/{len(ratios)})"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pilot", type=Path, required=True)
    ap.add_argument("--replogle", type=Path, required=True)
    ap.add_argument("--drugs", type=Path, required=True)
    ap.add_argument("--analysis", type=Path, required=True, help="cellgemma_pathways.json (gene names of the sets)")
    ap.add_argument("--out", type=Path, default=Path("docs/results/cellgemma_drugs"))
    a = ap.parse_args()
    rng = np.random.default_rng(0)
    table = list(csv.DictReader(open(a.drugs), delimiter="\t"))
    res = json.load(open(a.analysis))
    X, base, sd, common, col, rows = replogle(a.replogle)
    runs = {dec: load_drug_runs(a.pilot / f"drugs_{dec}.jsonl") for dec in ("tahoe", "k562")}
    out: Dict[str, Any] = {"generated": time.strftime("%Y-%m-%d"), "drugs": table, "decoders": {}, "sets": {}}
    for dec, R in runs.items():
        if not R:
            continue
        allv = np.array([[R[d]["delta"][g] for g in next(iter(R.values()))["delta"]] for d in R])
        rr = np.apply_along_axis(rankdata, 1, allv)
        rr = rr - rr.mean(1, keepdims=True)
        cc = (rr @ rr.T) / np.sqrt(np.outer((rr ** 2).sum(1), (rr ** 2).sum(1)))
        iu = np.triu_indices(len(R), 1)
        out["decoders"][dec] = {"drugs": len(R), "cells": int(np.mean([R[d]["cells"] for d in R])), "median_pairwise_spearman_raw": round(float(np.median(cc[iu])), 3),
                                "median_genes_listed": int(np.median([R[d]["n_up"] + R[d]["n_down"] for d in R])),
                                "hit_limit_share": round(float(np.mean([R[d]["hit_limit"] for d in R])), 3),
                                "median_seconds": round(float(np.median([R[d]["seconds"] for d in R])), 1)}
    for sid, S in res["sets"].items():
        names, inputs = S["nodes"], S["input_names"]
        ix_by = {}
        for i, (n, g) in enumerate(zip(names, inputs)):
            ix_by[n], ix_by[g] = i, i
        n = len(names)
        # candidate knockdown profiles over the n set genes: CellGemma predicted and Replogle measured
        _, delta = load_cellgemma(a.pilot / f"{sid}.jsonl")
        cg = np.full((n, n), np.nan)
        for g, dv in delta.items():
            for h, v in dv.items():
                if g in ix_by and h in ix_by:
                    cg[ix_by[g], ix_by[h]] = v
        me = np.full((n, n), np.nan)
        for i in range(n):
            kd = find(inputs[i], names[i], rows)
            if not kd:
                continue
            v = X[rows[kd]].mean(0) - base
            for j in range(n):
                ms = find(inputs[j], names[j], col)
                if ms:
                    me[i, j] = v[col[ms]]
        refs = {"cellgemma": cg, "measured": me}
        for name, M in refs.items():
            M -= np.nanmean(M, axis=0, keepdims=True)                      # centre on the mean knockdown of the source
        S_out: Dict[str, Any] = {"title": S["title"], "genes": names, "drugs": {}}
        for dec, R in runs.items():
            if not R:
                continue
            gnames = list(next(iter(R.values()))["delta"].keys())
            in_set = [g for g in gnames if g in ix_by]
            # response vector of every drug over this set's genes (NaN where the gene is not in the decoder panel)
            vec = {}
            for d in R:
                v = np.full(n, np.nan)
                for g in in_set:
                    v[ix_by[g]] = R[d]["delta"][g]
                vec[d] = v
            mean_vec = np.nanmean(np.array([vec[d] for d in R]), axis=0)
            for row in table:
                if sid not in row["pathways"].split(",") or row["drug"] not in R:
                    continue
                tg = [ix_by[t] for t in (row["targets_in_set"] + "," + row["secondary_targets_in_set"]).split(",") if t and t in ix_by]
                prim = [ix_by[t] for t in row["targets_in_set"].split(",") if t and t in ix_by]
                if not prim:
                    continue
                dv = vec[row["drug"]] - mean_vec
                resp_ok = ~np.isnan(dv)
                entry = {"targets": [names[i] for i in prim], "decoder": dec}
                for rname, M in refs.items():
                    cand_ids = [i for i in range(n) if not np.isnan(M[i]).all()]
                    r = retrieval(np.nan_to_num(dv), M[cand_ids], resp_ok, cand_ids, set(prim), tg)
                    entry[rname] = r
                S_out["drugs"].setdefault(row["drug"], {})[dec] = entry
        # permutation p per decoder and reference: mean normalised rank over drugs vs random target sets of the same size
        S_out["summary"] = {}
        for dec in runs:
            for rname, M in refs.items():
                ents = [(d, e[dec][rname]) for d, e in S_out["drugs"].items() if dec in e and e[dec].get(rname)]
                if not ents:
                    continue
                obs = float(np.mean([r["norm_rank"] for _, r in ents]))
                sims = np.zeros(N_PERM)
                for _d, r in ents:
                    c, k = r["candidates"], len(r["targets_testable"])
                    sims += (np.min(rng.integers(1, c + 1, size=(N_PERM, k)), axis=1) - 0.5) / c if k == 1 else \
                        np.array([(np.min(rng.choice(c, size=k, replace=False)) + 0.5) / c for _ in range(N_PERM)])
                sims /= len(ents)
                S_out["summary"][f"{dec}/{rname}"] = {"drugs": len(ents), "mean_norm_rank": round(obs, 3), "null_mean": round(float(sims.mean()), 3),
                                                      "p": round(float((np.sum(sims <= obs) + 1) / (N_PERM + 1)), 4),
                                                      "top3": sum(1 for _, r in ents if r["rank"] <= 3), "top1": sum(1 for _, r in ents if r["rank"] == 1)}
        out["sets"][sid] = S_out
        print(sid, json.dumps(S_out["summary"]), flush=True)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    json.dump(out, open(f"{a.out}.json", "w"), separators=(",", ":"))
    Path(f"{a.out}.md").write_text(render(out, res))
    print("wrote", f"{a.out}.json and .md")


if __name__ == "__main__":
    main()
