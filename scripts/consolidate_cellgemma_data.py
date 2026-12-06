"""
One consolidated, re-runnable dataset of everything local about the CellGemma pathway sets.

    python -I scripts/consolidate_cellgemma_data.py --pilot data/downloads/cellgemma/pilot \
        --replogle data/downloads/replogle/K562_essential_normalized_bulk_01.h5ad --analysis docs/results/cellgemma_pathways.json \
        --triggered docs/results/cellgemma_triggered_genes.json --drugs-tsv examples/cellgemma_pathways/pathway_drugs.tsv \
        --out docs/results/cellgemma_consolidated

Writes into ``--out``:
  perturbations.tsv   one row per perturbation (knockdown or drug) x set x decoder x condition: what was run, how big CellGemma's answer is (genes listed, set genes listed,
                      own gene lowered, token limit hit) and, for knockdowns that exist in the Replogle K562 essential screen, how strongly they are triggered there
                      (own z, genes with |z| >= 5, triggered / specifically triggered).
  profiles.npz        per set ``<s>``: ``<s>__genes`` (current symbols), ``<s>__inputs`` (names of the pathway lists), ``<s>__cg_links`` / ``__cg_symbol`` / ``__cg_shuffled``
                      (CellGemma predicted knockdown x response, mean over cells, NaN rows = not run), ``__cg_links_c0`` / ``__cg_links_c1`` (single control cells), ``__measured``
                      (Replogle K562 knockdown x response, normalised-expression difference to non-targeting; NaN rows = not in the screen), ``__omnipath_edge`` / ``__omnipath_sign``
                      ([regulator, target]), ``__drug_<decoder>`` (drug x response, mean over cells; NaN = gene not in the decoder panel) with ``__drug_<decoder>__names``.
  README.md           what is in the files and how many of each.
Every number comes from files already on disk; nothing is downloaded.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cellgemma_pathway_graphs import find, load_drug_runs, replogle  # noqa: E402

CONDS = ("links", "symbol", "shuffled")


def read_runs(path: Path) -> Dict[str, Dict[Any, List[Dict[str, Any]]]]:
    out: Dict[str, Dict[Any, List[Dict[str, Any]]]] = defaultdict(lambda: defaultdict(list))
    if path.exists():
        for line in open(path):
            r = json.loads(line)
            out[r["gene"]][(r["condition"], r["cell"])].append(r)
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pilot", type=Path, required=True)
    ap.add_argument("--replogle", type=Path, required=True)
    ap.add_argument("--analysis", type=Path, required=True)
    ap.add_argument("--triggered", type=Path, required=True)
    ap.add_argument("--drugs-tsv", type=Path, required=True)
    ap.add_argument("--out", type=Path, default=Path("docs/results/cellgemma_consolidated"))
    a = ap.parse_args()
    res, trig = json.load(open(a.analysis)), json.load(open(a.triggered))
    X, base, _sd, _common, col, rows = replogle(a.replogle)
    table = list(csv.DictReader(open(a.drugs_tsv), delimiter="\t"))
    drug_runs = {dec: load_drug_runs(a.pilot / f"drugs_{dec}.jsonl") for dec in ("tahoe", "k562", "sciplex")}
    arrays: Dict[str, np.ndarray] = {}
    perts: List[Dict[str, Any]] = []
    counts: Dict[str, Dict[str, int]] = {}
    for sid, S in res["sets"].items():
        inputs, names = S["input_names"], S["nodes"]
        n = len(names)
        ix = {g: i for i, g in enumerate(inputs)}
        arrays[f"{sid}__genes"], arrays[f"{sid}__inputs"] = np.array(names), np.array(inputs)
        tg = {g["input"]: g for g in trig["sets"][sid]["genes"]}
        runs = read_runs(a.pilot / f"{sid}.jsonl")
        cg = {c: np.full((n, n), np.nan) for c in CONDS}
        per_cell = {0: np.full((n, n), np.nan), 1: np.full((n, n), np.nan)}
        for g, by in runs.items():
            if g not in ix:
                continue
            for cond in CONDS:
                recs = [r for (c, _cell), rs in by.items() if c == cond for r in rs]
                if recs:
                    cg[cond][ix[g]] = [np.mean([r["delta"].get(h, np.nan) for r in recs]) for h in inputs]
                    t = tg.get(g, {})
                    cgv = t.get("cellgemma", {})
                    perts.append({"type": "knockdown", "set": sid, "perturbation": g, "targets": names[ix[g]], "decoder": "k562", "control": "k562", "condition": cond, "cells": len(recs),
                                  "genes_listed": float(np.mean([r["n_up"] + r["n_down"] for r in recs])),
                                  "set_genes_listed": float(np.mean([sum(1 for v in r["listed"].values() if v) for r in recs])),
                                  "own_lowered": int(any(r["listed"].get(g) == "down" for r in recs)), "hit_limit": float(np.mean([r["hit_limit"] for r in recs])),
                                  "in_replogle_screen": int(bool(t.get("knocked_down"))), "own_z": t.get("own_z", ""), "n_de_z5": t.get("n_de_z5", ""),
                                  "triggered": int(bool(t.get("triggered"))) if t else "", "triggered_specifically": int(bool(t.get("triggered_specifically"))) if t else "",
                                  "rho_generic": cgv.get("rho_generic", "") if cond == "links" else ""})
            for cell in (0, 1):
                recs = by.get(("links", cell), [])
                if recs:
                    per_cell[cell][ix[g]] = [np.mean([r["delta"].get(h, np.nan) for r in recs]) for h in inputs]
        for cond in CONDS:
            if not np.isnan(cg[cond]).all():
                arrays[f"{sid}__cg_{cond}"] = cg[cond]
        for cell, M in per_cell.items():
            if not np.isnan(M).all() and not np.isnan(per_cell[1]).all():
                arrays[f"{sid}__cg_links_c{cell}"] = M
        meas = np.full((n, n), np.nan)
        for g, i in ix.items():
            kd = find(g, names[i], rows)
            if not kd:
                continue
            v = X[rows[kd]].mean(0) - base
            for h, j in ix.items():
                ms = find(h, names[j], col)
                if ms:
                    meas[i, j] = v[col[ms]]
        arrays[f"{sid}__measured"] = meas
        edge, sign = np.zeros((n, n), np.int8), np.zeros((n, n), np.int8)
        for i, j, _k, sg, _nf in S["db"]:
            edge[i, j], sign[i, j] = 1, sg
        arrays[f"{sid}__omnipath_edge"], arrays[f"{sid}__omnipath_sign"] = edge, sign
        counts[sid] = {"genes": n, "cg_links": int((~np.isnan(cg["links"]).all(1)).sum()), "measured_rows": int((~np.isnan(meas).all(1)).sum()), "omnipath_edges": int(edge.sum())}
        for dec, R in drug_runs.items():
            if not R:
                continue
            rows_d = [d for d in R if any(sid in r["pathways"].split(",") for r in table if r["drug"] == d)]
            if not rows_d:
                continue
            D = np.array([[R[d]["delta"].get(h, np.nan) for h in inputs] for d in rows_d])
            arrays[f"{sid}__drug_{dec}"] = D
            arrays[f"{sid}__drug_{dec}__names"] = np.array(rows_d)
            for d in rows_d:
                r = next(r for r in table if r["drug"] == d)
                perts.append({"type": "drug", "set": sid, "perturbation": d, "targets": r["targets_in_set"], "decoder": dec, "control": "k562" if dec != "tahoe" else "tahoe", "condition": "drug",
                              "cells": R[d]["cells"], "genes_listed": R[d]["n_up"] + R[d]["n_down"], "hit_limit": R[d]["hit_limit"], "in_replogle_screen": "", "own_z": "", "n_de_z5": "",
                              "triggered": "", "triggered_specifically": "", "set_genes_listed": "", "own_lowered": "", "rho_generic": ""})
            counts[sid][f"drugs_{dec}"] = len(rows_d)
    a.out.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(a.out / "profiles.npz", **arrays)
    cols = ["type", "set", "perturbation", "targets", "decoder", "control", "condition", "cells", "genes_listed", "set_genes_listed", "own_lowered", "hit_limit", "in_replogle_screen",
            "own_z", "n_de_z5", "triggered", "triggered_specifically", "rho_generic"]
    with open(a.out / "perturbations.tsv", "w") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        for r in perts:
            w.writerow({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()})
    L = ["# Consolidated CellGemma pathway data", "", f"Generated {time.strftime('%Y-%m-%d %H:%M')} by `scripts/consolidate_cellgemma_data.py` (re-run it when runs finish).", "",
         "- `perturbations.tsv`: one row per perturbation x set x decoder x condition (columns in the script docstring).", "- `profiles.npz`: matrices per set (keys `<set>__...`, see the docstring); load with `numpy.load`.", "",
         "| set | genes | CellGemma knockdowns (links) | measured Replogle rows | OmniPath edges | drugs |", "|---|---|---|---|---|---|"]
    for sid, c in counts.items():
        dr = ", ".join(f"{k[6:]}: {v}" for k, v in c.items() if k.startswith("drugs_")) or "-"
        L.append(f"| {sid} | {c['genes']} | {c['cg_links']} | {c['measured_rows']} | {c['omnipath_edges']} | {dr} |")
    L += ["", f"{len(perts)} perturbation rows. K562 knockdown runs use the k562 decoder and K562 control cell; drug runs: tahoe = A549 control cells, k562 = K562 control cell with the CRISPRi decoder, sciplex = K562 control cell with the SciPlex decoder."]
    (a.out / "README.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
