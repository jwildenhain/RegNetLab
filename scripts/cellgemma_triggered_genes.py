"""
Which genes of the CellGemma pathway sets are "well triggered" in the measured K562 CRISPRi data, and so can serve as a reference?

    python -I scripts/cellgemma_triggered_genes.py --replogle data/downloads/replogle/K562_essential_normalized_bulk_01.h5ad \
        --analysis docs/results/cellgemma_pathways.json --cart-sets <pilot>/cart_sets.json --out docs/results/cellgemma_triggered_genes

For every gene of every set that was knocked down in the Replogle K562 essential screen (2,057 knockdowns, pseudobulk, 8,563 measured genes) and is measured itself:
  own_z       response of the targeted gene / sd of the 109 non-targeting pseudobulk rows (knockdown efficiency; negative = lowered)
  n_de_z3/z5  number of other genes with |z| >= 3 / 5 (z = response / sd of the non-targeting rows)
  n_de_spec   the same (|z| >= 5) after subtracting the average response of all 2,057 knockdowns (the response every knockdown shares: growth / stress)
Null: the |z| >= 5 count of each non-targeting row against the mean and sd of the other non-targeting rows (leave one out); heavy-tailed (95th percentile 11, maximum 61),
so the threshold is the 99th percentile. A gene counts as "triggered" if its |z| >= 5 count exceeds that, and as "specifically triggered" if its specific count does. These are z-score counts on pseudobulk, not the paper's Anderson-Darling DEG test or TRADE impact, which need the single-cell data.

CellGemma's own view (``--pilot``, the pilot runs of CellGemma, nothing else): for every knocked-down gene the size of its predicted response (genes listed, set genes listed,
spread of the predicted delta over the set), how specific it is (Spearman of the gene's delta over the set genes with the mean delta of all other knockdowns of the set: high =
the generic response), whether the model lists the gene itself as lowered, how often the 8,192-token limit was hit and, where the runs exist, whether the response survives a
change of control cell (tRNA, 2 cells) and of the partner genes in the prompt (tRNA, shuffled). Per set: Spearman across genes between CellGemma's response spread and the
measured number of genes with |z| >= 5, i.e. whether CellGemma knows which knockdowns are strong.

Genes not in the essential screen (not essential in K562, or not expressed) have no measured knockdown here: that is the main limit of this reference, and it
is reported per set. All inputs are local third-party data read as data.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path
from typing import Any, Dict, List

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cellgemma_pathway_graphs import find, replogle  # noqa: E402


def null_counts(Xnt: np.ndarray, thr: float) -> np.ndarray:
    """Leave-one-out |z| >= thr counts for every non-targeting row."""
    out = []
    for i in range(len(Xnt)):
        rest = np.delete(Xnt, i, axis=0)
        mu, sd = rest.mean(0), rest.std(0)
        sd = np.where(sd > 0, sd, np.inf)
        out.append(int((np.abs((Xnt[i] - mu) / sd) >= thr).sum()))
    return np.array(out)


def load_runs(path: Path) -> Dict[str, Dict[str, Any]]:
    """gene (name of the pathway list) -> per condition/cell records of a pilot jsonl."""
    out: Dict[str, Dict[str, Any]] = {}
    if path.exists():
        for line in open(path):
            r = json.loads(line)
            out.setdefault(r["gene"], {})[(r["condition"], r["cell"])] = r
    return out


def spear(a: np.ndarray, b: np.ndarray) -> float:
    from scipy.stats import spearmanr
    ok = ~(np.isnan(a) | np.isnan(b))
    return float(spearmanr(a[ok], b[ok])[0]) if ok.sum() >= 5 and np.ptp(a[ok]) > 0 and np.ptp(b[ok]) > 0 else float("nan")


def cellgemma_view(runs: Dict[str, Dict[str, Any]], genes: List[str]) -> Dict[str, Dict[str, Any]]:
    """Per gene: size, specificity and stability of CellGemma's predicted response over the genes of the set (condition 'links', mean over cells)."""
    vec = {}
    for g, rr in runs.items():
        links = [r for (cond, _c), r in rr.items() if cond == "links"]
        if links:
            keys = list(links[0]["delta"])
            vec[g] = np.array([np.mean([r["delta"][k] for r in links]) for k in keys])
    out: Dict[str, Dict[str, Any]] = {}
    for g in genes:
        if g not in vec:
            continue
        rr = runs[g]
        links = {c: r for (cond, c), r in rr.items() if cond == "links"}
        keys = list(next(iter(links.values()))["delta"])
        own = keys.index(g) if g in keys else None
        mask = np.ones(len(keys), bool)
        if own is not None:
            mask[own] = False
        others = [vec[h][mask] for h in vec if h != g and len(vec[h]) == len(keys)]
        e: Dict[str, Any] = {"cells": len(links), "listed": float(np.mean([r["n_up"] + r["n_down"] for r in links.values()])),
                             "set_listed": float(np.mean([sum(1 for v in r["listed"].values() if v) for r in links.values()])),
                             "own_lowered": bool(any(r["listed"].get(g) == "down" for r in links.values())),
                             "hit_limit": float(np.mean([r["hit_limit"] for r in links.values()])), "spread": float(np.std(vec[g][mask]))}
        if others:
            e["rho_generic"] = round(spear(vec[g][mask], np.mean(others, axis=0)), 3)
        if len(links) >= 2:
            c0, c1 = sorted(links)[:2]
            e["rho_cells"] = round(spear(np.array(list(links[c0]["delta"].values()))[mask], np.array(list(links[c1]["delta"].values()))[mask]), 3)
        shuf = [r for (cond, _c), r in rr.items() if cond == "shuffled"]
        if shuf:
            sv = np.array([np.mean([r["delta"][k] for r in shuf]) for k in keys])
            e["rho_shuffled"] = round(spear(vec[g][mask], sv[mask]), 3)
        e["spread"] = round(e["spread"], 4)
        out[g] = e
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--replogle", type=Path, required=True)
    ap.add_argument("--analysis", type=Path, required=True)
    ap.add_argument("--cart-sets", type=Path, default=None)
    ap.add_argument("--pilot", type=Path, default=None, help="CellGemma pilot folder with <set>.jsonl (adds CellGemma's own view)")
    ap.add_argument("--out", type=Path, default=Path("docs/results/cellgemma_triggered_genes"))
    a = ap.parse_args()
    import anndata as ad
    X, base, sd, common, col, rows = replogle(a.replogle)
    names = [str(x) for x in ad.read_h5ad(a.replogle).obs_names]
    nt = np.array(["non-targeting" in n for n in names])
    Xnt = X[nt]
    nulls = {thr: null_counts(Xnt, thr) for thr in (3.0, 5.0)}
    sdz = np.where(sd > 0, sd, np.inf)
    thr99 = float(np.percentile(nulls[5.0], 99))                        # the shared response does not exist in non-targeting rows: one null for both counts
    res = json.load(open(a.analysis))
    sets: Dict[str, Dict[str, Any]] = {sid: {"title": S["title"], "genes": list(zip(S["input_names"], S["nodes"]))} for sid, S in res["sets"].items()}
    if a.cart_sets:
        cs = json.load(open(a.cart_sets))["cart_gpnmb"]
        for case, title in (("car_t_signaling", "CAR T signalling (curated, extended nodes)"), ("gpnmb_thyroid", "GPNMB / thyroid (curated, extended nodes)")):
            sets[case] = {"title": title, "genes": [(g, g) for g in cs["cases"][case]]}
    out: Dict[str, Any] = {"generated": time.strftime("%Y-%m-%d"), "n_knockdowns": len(rows), "n_measured_genes": len(col), "n_nontargeting": int(nt.sum()),
                           "null": {"z3_max": int(nulls[3.0].max()), "z3_p95": float(np.percentile(nulls[3.0], 95)), "z5_max": int(nulls[5.0].max()),
                                    "z5_p95": float(np.percentile(nulls[5.0], 95)), "z5_p99": thr99}, "sets": {}}
    for sid, S in sets.items():
        rec: List[Dict[str, Any]] = []
        cgv = cellgemma_view(load_runs(a.pilot / f"{sid}.jsonl"), [i for i, _ in S["genes"]]) if a.pilot else {}
        for inp, cur in S["genes"]:
            kd, ms = find(inp, cur, rows), find(inp, cur, col)
            r: Dict[str, Any] = {"gene": cur, "input": inp, "knocked_down": bool(kd), "measured": bool(ms)}
            if kd:
                v = X[rows[kd]].mean(0) - base
                z = v / sdz
                zs = (v - common) / sdz
                others = np.ones(len(z), bool)
                if ms:
                    r["own_z"] = round(float(z[col[ms]]), 2)
                    others[col[ms]] = False
                r.update(n_cells_rows=len(rows[kd]), n_de_z3=int((np.abs(z[others]) >= 3).sum()), n_de_z5=int((np.abs(z[others]) >= 5).sum()),
                         n_de_spec=int((np.abs(zs[others]) >= 5).sum()))
                r["triggered"] = bool(r["n_de_z5"] > thr99)
                r["triggered_specifically"] = bool(r["n_de_spec"] > thr99)
                r["strong"] = bool(r["n_de_z5"] >= 50)
            if inp in cgv:
                r["cellgemma"] = cgv[inp]
            rec.append(r)
        kds = [r for r in rec if r["knocked_down"]]
        out["sets"][sid] = {"title": S["title"], "genes": rec, "summary": {
            "genes": len(rec), "knocked_down_in_screen": len(kds), "knockdown_efficient_own_z_below_minus3": sum(1 for r in kds if r.get("own_z", 0) <= -3),
            "triggered": sum(1 for r in kds if r["triggered"]), "triggered_specifically": sum(1 for r in kds if r["triggered_specifically"]),
            "strong_z5_ge_50": sum(1 for r in kds if r["strong"])}}
        pair = [(r["cellgemma"]["spread"], r["n_de_z5"]) for r in kds if "cellgemma" in r]
        if len(pair) >= 8:
            out["sets"][sid]["summary"]["cellgemma_spread_vs_measured_de_spearman"] = round(spear(np.array([p[0] for p in pair]), np.array([float(p[1]) for p in pair])), 3)
            out["sets"][sid]["summary"]["cellgemma_genes_with_measured"] = len(pair)
        print(sid, json.dumps(out["sets"][sid]["summary"]), flush=True)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    json.dump(out, open(f"{a.out}.json", "w"), separators=(",", ":"))
    L = ["# Which genes of the pathway sets are triggered in the measured K562 CRISPRi data", "",
         f"Generated {out['generated']} by `scripts/cellgemma_triggered_genes.py` from the local Replogle K562 essential pseudobulk ({out['n_knockdowns']} knockdowns, {out['n_measured_genes']} measured genes, "
         f"{out['n_nontargeting']} non-targeting rows). **Triggered** = number of other genes with |z| >= 5 above the 99th percentile of the same count over the non-targeting rows "
         f"({out['null']['z5_p99']:.0f}; 95th percentile {out['null']['z5_p95']:.0f}, maximum {out['null']['z5_max']}); **specifically triggered** = the same after removing the average response of "
         f"all knockdowns; **strong** = at least 50 genes with |z| >= 5. z = response / sd of the non-targeting rows. Own z <= -3 = efficient knockdown of a measured gene. These are z-score counts on pseudobulk, "
         "not the paper's Anderson-Darling DEG test or TRADE impact. Genes that are not essential in K562 are missing from this screen and have no measured knockdown here.", "",
         "| set | genes | knocked down in screen | own z <= -3 | triggered | specifically triggered | strong (z5 >= 50) |", "|---|---|---|---|---|---|---|"]
    for sid, S in out["sets"].items():
        s = S["summary"]
        L.append(f"| {S['title']} | {s['genes']} | {s['knocked_down_in_screen']} | {s['knockdown_efficient_own_z_below_minus3']} | {s['triggered']} | {s['triggered_specifically']} | {s['strong_z5_ge_50']} |")
    for sid, S in out["sets"].items():
        sm = S["summary"]
        L += ["", f"## {S['title']}", ""]
        if "cellgemma_spread_vs_measured_de_spearman" in sm:
            L += [f"CellGemma's response spread vs the measured number of genes with |z| >= 5: Spearman {sm['cellgemma_spread_vs_measured_de_spearman']} over {sm['cellgemma_genes_with_measured']} knockdowns.", ""]
        L += ["| gene | own z | genes z>=3 | genes z>=5 | genes specific z>=5 | triggered | specifically | CellGemma: genes listed | set genes listed | spread | rho generic | own lowered | hit limit | rho cells | rho shuffled |",
              "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
        cg = lambda r, k, f="{}": (f.format(r["cellgemma"][k]) if "cellgemma" in r and k in r["cellgemma"] else "-")
        for r in sorted((r for r in S["genes"] if r["knocked_down"] or "cellgemma" in r), key=lambda r: -r.get("n_de_spec", -1)):
            L.append(f"| {r['gene']} | {r.get('own_z', '-')} | {r.get('n_de_z3', '-')} | {r.get('n_de_z5', '-')} | {r.get('n_de_spec', '-')} | {'yes' if r.get('triggered') else 'no'} | "
                     f"{'yes' if r.get('triggered_specifically') else 'no'} | {cg(r, 'listed', '{:.0f}')} | {cg(r, 'set_listed', '{:.0f}')} | {cg(r, 'spread')} | {cg(r, 'rho_generic')} | "
                     f"{cg(r, 'own_lowered')} | {cg(r, 'hit_limit', '{:.1f}')} | {cg(r, 'rho_cells')} | {cg(r, 'rho_shuffled')} |")
        L += ["", "Not knocked down in the screen: " + (", ".join(r["gene"] for r in S["genes"] if not r["knocked_down"]) or "none"), ""]
    Path(f"{a.out}.md").write_text("\n".join(L) + "\n")
    print("wrote", f"{a.out}.json and .md")


if __name__ == "__main__":
    main()
