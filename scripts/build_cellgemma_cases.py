"""
Writes the CellGemma-report test datasets: for each curated network (``grn_sim.benchmarks.cellgemma_cases``) a simulated knockdown
screen (100 cells per knockdown, anchored Hill kinetics, LNA cells, droplet measurement) with its ground truth.

    python scripts/build_cellgemma_cases.py                      # all cases and variants, seed 1, into examples/cellgemma_cases/datasets
    python scripts/build_cellgemma_cases.py --cases gpnmb_thyroid --variants full --seed 2

Per network ``<case>_<variant>_seed<N>``: ``_edges.tsv`` (the truth, with tier, confidence, basis and database verdict), ``_X.tsv`` / ``_U.tsv`` (the inputs
of the algorithms: genes x perturbations), ``_lfc.tsv`` / ``_z.tsv`` (perturbed gene x measured gene), ``_readouts.tsv`` (what each knockdown
does to the readout genes, true and observed) and ``.h5ad`` (the cells; not tracked by git, rebuild with this script).
"""
from __future__ import annotations

import argparse
import warnings
from pathlib import Path

import numpy as np

from grn_sim.benchmarks import cellgemma_cases as cc
from grn_sim.evaluation import screen_benchmark as sb


def write_matrix(path: Path, M: np.ndarray, rows: list, cols: list) -> None:
    with open(path, "w") as fh:
        fh.write("gene\t" + "\t".join(cols) + "\n")
        for r, row in zip(rows, M):
            fh.write(r + "\t" + "\t".join(f"{v:.5g}" for v in row) + "\n")


def main() -> None:
    warnings.filterwarnings("ignore")
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cases", nargs="+", default=list(cc.CASES))
    ap.add_argument("--variants", nargs="+", default=list(cc.VARIANTS))
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--cells", type=int, default=100)
    ap.add_argument("--out", type=Path, default=Path("examples/cellgemma_cases/datasets"))
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    for case in a.cases:
        for variant in a.variants:
            tag = f"{case}_{variant}_seed{a.seed}"
            run, names, edges, diag = cc.run_case(case, variant, seed=a.seed, cells=a.cells)
            ace = sb.screen_inputs(run, "cells", a.seed)
            X, U = ace.to_xu()
            perturbed = [names[i] for i in ace.nodes]
            with open(a.out / f"{tag}_edges.tsv", "w") as fh:
                fh.write("regulator\ttarget\tsign\ttier\tconfidence\tbasis\tdatabase\tdb_families\n")
                for e in edges:
                    fh.write(f"{e.regulator}\t{e.target}\t{e.sign}\t{e.tier}\t{e.confidence}\t{e.basis}\t{e.database}\t{e.db_families}\n")
            write_matrix(a.out / f"{tag}_X.tsv", X, names, perturbed)
            write_matrix(a.out / f"{tag}_U.tsv", U, names, perturbed)
            write_matrix(a.out / f"{tag}_lfc.tsv", ace.lfc, perturbed, names)
            write_matrix(a.out / f"{tag}_z.tsv", ace.z, perturbed, names)
            s = run.screen
            k_of = {c[0]: k for k, c in enumerate(s.conditions) if len(c) == 1}
            with open(a.out / f"{tag}_readouts.tsv", "w") as fh:
                fh.write("knockdown\treadout\ttrue_total_effect\tobserved_lfc\tobserved_z\n")
                for r in cc.READOUTS[case]:
                    if r not in names:
                        continue
                    g = names.index(r)
                    for j, node in enumerate(ace.nodes):
                        fh.write(f"{names[node]}\t{r}\t{s.total_effects[g, k_of[int(node)]]:.4f}\t{ace.lfc[j, g]:.4f}\t{ace.z[j, g]:.3f}\n")
            run.adata.write_h5ad(a.out / f"{tag}.h5ad")
            print(f"{tag}: {len(names)} genes, {len(edges)} edges, {run.adata.n_obs} cells, kinetics converged={diag['converged']}, "
                  f"own-response median lfc {np.median(ace.own):.2f}", flush=True)


if __name__ == "__main__":
    main()
