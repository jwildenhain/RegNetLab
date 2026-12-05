# Test datasets around the CellGemma report's examples

The CellGemma report (Google DeepMind / UPenn, 2026) builds its application example around **CAR T-cell therapy against a tumour surface antigen**:
virtual genome-wide knockdown and 15,000-compound screens in GPNMB-low thyroid carcinoma lines (B-CPAP, IHH-4, TPC-1) nominate drugs that raise
surface GPNMB (lead: NVP-BHG712 / EPHA2; also marimastat, DMH-1), and GPNMB CAR T cells then kill more of the pretreated cells in some lines.

These files turn that example into networks IoRN can simulate and score. Two networks, each in a `supported` and an `extended` variant:

| network | genes / edges (`supported`, `extended`) | what it models | where the edges come from |
|---|---|---|---|
| `gpnmb_thyroid` | 31 / 58, 32 / 65 | what sets GPNMB mRNA and surface protein in the tumour cell: RTK-RAS-ERK-MITF, PI3K-AKT-mTOR-TFEB/TFE3, BMP-SMAD, sheddase | the report's text (tier T1), standard signalling (T2), OmniPath (DB) |
| `car_t_signaling` | 44 / 94, 47 / 116 | signalling inside a 4-1BB / CD3-zeta CAR T cell, from engagement through NFAT, NF-kB, AP-1, PI3K to effector and exhaustion genes | standard T-cell signalling (T2), OmniPath (DB); **the report does not model this side, it is an extension** |

## Read this before trusting an edge

- The edge tables (`src/grn_sim/data/cases/*_edges.tsv`) were curated by hand from the report and from general signalling biology, checked against OmniPath
  (`docs/results/cellgemma_cases_database_check_original.md`: no edge had the opposite sign there, 85% of the GPNMB textbook edges and 67% of the CAR T edges had a direct database edge, none of
  the seven applicable GPNMB hypothesis edges did) and then revised with it (2026-12-05, `scripts/revise_cases_from_omnipath.py --min-families 5`).
  The tables before the revision are in `src/grn_sim/data/cases/original/`. Treat the networks as a plausible, documented hypothesis, not as ground truth about thyroid cells or T cells.
- **The revision**: the eight hypothesis edges (tier T3: SMAD1/5, PPARA, EZH2, SOX2 and NR3C1 acting on GPNMB, MMP2 on surface GPNMB, JARID2 on EZH2) were dropped (`gpnmb_thyroid_dropped_edges.tsv`);
  signed database edges between the remaining genes with at least five independent resource families were added as tier `DB` (16 on GPNMB, 49 on CAR T); database edges with fewer families
  or no sign were not (`docs/results/cellgemma_cases_database_check.extra.tsv`). Families are counted by cutting resource names at the first `_` or `-`, a heuristic.
  Each edge carries its database verdict (`database`) and family count (`db_families`).
- **Variants**: `supported` = edges with a direct database edge (same sign, both signs, unsigned), tier `DB` edges, and the protein-level readout edges the database cannot judge;
  `extended` = `supported` plus the textbook edges the database does not cover (absent, only a two-step path, or opposite arrow). Database edges are protein-level or enzymatic
  and some are cross-talk (for example AKT1 -| BRAF), so a recovered `DB` edge tests the algorithm, not the biology.
- **Consequence for the report's lead**: EPHA2 has no direct database edge in the direction of the table, so it is not in `supported`; in `extended` its knockdown moves GPNMB by
  -0.14, +0.09 and +0.15 on three kinetic draws. The BMP-SMAD arm no longer reaches GPNMB (the SMAD -| GPNMB edges were hypotheses). Details in `docs/results/cellgemma_cases.md`.
- Tiers: `T1` stated in the report (its discussion of cited prior work); `T2` standard signalling biology; `DB` added from OmniPath. Tier `T3` (hypothesis) no longer occurs in the tables.
  Confidence is `high`, `medium` or `low`.
- Several edges are effective rather than transcriptional (phosphorylation, calcium, shedding). The simulator knows only expression-like species, so they stand for a functional influence.
- `GPNMB_surf` is a protein-level node (surface GPNMB), `CAR_CD3Z` and `CAR_41BB` are the CAR construct's two signalling domains (input nodes of the T-cell network).
- The report's own predictions are **not** used to decide the truth. Where established biology and a report prediction disagree,
  the table follows the biology: the report lists NF1 among the predicted B-CPAP knockdown hits, but NF1 loss activates RAS-ERK, which lowers MITF and GPNMB in this network.
- The kinetic parameters are generic (anchored Hill kinetics of the simulator), not fitted to any cell type. Results therefore say how hard such topologies are for the algorithms,
  not how the real cells behave.

## Files in `datasets/` (seed 1; rebuild with `python scripts/build_cellgemma_cases.py`)

`<case>_<variant>_seed1_` followed by:

- `edges.tsv` the truth: regulator, target, sign, tier, confidence, basis, database, db_families
- `X.tsv`, `U.tsv` the inputs of the inference algorithms (genes x perturbations; U carries each knocked-down gene's own response)
- `lfc.tsv`, `z.tsv` the estimated effect of each knockdown on every gene (perturbed gene x measured gene) and its calibrated z-score
- `readouts.tsv` what each knockdown does to the readout genes (GPNMB, GPNMB_surf; IL2, IFNG, GZMB, PDCD1, TOX): the true total effect and what the cells show
- `.h5ad` the simulated cells (not tracked by git)

Benchmark: `python scripts/benchmark_cellgemma_cases.py --seeds 3 --out docs/results/cellgemma_cases.json`, then `--render` for the table
(`docs/results/cellgemma_cases.md`; the results before the revision are kept in `docs/results/cellgemma_cases_original.md`).
