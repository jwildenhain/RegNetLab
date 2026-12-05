# The CellGemma report's CAR T example as IoRN test cases

Source: the CellGemma technical report (Google DeepMind / UPenn, 2026), Section 3 and the discussion. Its worked example asks which perturbations raise the
surface antigen GPNMB on GPNMB-low thyroid carcinoma cells (B-CPAP, IHH-4, TPC-1) so that GPNMB CAR T cells kill them. A virtual genome-wide knockdown screen and a
15,000-compound screen nominated EPHA2 / NVP-BHG712 first, then tesaglitazar (PPARA), TGX-221 (PIK3CB), marimastat (MMP2) and DMH-1 (BMP receptors). Three compounds raised
surface GPNMB (NVP-BHG712 in all three lines, marimastat and DMH-1 in B-CPAP only) and two did not (tesaglitazar, TGX-221).

IoRN simulates networks, not cell lines, so the example becomes two curated networks (`src/grn_sim/data/cases/*.tsv`; files and caveats in `examples/cellgemma_cases/README.md`).
They were written by hand, checked against OmniPath, and revised with it (next section). Variants:

- `supported`: only edges with a direct database edge (or added from the database), plus the protein-level readout edges the database cannot judge;
- `extended`: `supported` plus the textbook edges the database does not cover (absent, two-step path only, or opposite arrow).

| network | `supported` genes / edges | `extended` genes / edges | what it is |
|---|---|---|---|
| `gpnmb_thyroid` | 31 / 58 | 32 / 65 | RTK-RAS-ERK-MITF, PI3K-AKT-mTOR-TFEB/TFE3, BMP-SMAD and the sheddase ADAM10 acting on GPNMB mRNA and surface protein |
| `car_t_signaling` | 44 / 94 | 47 / 116 | CD3-zeta and 4-1BB signalling inside the CAR T cell through NFAT, NF-kB, AP-1 and PI3K to IL2, IFNG, GZMB and the exhaustion genes TOX and PDCD1; **not modelled in the report**, an extension from standard T-cell signalling |

**The kinetics are the simulator's generic anchored Hill kinetics, not fitted to any cell type.** The results say how the algorithms cope with these topologies, not what thyroid or T cells do.

## Database check and revision (OmniPath, 2026-12-05)

OmniPath (126,770 directed, mostly signed edges: SIGNOR, SignaLink, KEGG-MEDICUS, HPRD, PhosphoSite and others for signalling, CollecTRI/DoRothEA for TF targets) was downloaded
(two tables, 13.1 MB and 9.1 MB, in `data/downloads/omnipath/`, not tracked) and compared with the original tables (`cellgemma_cases_database_check_original.md`, `.tsv`; the original edge tables are in `src/grn_sim/data/cases/original/`).
Of the edges the check applies to, 40 of 47 GPNMB edges of tiers T1/T2 (85%) and 45 of 67 CAR T edges (67%) had a direct database edge (same sign, both signs, or no sign recorded), against 10-12% for gene pairs of the same sets; **none had the opposite sign**;
none of the seven checkable hypothesis (T3) edges had a direct edge. Weak spots: ERK -> MITF is listed with both signs (16 and 10 resources), TFEB -> GPNMB is not in the database (TFE3 -> GPNMB and MITF -> GPNMB are),
ADAM10 -> GPNMB has one resource and no sign, EPHA2 -> AKT1 exists only the other way round.

The revision (`scripts/revise_cases_from_omnipath.py --min-families 5`, idempotent):

1. **Dropped the eight T3 hypothesis edges** (SMAD1/5 -| GPNMB, PPARA -| GPNMB, JARID2 -> EZH2 -| GPNMB, SOX2 -| GPNMB, NR3C1 -| GPNMB, MMP2 -| GPNMB_surf) into `gpnmb_thyroid_dropped_edges.tsv`; the genes PPARA, JARID2, EZH2, SOX2, NR3C1 and MMP2 leave the network with them.
2. **Added the missing database edges** between the remaining genes that are signed, not the reverse of a table edge, and reported by at least five independent resource families (tier `DB`): 16 for GPNMB, 49 for CAR T. Resource
   families are counted by cutting resource names at the first `_` or `-` (`HPRD_MIMP` and `HPRD` count once), a heuristic. Database edges between the network genes that were not added (unsigned, below five families, or running against a table edge; 16 for GPNMB, 66 for CAR T, mostly two to four resources) are in `cellgemma_cases_database_check.extra.tsv`; TP53 -> GPNMB (17 resources) was not added because TP53 is not a node.
3. **Kept the other unsupported textbook edges in the `extended` variant only** (absent: TFEB -> GPNMB, the TOX/NR4A1 exhaustion edges, the CAR 4-1BB edges; two-step only; opposite arrow): the database not covering an edge is not evidence against it.

Each edge now carries its database verdict and family count. DB-tier edges are supported by construction, so recovering them tests the algorithm, not the biology.

## Setup

Per network and seed (1-3; the seed changes kinetics and noise, not the topology): a knockdown screen of every gene, 100 cells per knockdown, LNA cells, droplet measurement,
calibrated ACE estimate; all 25 registered algorithms on the same (X, U); scores oriented to S[regulator, target] as on any ACE screen. AUPR is over all gene pairs against the direct edges
(base rate = share of true pairs). "Recall T1/T2/DB" is the share of each evidence tier among the top-K scored pairs (K = number of true edges). "Into X" is the AUPR for the direct
regulators of one readout gene (few positives, so coarse). The "random network" column is the same algorithm on a random modular network of the same size. `TOX` is not in the `supported` CAR T network (all its edges are absent from the database).

## What stands out (revised networks; the original tables' results are in `cellgemma_cases_original.md`)

1. **Same leaders, lower scores.** `ridge_cv` and `s2g` are in the top three on all four networks, joined by `score_vote` and `inspre` on the GPNMB networks and by `cellbox` and `llc_mean` (third and fourth) on CAR T.
   AUPR before -> after the revision (original `core` -> `supported`, `full` -> `extended`): `ridge_cv` 0.84 -> 0.75 and 0.83 -> 0.74 on GPNMB, 0.91 -> 0.79 and 0.81 -> 0.65 on CAR T; `s2g` 0.81 -> 0.73 and 0.76 -> 0.77 on GPNMB, 0.84 -> 0.72 and 0.80 -> 0.61 on CAR T;
   `inspre` 0.83 -> 0.67 and 0.73 -> 0.76 on GPNMB. The median algorithm changed by -0.09 (supported) and -0.03 (extended) on GPNMB and by -0.17 and -0.19 on CAR T. The order of the algorithms hardly changed
   (rank correlation with the original results 0.96 and 0.96 on GPNMB, 0.89 and 0.88 on CAR T). The networks are denser: GPNMB 49 / 57 -> 58 / 65 edges (base rate 4.9% / 4.1% -> 6.2% / 6.6%), CAR T 66 / 67 -> 94 / 116 edges on 44-47 genes (3.2% / 3.1% -> 5.0% / 5.4%).
   The database edges add reciprocal pairs on CAR T (IL2 / IL2RA, FOS / JUN, TRAF1 / TRAF2, LCK / MAPK1; the original had one pair, NFKBIA / RELA) and one on GPNMB (BRAF / MAPK1).
2. **Some methods suffer more on CAR T** (`supported` / `extended`, before -> after): `inspre` 0.77 -> 0.44 / 0.83 -> 0.45, `sfinn` 0.82 -> 0.42 / 0.79 -> 0.43, `nir` 0.70 -> 0.36 / 0.70 -> 0.37,
   `mean_difference` 0.65 -> 0.28 / 0.73 -> 0.33, `notears` 0.65 -> 0.41 / 0.75 -> 0.37, `atlasshift` 0.66 -> 0.26 / 0.68 -> 0.32.
3. **Compared with a random network of the same size** (the "random network" column, mean ± sd over three seeds) the picture is mixed. GPNMB: `ridge_cv` 0.75 against 0.64 ± 0.25 (supported) and 0.74 against 0.52 ± 0.22 (extended), within about one sd;
   `inspre` 0.67 against 0.38 ± 0.16 and 0.76 against 0.66 ± 0.09. CAR T `supported`: `ridge_cv` 0.79 against 0.63 ± 0.05. CAR T `extended`: below the random network (`ridge_cv` 0.65 against 0.81 ± 0.05, `inspre` 0.45 against 0.68 ± 0.04).
   Three seeds only; whether reciprocal pairs and dense kinase cross-talk are the cause was not tested.
4. **The report's lead gene is not recoverable from the supported network.** EPHA2 has no direct database edge in the direction of the table (EPHA2 -> KRAS only through GRB2; EPHA2 -> AKT1 exists only as AKT1 -> EPHA2), so `supported` has no EPHA2 edge to GPNMB.
   In `extended`, an EPHA2 knockdown moves GPNMB mRNA by -0.14, +0.09 and +0.15 on the three kinetic draws (true total effect; the simulator's effect threshold is 0.1) and the surface protein by at most 0.04.
   Removing the database's AKT1 -| BRAF cross-talk gives +0.05, +0.13, +0.16, which is the edge that can flip the sign in draw 1; removing all database-added edges gives +0.02, +0.10, +0.11.
   The strong effects come from genes near the antigen. `extended`, mean over three draws, GPNMB mRNA: MTOR +0.62 (0.57 / 0.58 / 0.70), MAPK1 +0.44, EGFR +0.28, RAF1 +0.22, BRAF +0.20; decreases DUSP6 -0.86, MITF -0.48, ETV4 -0.46.
   Surface GPNMB: ADAM10 +1.37 (0.98 / 0.61 / 2.52). `supported`: MTOR +0.33 (0.10 / 0.78 / 0.12, the third draw is a large outlier), AKT1 +0.17, MAPK3 +0.09, MAPK1 +0.08; ADAM10 on the surface protein +2.09 (1.08 / 3.82 / 1.37).
5. **The BMP-SMAD arm no longer reaches GPNMB.** With the SMAD -| GPNMB hypotheses dropped, BMPR1A, SMAD1 and SMAD5 have exactly zero effect on both readouts in both variants, so the report's DMH-1 observation (B-CPAP only) is not represented.
   PPARA and MMP2 left the network with their hypothesis edges. PIK3CB moves GPNMB mRNA by +0.01 / +0.09 / +0.02 (`supported`) and -0.07 / +0.04 / +0.14 (`extended`), no consistent direction.
6. All 25 algorithms ran on every network (no failures).

Not done: scoring how well an inferred network ranks the knockdowns that raise GPNMB (the report's actual task); predicting these screens with CellGemma itself (the released model has per-dataset decoders, including Jurkat
for a T-cell line and TISCH for tumour microenvironment cohorts, but I did not reproduce the report's thyroid setup, and the GPU is busy with the pathway pilot); any threshold other than five resource families for the added edges.

## Reproduce

```
python scripts/build_cellgemma_cases.py                                    # datasets into examples/cellgemma_cases/datasets
python scripts/benchmark_cellgemma_cases.py --seeds 3 --out docs/results/cellgemma_cases.json
python scripts/benchmark_cellgemma_cases.py --render docs/results/cellgemma_cases.json   # the tables below
python scripts/check_cases_against_omnipath.py --signaling ... --tf-target ...           # database check of the current tables
```

## Tables (mean ± sd over 3 seeds, sorted by AUPR)

### gpnmb_thyroid / supported: 31 genes, 58 edges, 3 seeds

| algorithm | AUPR | base rate | lift | precision at K | recall T1 | recall T2 | recall DB | random network of same size (AUPR) | into GPNMB | into GPNMB_surf |
|---|---|---|---|---|---|---|---|---|---|---|
| `ridge_cv` | 0.75 ± 0.04 | 0.062 | 12.0x | 0.72 ± 0.04 | 0.73 ± 0.09 | 0.71 ± 0.05 | 0.73 ± 0.11 | 0.64 ± 0.25 | 1.00 ± 0.00 | 1.00 ± 0.00 |
| `s2g` | 0.73 ± 0.06 | 0.062 | 11.7x | 0.73 ± 0.02 | 0.73 ± 0.19 | 0.75 ± 0.06 | 0.69 ± 0.09 | 0.58 ± 0.26 | 0.82 ± 0.26 | 1.00 ± 0.00 |
| `score_vote` | 0.68 ± 0.02 | 0.062 | 10.9x | 0.68 ± 0.01 | 0.73 ± 0.19 | 0.72 ± 0.05 | 0.56 ± 0.05 | 0.45 ± 0.14 | 0.85 ± 0.21 | 1.00 ± 0.00 |
| `inspre` | 0.67 ± 0.03 | 0.062 | 10.8x | 0.66 ± 0.03 | 0.87 ± 0.09 | 0.65 ± 0.04 | 0.62 ± 0.00 | 0.38 ± 0.16 | 1.00 ± 0.00 | 0.85 ± 0.21 |
| `nir` | 0.61 ± 0.02 | 0.062 | 9.8x | 0.61 ± 0.04 | 0.87 ± 0.09 | 0.65 ± 0.07 | 0.46 ± 0.03 | 0.36 ± 0.10 | 1.00 ± 0.00 | 0.86 ± 0.20 |
| `sfinn` | 0.61 ± 0.01 | 0.062 | 9.7x | 0.59 ± 0.02 | 0.87 ± 0.09 | 0.55 ± 0.03 | 0.60 ± 0.03 | 0.35 ± 0.22 | 0.86 ± 0.20 | 1.00 ± 0.00 |
| `llc_mean` | 0.60 ± 0.05 | 0.062 | 9.5x | 0.56 ± 0.03 | 0.87 ± 0.09 | 0.54 ± 0.04 | 0.50 ± 0.05 | 0.69 ± 0.11 | 0.94 ± 0.08 | 0.80 ± 0.18 |
| `cellbox` | 0.57 ± 0.03 | 0.062 | 9.2x | 0.56 ± 0.02 | 0.67 ± 0.09 | 0.54 ± 0.04 | 0.58 ± 0.06 | 0.55 ± 0.17 | 0.94 ± 0.08 | 0.72 ± 0.20 |
| `genie3` | 0.51 ± 0.04 | 0.062 | 8.2x | 0.53 ± 0.04 | 0.73 ± 0.09 | 0.56 ± 0.06 | 0.42 ± 0.13 | 0.35 ± 0.12 | 0.79 ± 0.06 | 1.00 ± 0.00 |
| `mean_difference` | 0.50 ± 0.01 | 0.062 | 8.0x | 0.56 ± 0.02 | 0.87 ± 0.09 | 0.50 ± 0.03 | 0.60 ± 0.08 | 0.27 ± 0.11 | 0.77 ± 0.33 | 0.85 ± 0.21 |
| `causalgrn` | 0.49 ± 0.03 | 0.062 | 7.8x | 0.51 ± 0.01 | 0.93 ± 0.09 | 0.49 ± 0.02 | 0.42 ± 0.08 | 0.37 ± 0.16 | 0.82 ± 0.13 | 1.00 ± 0.00 |
| `vote` | 0.48 ± 0.04 | 0.062 | 7.7x | 0.45 ± 0.02 | 0.60 ± 0.00 | 0.47 ± 0.05 | 0.35 ± 0.08 | 0.31 ± 0.10 | 0.85 ± 0.21 | 0.86 ± 0.20 |
| `g2s` | 0.48 ± 0.03 | 0.062 | 7.7x | 0.45 ± 0.02 | 0.60 ± 0.00 | 0.47 ± 0.05 | 0.38 ± 0.05 | 0.31 ± 0.07 | 0.85 ± 0.21 | 0.86 ± 0.20 |
| `atlasshift` | 0.48 ± 0.04 | 0.062 | 7.6x | 0.49 ± 0.04 | 0.80 ± 0.00 | 0.46 ± 0.04 | 0.48 ± 0.03 | 0.23 ± 0.12 | 0.77 ± 0.32 | 0.80 ± 0.18 |
| `notears` | 0.47 ± 0.11 | 0.062 | 7.5x | 0.53 ± 0.05 | 0.93 ± 0.09 | 0.52 ± 0.08 | 0.44 ± 0.14 | 0.36 ± 0.15 | 0.71 ± 0.20 | 1.00 ± 0.00 |
| `deeprig` | 0.44 ± 0.03 | 0.062 | 7.1x | 0.47 ± 0.04 | 0.80 ± 0.00 | 0.44 ± 0.05 | 0.44 ± 0.05 | 0.36 ± 0.21 | 0.81 ± 0.17 | 0.76 ± 0.17 |
| `fast` | 0.34 ± 0.03 | 0.062 | 5.5x | 0.40 ± 0.02 | 0.27 ± 0.09 | 0.45 ± 0.03 | 0.33 ± 0.03 | 0.47 ± 0.09 | 0.55 ± 0.25 | 0.50 ± 0.12 |
| `grnboost` | 0.32 ± 0.05 | 0.062 | 5.1x | 0.39 ± 0.02 | 0.53 ± 0.09 | 0.47 ± 0.03 | 0.17 ± 0.03 | 0.30 ± 0.03 | 0.73 ± 0.22 | 0.90 ± 0.14 |
| `netdeconv` | 0.28 ± 0.06 | 0.062 | 4.6x | 0.26 ± 0.08 | 0.60 ± 0.00 | 0.21 ± 0.07 | 0.29 ± 0.13 | 0.20 ± 0.07 | 0.13 ± 0.07 | 0.81 ± 0.14 |
| `pearson` | 0.27 ± 0.04 | 0.062 | 4.4x | 0.35 ± 0.05 | 0.73 ± 0.09 | 0.32 ± 0.06 | 0.31 ± 0.05 | 0.24 ± 0.08 | 0.50 ± 0.10 | 1.00 ± 0.00 |
| `arachne` | 0.21 ± 0.04 | 0.062 | 3.4x | 0.30 ± 0.04 | 0.73 ± 0.25 | 0.28 ± 0.06 | 0.23 ± 0.03 | 0.22 ± 0.05 | 0.56 ± 0.02 | 0.86 ± 0.20 |
| `dmdgrn` | 0.16 ± 0.05 | 0.062 | 2.5x | 0.17 ± 0.05 | 0.20 ± 0.00 | 0.17 ± 0.05 | 0.15 ± 0.08 | 0.17 ± 0.02 | 0.11 ± 0.02 | 0.60 ± 0.07 |
| `gene_features` | 0.13 ± 0.01 | 0.062 | 2.1x | 0.15 ± 0.02 | 0.40 ± 0.00 | 0.01 ± 0.01 | 0.40 ± 0.08 | 0.12 ± 0.04 | 0.06 ± 0.01 | 0.15 ± 0.05 |
| `cpa_lite` | 0.10 ± 0.02 | 0.062 | 1.6x | 0.11 ± 0.02 | 0.20 ± 0.16 | 0.09 ± 0.01 | 0.15 ± 0.08 | 0.10 ± 0.02 | 0.25 ± 0.08 | 0.22 ± 0.22 |
| `by_chance` | 0.07 ± 0.00 | 0.062 | 1.1x | 0.03 ± 0.00 | 0.00 ± 0.00 | 0.00 ± 0.00 | 0.12 ± 0.00 | 0.08 ± 0.01 | 0.09 ± 0.00 | 0.07 ± 0.00 |

### gpnmb_thyroid / extended: 32 genes, 65 edges, 3 seeds

| algorithm | AUPR | base rate | lift | precision at K | recall T1 | recall T2 | recall DB | random network of same size (AUPR) | into GPNMB | into GPNMB_surf |
|---|---|---|---|---|---|---|---|---|---|---|
| `s2g` | 0.77 ± 0.04 | 0.066 | 11.7x | 0.76 ± 0.03 | 0.87 ± 0.19 | 0.80 ± 0.02 | 0.65 ± 0.03 | 0.60 ± 0.16 | 0.94 ± 0.09 | 1.00 ± 0.00 |
| `inspre` | 0.76 ± 0.09 | 0.066 | 11.7x | 0.78 ± 0.07 | 1.00 ± 0.00 | 0.79 ± 0.05 | 0.69 ± 0.14 | 0.66 ± 0.08 | 1.00 ± 0.00 | 1.00 ± 0.00 |
| `ridge_cv` | 0.74 ± 0.08 | 0.066 | 11.2x | 0.72 ± 0.09 | 0.87 ± 0.19 | 0.72 ± 0.09 | 0.67 ± 0.06 | 0.52 ± 0.22 | 0.86 ± 0.19 | 1.00 ± 0.00 |
| `score_vote` | 0.71 ± 0.03 | 0.066 | 10.9x | 0.70 ± 0.03 | 0.87 ± 0.09 | 0.71 ± 0.03 | 0.62 ± 0.05 | 0.54 ± 0.06 | 1.00 ± 0.00 | 1.00 ± 0.00 |
| `cellbox` | 0.70 ± 0.06 | 0.066 | 10.6x | 0.69 ± 0.03 | 0.87 ± 0.19 | 0.70 ± 0.03 | 0.60 ± 0.08 | 0.64 ± 0.04 | 0.94 ± 0.09 | 1.00 ± 0.00 |
| `llc_mean` | 0.66 ± 0.09 | 0.066 | 10.1x | 0.67 ± 0.06 | 0.93 ± 0.09 | 0.66 ± 0.04 | 0.60 ± 0.11 | 0.61 ± 0.04 | 1.00 ± 0.00 | 1.00 ± 0.00 |
| `nir` | 0.64 ± 0.02 | 0.066 | 9.8x | 0.63 ± 0.01 | 0.80 ± 0.16 | 0.68 ± 0.03 | 0.44 ± 0.05 | 0.53 ± 0.06 | 0.72 ± 0.00 | 1.00 ± 0.00 |
| `sfinn` | 0.56 ± 0.10 | 0.066 | 8.5x | 0.59 ± 0.08 | 0.80 ± 0.16 | 0.59 ± 0.09 | 0.54 ± 0.06 | 0.55 ± 0.13 | 0.65 ± 0.25 | 1.00 ± 0.00 |
| `vote` | 0.53 ± 0.03 | 0.066 | 8.0x | 0.47 ± 0.02 | 0.80 ± 0.00 | 0.43 ± 0.03 | 0.46 ± 0.03 | 0.41 ± 0.03 | 1.00 ± 0.00 | 1.00 ± 0.00 |
| `g2s` | 0.52 ± 0.03 | 0.066 | 7.9x | 0.47 ± 0.02 | 0.80 ± 0.00 | 0.43 ± 0.03 | 0.46 ± 0.03 | 0.40 ± 0.03 | 1.00 ± 0.00 | 1.00 ± 0.00 |
| `notears` | 0.52 ± 0.05 | 0.066 | 7.9x | 0.55 ± 0.03 | 0.93 ± 0.09 | 0.57 ± 0.02 | 0.40 ± 0.08 | 0.62 ± 0.05 | 0.96 ± 0.06 | 1.00 ± 0.00 |
| `mean_difference` | 0.48 ± 0.08 | 0.066 | 7.4x | 0.54 ± 0.06 | 0.87 ± 0.19 | 0.54 ± 0.05 | 0.44 ± 0.05 | 0.54 ± 0.04 | 0.49 ± 0.27 | 1.00 ± 0.00 |
| `atlasshift` | 0.48 ± 0.08 | 0.066 | 7.3x | 0.51 ± 0.08 | 0.87 ± 0.19 | 0.49 ± 0.09 | 0.44 ± 0.05 | 0.46 ± 0.12 | 0.51 ± 0.28 | 1.00 ± 0.00 |
| `causalgrn` | 0.45 ± 0.05 | 0.066 | 6.9x | 0.48 ± 0.05 | 0.93 ± 0.09 | 0.46 ± 0.08 | 0.38 ± 0.05 | 0.53 ± 0.04 | 0.84 ± 0.14 | 1.00 ± 0.00 |
| `fast` | 0.45 ± 0.10 | 0.066 | 6.8x | 0.49 ± 0.04 | 0.40 ± 0.00 | 0.55 ± 0.05 | 0.33 ± 0.06 | 0.39 ± 0.06 | 0.73 ± 0.38 | 0.58 ± 0.00 |
| `deeprig` | 0.42 ± 0.06 | 0.066 | 6.4x | 0.48 ± 0.04 | 1.00 ± 0.00 | 0.43 ± 0.07 | 0.46 ± 0.08 | 0.53 ± 0.07 | 0.58 ± 0.30 | 1.00 ± 0.00 |
| `genie3` | 0.41 ± 0.02 | 0.066 | 6.2x | 0.43 ± 0.03 | 0.73 ± 0.19 | 0.43 ± 0.02 | 0.31 ± 0.14 | 0.53 ± 0.06 | 0.69 ± 0.06 | 1.00 ± 0.00 |
| `grnboost` | 0.30 ± 0.01 | 0.066 | 4.6x | 0.38 ± 0.02 | 0.47 ± 0.19 | 0.45 ± 0.02 | 0.17 ± 0.06 | 0.30 ± 0.04 | 0.70 ± 0.04 | 0.89 ± 0.08 |
| `pearson` | 0.25 ± 0.02 | 0.066 | 3.8x | 0.28 ± 0.03 | 0.73 ± 0.25 | 0.23 ± 0.03 | 0.29 ± 0.06 | 0.40 ± 0.11 | 0.82 ± 0.12 | 1.00 ± 0.00 |
| `netdeconv` | 0.24 ± 0.01 | 0.066 | 3.7x | 0.24 ± 0.01 | 0.67 ± 0.09 | 0.19 ± 0.01 | 0.23 ± 0.03 | 0.34 ± 0.04 | 0.34 ± 0.04 | 0.94 ± 0.08 |
| `arachne` | 0.21 ± 0.04 | 0.066 | 3.2x | 0.31 ± 0.06 | 0.67 ± 0.34 | 0.28 ± 0.06 | 0.29 ± 0.03 | 0.30 ± 0.10 | 0.76 ± 0.25 | 0.69 ± 0.44 |
| `dmdgrn` | 0.17 ± 0.04 | 0.066 | 2.5x | 0.21 ± 0.03 | 0.20 ± 0.00 | 0.26 ± 0.03 | 0.08 ± 0.03 | 0.22 ± 0.04 | 0.24 ± 0.06 | 0.36 ± 0.34 |
| `gene_features` | 0.13 ± 0.01 | 0.066 | 1.9x | 0.12 ± 0.00 | 0.40 ± 0.00 | 0.07 ± 0.00 | 0.19 ± 0.00 | 0.14 ± 0.02 | 0.08 ± 0.01 | 0.07 ± 0.01 |
| `by_chance` | 0.09 ± 0.00 | 0.066 | 1.4x | 0.08 ± 0.00 | 0.20 ± 0.00 | 0.05 ± 0.00 | 0.12 ± 0.00 | 0.09 ± 0.03 | 0.24 ± 0.00 | 0.06 ± 0.00 |
| `cpa_lite` | 0.09 ± 0.01 | 0.066 | 1.3x | 0.09 ± 0.03 | 0.20 ± 0.16 | 0.06 ± 0.01 | 0.12 ± 0.05 | 0.17 ± 0.07 | 0.48 ± 0.25 | 0.14 ± 0.01 |

### car_t_signaling / supported: 44 genes, 94 edges, 3 seeds

| algorithm | AUPR | base rate | lift | precision at K | recall T2 | recall DB | random network of same size (AUPR) | into IL2 | into IFNG | into GZMB | into PDCD1 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `ridge_cv` | 0.79 ± 0.01 | 0.050 | 15.9x | 0.80 ± 0.02 | 0.81 ± 0.02 | 0.79 ± 0.02 | 0.63 ± 0.04 | 0.69 ± 0.14 | 0.98 ± 0.01 | 0.83 ± 0.24 | 1.00 ± 0.00 |
| `s2g` | 0.72 ± 0.05 | 0.050 | 14.5x | 0.76 ± 0.02 | 0.76 ± 0.05 | 0.76 ± 0.02 | 0.64 ± 0.03 | 0.59 ± 0.02 | 0.95 ± 0.04 | 0.68 ± 0.45 | 1.00 ± 0.00 |
| `cellbox` | 0.58 ± 0.04 | 0.050 | 11.6x | 0.63 ± 0.02 | 0.65 ± 0.03 | 0.61 ± 0.05 | 0.60 ± 0.02 | 0.61 ± 0.08 | 0.50 ± 0.31 | 0.50 ± 0.35 | 0.83 ± 0.24 |
| `llc_mean` | 0.55 ± 0.03 | 0.050 | 11.2x | 0.62 ± 0.02 | 0.67 ± 0.03 | 0.56 ± 0.03 | 0.62 ± 0.04 | 0.53 ± 0.09 | 0.40 ± 0.24 | 0.57 ± 0.33 | 1.00 ± 0.00 |
| `score_vote` | 0.52 ± 0.03 | 0.050 | 10.4x | 0.55 ± 0.02 | 0.61 ± 0.01 | 0.50 ± 0.04 | 0.41 ± 0.05 | 0.54 ± 0.08 | 0.90 ± 0.07 | 0.07 ± 0.00 | 0.42 ± 0.41 |
| `inspre` | 0.44 ± 0.11 | 0.050 | 8.8x | 0.52 ± 0.09 | 0.58 ± 0.08 | 0.47 ± 0.10 | 0.58 ± 0.08 | 0.32 ± 0.04 | 0.48 ± 0.14 | 0.37 ± 0.45 | 0.44 ± 0.40 |
| `sfinn` | 0.42 ± 0.09 | 0.050 | 8.4x | 0.52 ± 0.09 | 0.57 ± 0.09 | 0.47 ± 0.10 | 0.46 ± 0.11 | 0.44 ± 0.07 | 0.77 ± 0.12 | 0.39 ± 0.43 | 0.53 ± 0.37 |
| `notears` | 0.41 ± 0.08 | 0.050 | 8.2x | 0.47 ± 0.07 | 0.56 ± 0.10 | 0.39 ± 0.05 | 0.49 ± 0.01 | 0.37 ± 0.12 | 0.43 ± 0.23 | 0.37 ± 0.44 | 0.70 ± 0.43 |
| `fast` | 0.40 ± 0.01 | 0.050 | 8.0x | 0.46 ± 0.02 | 0.47 ± 0.02 | 0.46 ± 0.02 | 0.42 ± 0.02 | 0.41 ± 0.15 | 0.47 ± 0.12 | 0.61 ± 0.28 | 0.61 ± 0.28 |
| `genie3` | 0.39 ± 0.03 | 0.050 | 7.8x | 0.42 ± 0.03 | 0.52 ± 0.06 | 0.33 ± 0.03 | 0.47 ± 0.03 | 0.43 ± 0.04 | 0.52 ± 0.20 | 0.56 ± 0.31 | 0.83 ± 0.24 |
| `deeprig` | 0.36 ± 0.03 | 0.050 | 7.2x | 0.47 ± 0.02 | 0.47 ± 0.01 | 0.47 ± 0.03 | 0.38 ± 0.05 | 0.41 ± 0.09 | 0.50 ± 0.20 | 0.56 ± 0.34 | 0.38 ± 0.44 |
| `nir` | 0.36 ± 0.06 | 0.050 | 7.2x | 0.50 ± 0.05 | 0.52 ± 0.09 | 0.49 ± 0.06 | 0.48 ± 0.09 | 0.25 ± 0.04 | 0.23 ± 0.06 | 0.37 ± 0.44 | 0.53 ± 0.37 |
| `causalgrn` | 0.35 ± 0.03 | 0.050 | 7.0x | 0.43 ± 0.07 | 0.47 ± 0.06 | 0.38 ± 0.08 | 0.47 ± 0.08 | 0.42 ± 0.06 | 0.34 ± 0.03 | 0.42 ± 0.41 | 0.78 ± 0.31 |
| `vote` | 0.33 ± 0.08 | 0.050 | 6.6x | 0.35 ± 0.07 | 0.33 ± 0.11 | 0.38 ± 0.05 | 0.28 ± 0.04 | 0.37 ± 0.19 | 0.47 ± 0.25 | 0.07 ± 0.00 | 0.42 ± 0.41 |
| `g2s` | 0.30 ± 0.09 | 0.050 | 6.0x | 0.35 ± 0.08 | 0.32 ± 0.12 | 0.38 ± 0.05 | 0.27 ± 0.04 | 0.36 ± 0.19 | 0.44 ± 0.21 | 0.07 ± 0.00 | 0.42 ± 0.41 |
| `mean_difference` | 0.28 ± 0.08 | 0.050 | 5.7x | 0.35 ± 0.09 | 0.42 ± 0.11 | 0.29 ± 0.07 | 0.41 ± 0.08 | 0.42 ± 0.07 | 0.85 ± 0.08 | 0.37 ± 0.45 | 0.39 ± 0.44 |
| `atlasshift` | 0.26 ± 0.08 | 0.050 | 5.2x | 0.30 ± 0.10 | 0.34 ± 0.12 | 0.27 ± 0.09 | 0.37 ± 0.08 | 0.42 ± 0.06 | 0.82 ± 0.09 | 0.37 ± 0.44 | 0.36 ± 0.45 |
| `grnboost` | 0.23 ± 0.00 | 0.050 | 4.7x | 0.31 ± 0.02 | 0.39 ± 0.03 | 0.23 ± 0.05 | 0.28 ± 0.02 | 0.40 ± 0.06 | 0.20 ± 0.04 | 0.13 ± 0.09 | 0.61 ± 0.28 |
| `pearson` | 0.16 ± 0.01 | 0.050 | 3.2x | 0.20 ± 0.03 | 0.21 ± 0.06 | 0.20 ± 0.01 | 0.29 ± 0.03 | 0.35 ± 0.14 | 0.13 ± 0.03 | 0.37 ± 0.44 | 0.41 ± 0.42 |
| `netdeconv` | 0.15 ± 0.01 | 0.050 | 3.1x | 0.18 ± 0.01 | 0.19 ± 0.01 | 0.17 ± 0.03 | 0.29 ± 0.01 | 0.39 ± 0.14 | 0.10 ± 0.01 | 0.35 ± 0.22 | 0.48 ± 0.38 |
| `arachne` | 0.14 ± 0.01 | 0.050 | 2.9x | 0.22 ± 0.03 | 0.21 ± 0.04 | 0.24 ± 0.02 | 0.22 ± 0.03 | 0.34 ± 0.10 | 0.13 ± 0.01 | 0.07 ± 0.00 | 0.41 ± 0.42 |
| `gene_features` | 0.13 ± 0.01 | 0.050 | 2.6x | 0.14 ± 0.02 | 0.13 ± 0.03 | 0.14 ± 0.02 | 0.10 ± 0.01 | 0.36 ± 0.07 | 0.50 ± 0.12 | 0.53 ± 0.34 | 0.08 ± 0.02 |
| `dmdgrn` | 0.11 ± 0.02 | 0.050 | 2.2x | 0.13 ± 0.05 | 0.13 ± 0.01 | 0.14 ± 0.09 | 0.14 ± 0.01 | 0.39 ± 0.07 | 0.30 ± 0.14 | 0.36 ± 0.45 | 0.04 ± 0.01 |
| `cpa_lite` | 0.07 ± 0.01 | 0.050 | 1.3x | 0.10 ± 0.01 | 0.10 ± 0.02 | 0.10 ± 0.03 | 0.09 ± 0.01 | 0.28 ± 0.04 | 0.18 ± 0.05 | 0.07 ± 0.05 | 0.09 ± 0.06 |
| `by_chance` | 0.06 ± 0.00 | 0.050 | 1.3x | 0.03 ± 0.00 | 0.04 ± 0.00 | 0.02 ± 0.00 | 0.06 ± 0.01 | 0.14 ± 0.00 | 0.18 ± 0.00 | 0.07 ± 0.00 | 0.08 ± 0.00 |

### car_t_signaling / extended: 47 genes, 116 edges, 3 seeds

| algorithm | AUPR | base rate | lift | precision at K | recall T2 | recall DB | random network of same size (AUPR) | into IL2 | into IFNG | into GZMB | into PDCD1 | into TOX |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `ridge_cv` | 0.65 ± 0.12 | 0.054 | 12.1x | 0.68 ± 0.10 | 0.70 ± 0.11 | 0.65 ± 0.12 | 0.81 ± 0.05 | 0.48 ± 0.08 | 0.56 ± 0.23 | 0.90 ± 0.09 | 1.00 ± 0.00 | 0.92 ± 0.12 |
| `s2g` | 0.61 ± 0.18 | 0.054 | 11.3x | 0.68 ± 0.13 | 0.69 ± 0.13 | 0.65 ± 0.14 | 0.70 ± 0.07 | 0.57 ± 0.08 | 0.60 ± 0.16 | 0.78 ± 0.00 | 0.94 ± 0.08 | 0.84 ± 0.22 |
| `cellbox` | 0.56 ± 0.06 | 0.054 | 10.4x | 0.61 ± 0.06 | 0.65 ± 0.09 | 0.56 ± 0.02 | 0.69 ± 0.04 | 0.58 ± 0.05 | 0.64 ± 0.16 | 0.87 ± 0.09 | 0.86 ± 0.10 | 0.68 ± 0.35 |
| `llc_mean` | 0.55 ± 0.03 | 0.054 | 10.2x | 0.59 ± 0.03 | 0.62 ± 0.04 | 0.54 ± 0.06 | 0.67 ± 0.02 | 0.60 ± 0.07 | 0.54 ± 0.17 | 0.78 ± 0.06 | 0.83 ± 0.12 | 0.71 ± 0.30 |
| `score_vote` | 0.47 ± 0.13 | 0.054 | 8.7x | 0.50 ± 0.06 | 0.55 ± 0.06 | 0.44 ± 0.07 | 0.43 ± 0.04 | 0.52 ± 0.07 | 0.26 ± 0.10 | 0.56 ± 0.00 | 0.52 ± 0.00 | 0.23 ± 0.24 |
| `inspre` | 0.45 ± 0.15 | 0.054 | 8.4x | 0.53 ± 0.12 | 0.59 ± 0.11 | 0.45 ± 0.15 | 0.68 ± 0.04 | 0.42 ± 0.10 | 0.38 ± 0.09 | 0.59 ± 0.28 | 0.78 ± 0.21 | 0.63 ± 0.42 |
| `sfinn` | 0.43 ± 0.14 | 0.054 | 8.0x | 0.48 ± 0.13 | 0.52 ± 0.16 | 0.41 ± 0.09 | 0.59 ± 0.13 | 0.56 ± 0.12 | 0.44 ± 0.11 | 0.79 ± 0.10 | 0.78 ± 0.31 | 0.70 ± 0.42 |
| `genie3` | 0.42 ± 0.07 | 0.054 | 7.8x | 0.45 ± 0.06 | 0.50 ± 0.07 | 0.39 ± 0.04 | 0.44 ± 0.04 | 0.44 ± 0.14 | 0.39 ± 0.00 | 0.74 ± 0.20 | 0.77 ± 0.33 | 0.57 ± 0.37 |
| `fast` | 0.39 ± 0.05 | 0.054 | 7.3x | 0.52 ± 0.04 | 0.50 ± 0.06 | 0.54 ± 0.05 | 0.53 ± 0.03 | 0.34 ± 0.09 | 0.24 ± 0.04 | 0.57 ± 0.30 | 0.52 ± 0.26 | 0.62 ± 0.30 |
| `causalgrn` | 0.39 ± 0.07 | 0.054 | 7.3x | 0.47 ± 0.08 | 0.54 ± 0.11 | 0.38 ± 0.05 | 0.54 ± 0.07 | 0.54 ± 0.09 | 0.39 ± 0.01 | 0.73 ± 0.08 | 0.78 ± 0.21 | 0.73 ± 0.38 |
| `notears` | 0.37 ± 0.07 | 0.054 | 6.9x | 0.44 ± 0.07 | 0.50 ± 0.09 | 0.35 ± 0.06 | 0.52 ± 0.09 | 0.49 ± 0.16 | 0.34 ± 0.06 | 0.47 ± 0.29 | 0.79 ± 0.20 | 0.73 ± 0.27 |
| `nir` | 0.37 ± 0.11 | 0.054 | 6.8x | 0.48 ± 0.07 | 0.55 ± 0.07 | 0.38 ± 0.07 | 0.57 ± 0.02 | 0.31 ± 0.09 | 0.21 ± 0.00 | 0.55 ± 0.01 | 0.44 ± 0.12 | 0.54 ± 0.38 |
| `deeprig` | 0.35 ± 0.10 | 0.054 | 6.6x | 0.42 ± 0.10 | 0.45 ± 0.15 | 0.38 ± 0.04 | 0.53 ± 0.08 | 0.57 ± 0.14 | 0.41 ± 0.08 | 0.37 ± 0.20 | 0.76 ± 0.33 | 0.70 ± 0.43 |
| `mean_difference` | 0.33 ± 0.13 | 0.054 | 6.2x | 0.40 ± 0.13 | 0.42 ± 0.16 | 0.38 ± 0.08 | 0.49 ± 0.14 | 0.56 ± 0.12 | 0.52 ± 0.17 | 0.78 ± 0.03 | 0.54 ± 0.32 | 0.63 ± 0.42 |
| `atlasshift` | 0.32 ± 0.13 | 0.054 | 5.9x | 0.39 ± 0.14 | 0.42 ± 0.16 | 0.35 ± 0.12 | 0.48 ± 0.12 | 0.48 ± 0.09 | 0.46 ± 0.14 | 0.75 ± 0.03 | 0.47 ± 0.39 | 0.68 ± 0.45 |
| `g2s` | 0.31 ± 0.08 | 0.054 | 5.9x | 0.35 ± 0.05 | 0.37 ± 0.07 | 0.33 ± 0.02 | 0.23 ± 0.04 | 0.48 ± 0.06 | 0.23 ± 0.12 | 0.24 ± 0.12 | 0.37 ± 0.22 | 0.06 ± 0.00 |
| `vote` | 0.31 ± 0.09 | 0.054 | 5.8x | 0.35 ± 0.06 | 0.36 ± 0.08 | 0.33 ± 0.03 | 0.23 ± 0.04 | 0.48 ± 0.06 | 0.23 ± 0.12 | 0.24 ± 0.12 | 0.37 ± 0.22 | 0.06 ± 0.00 |
| `grnboost` | 0.23 ± 0.02 | 0.054 | 4.3x | 0.31 ± 0.03 | 0.37 ± 0.03 | 0.23 ± 0.04 | 0.24 ± 0.04 | 0.35 ± 0.04 | 0.29 ± 0.06 | 0.27 ± 0.11 | 0.58 ± 0.10 | 0.23 ± 0.07 |
| `pearson` | 0.18 ± 0.02 | 0.054 | 3.3x | 0.25 ± 0.07 | 0.28 ± 0.07 | 0.20 ± 0.06 | 0.32 ± 0.03 | 0.41 ± 0.14 | 0.29 ± 0.06 | 0.64 ± 0.11 | 0.62 ± 0.27 | 0.50 ± 0.37 |
| `netdeconv` | 0.17 ± 0.02 | 0.054 | 3.2x | 0.18 ± 0.05 | 0.19 ± 0.06 | 0.16 ± 0.03 | 0.30 ± 0.02 | 0.48 ± 0.20 | 0.25 ± 0.07 | 0.48 ± 0.05 | 0.60 ± 0.28 | 0.46 ± 0.39 |
| `arachne` | 0.16 ± 0.01 | 0.054 | 3.0x | 0.28 ± 0.02 | 0.33 ± 0.02 | 0.22 ± 0.01 | 0.26 ± 0.02 | 0.30 ± 0.08 | 0.30 ± 0.08 | 0.15 ± 0.12 | 0.56 ± 0.31 | 0.58 ± 0.30 |
| `dmdgrn` | 0.13 ± 0.01 | 0.054 | 2.5x | 0.18 ± 0.01 | 0.16 ± 0.02 | 0.20 ± 0.03 | 0.16 ± 0.02 | 0.47 ± 0.03 | 0.40 ± 0.19 | 0.24 ± 0.08 | 0.21 ± 0.23 | 0.14 ± 0.06 |
| `gene_features` | 0.13 ± 0.03 | 0.054 | 2.5x | 0.17 ± 0.03 | 0.15 ± 0.02 | 0.19 ± 0.05 | 0.12 ± 0.02 | 0.43 ± 0.13 | 0.47 ± 0.13 | 0.28 ± 0.07 | 0.07 ± 0.02 | 0.08 ± 0.03 |
| `by_chance` | 0.08 ± 0.00 | 0.054 | 1.4x | 0.08 ± 0.00 | 0.07 ± 0.00 | 0.08 ± 0.00 | 0.06 ± 0.01 | 0.12 ± 0.00 | 0.30 ± 0.00 | 0.07 ± 0.00 | 0.06 ± 0.00 | 0.05 ± 0.00 |
| `cpa_lite` | 0.07 ± 0.01 | 0.054 | 1.3x | 0.07 ± 0.01 | 0.09 ± 0.01 | 0.05 ± 0.03 | 0.10 ± 0.01 | 0.22 ± 0.05 | 0.43 ± 0.04 | 0.15 ± 0.04 | 0.13 ± 0.11 | 0.16 ± 0.08 |
