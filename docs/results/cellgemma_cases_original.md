# The CellGemma report's CAR T example as IoRN test cases

Source: the CellGemma technical report (Google DeepMind / UPenn, 2026), Section 3 and the discussion. Its worked example asks which perturbations raise the
surface antigen GPNMB on GPNMB-low thyroid carcinoma cells (B-CPAP, IHH-4, TPC-1) so that GPNMB CAR T cells kill them. A virtual genome-wide knockdown screen and a
15,000-compound screen nominated EPHA2 / NVP-BHG712 first, then tesaglitazar (PPARA), TGX-221 (PIK3CB), marimastat (MMP2) and DMH-1 (BMP receptors). Three compounds raised
surface GPNMB (NVP-BHG712 in all three lines, marimastat and DMH-1 in B-CPAP only) and two did not (tesaglitazar, TGX-221).

IoRN simulates networks, not cell lines, so the example becomes two curated networks (`src/grn_sim/data/cases/*.tsv`, files and caveats in `examples/cellgemma_cases/README.md`):

| network | genes / edges (core) | genes / edges (full) | what it is |
|---|---|---|---|
| `gpnmb_thyroid` | 32 / 49 | 38 / 57 | RTK-RAS-ERK-MITF, PI3K-AKT-mTOR-TFEB/TFE3, BMP-SMAD and the sheddase ADAM10 acting on GPNMB mRNA and surface protein; `full` adds the report's model-predicted or unexplained hits (PPARA, JARID2/EZH2, SOX2, NR3C1, MMP2, a BMP-SMAD to GPNMB link) |
| `car_t_signaling` | 46 / 66 | 47 / 67 | CD3-zeta and 4-1BB signalling inside the CAR T cell through NFAT, NF-kB, AP-1 and PI3K to IL2, IFNG, GZMB and the exhaustion genes TOX and PDCD1; **not modelled in the report**, an extension from standard T-cell signalling |

**The edges are curated by hand and the kinetics are the simulator's generic anchored Hill kinetics.** The edges were afterwards checked against OmniPath (section "Database check" below):
the textbook edges are mostly supported, the hypothesis edges are not. The results say how the algorithms cope with these topologies, not what thyroid or T cells do. T3 edges (hypotheses) are
simulated as if true; recovering them says nothing about whether they are.

## Setup

Per network and seed (1-3; the seed changes kinetics and noise, not the topology): a knockdown screen of every gene, 100 cells per knockdown, LNA cells, droplet measurement,
calibrated ACE estimate; all 25 registered algorithms on the same (X, U); scores oriented to S[regulator, target] as on any ACE screen. AUPR is over all gene pairs against the direct edges
(base rate = share of true pairs). "Recall T1/T2/T3" is the share of each evidence tier among the top-K scored pairs (K = number of true edges). "Into X" is the AUPR for the direct
regulators of one readout gene (few positives, so coarse; GPNMB has 3 direct regulators in core and 9 in full, GPNMB_surf has 2 and 3). The "random network" column is the same algorithm on a random modular network of the same size.

## What stands out

1. **The best methods recover most edges**: the leader reaches AUPR 0.84 on `gpnmb_thyroid` core and 0.91 on `car_t_signaling` core, against base rates of 5% and 3%. `ridge_cv`, `s2g` and `inspre` are among the top four on
   all four networks; `sfinn`, `cellbox` and `score_vote` join them on some; `llc_mean` and `nir` sit in the middle (0.65-0.74). Only 32-47 genes with every gene knocked down, so these numbers are not comparable with the 100-500 gene screens on other result pages.
2. **These curated networks are not harder than random ones of the same size.** The top methods score the same or higher on them (for example `ridge_cv` 0.84 against 0.52 ± 0.22 on GPNMB core;
   `inspre` 0.83 against 0.66), and the spread between seeds is as large as most gaps. Three seeds only.
3. **Weak at this size:** `by_chance`, `cpa_lite` and `gene_features` stay at 1-2.5 times the base rate; `FAST` (0.29-0.45), `GRNBoost-lite`, `Pearson`, `ARACNe`, `NetDeconv` and `DMD-GRN` are well below the leaders. NOTEARS varies a lot between seeds (± 0.09-0.16).
4. **Hypothesis edges are recovered about as well as textbook edges**: on `gpnmb_thyroid` full the six leading methods recall 0.54-0.83 of the T3 edges and 0.64-0.86 of the T2 edges. That is a property of the simulator, which treats every edge in the table as true.
5. **Knocking down the report's lead gene barely moves the antigen in this network.** In `gpnmb_thyroid` core the true total effect of an EPHA2 knockdown is +0.02 on GPNMB mRNA and +0.006 on surface GPNMB
   (z 2.4 and -0.7 in the cells). The strong effects come from genes close to the antigen: MTOR (+0.58) and MAPK1 (+0.45) on GPNMB mRNA, and ADAM10 (+0.98), MTOR (+0.17) and MAPK1 (+0.13) on surface GPNMB. The effect of an upstream receptor shrinks along the RTK-RAS-RAF-MEK-ERK-MITF chain. Either EPHA2
   acts closer to GPNMB than the curated chain assumes (the report itself says its mechanism is open) or the generic kinetics attenuate it too much; this simulation cannot tell which. In `full` the strongest
   inducers are the T3 genes (PPARA +1.29, SMAD1 +1.16, SOX2 +0.88, ACVR1 +0.83): they are strong because the table puts them directly upstream of GPNMB, not because the report's data show it
   (tesaglitazar, the PPARA drug, did not change surface GPNMB in the lab).

Not done: scoring how well an inferred network ranks the knockdowns that raise GPNMB (the report's actual task); predicting these screens with CellGemma itself (the released model has per-dataset decoders, including Jurkat
for a T-cell line and TISCH for tumour microenvironment cohorts, but I did not reproduce the report's thyroid setup, and the GPU is busy with the pathway pilot); and comparison with a pathway database.

## Database check (OmniPath, 2026-12-05)

Both tables were checked against OmniPath (126,770 directed, mostly signed edges from SIGNOR, SignaLink, KEGG-MEDICUS, HPRD, PhosphoSite and others for signalling, plus CollecTRI/DoRothEA for TF targets).
Full per-edge verdicts: `cellgemma_cases_database_check.md`, `.tsv`; database edges the tables lack: `.extra.tsv`. Script: `scripts/check_cases_against_omnipath.py`.
An ordered gene pair of the same node set that is not an edge of the table has a direct database edge in 10% (GPNMB) and 12% (CAR T) of cases.

| network | applicable edges | direct database edge, same sign | both signs reported | unsigned | opposite sign only | reverse direction only | two-step path only | not in database |
|---|---|---|---|---|---|---|---|---|
| `gpnmb_thyroid` (full) | 54 | 32 | 7 | 1 | 0 | 1 | 7 | 6 |
| `gpnmb_thyroid`, tiers T1+T2 | 47 | 32 | 7 | 1 | 0 | 1 | 5 | 1 |
| `gpnmb_thyroid`, tier T3 | 7 | 0 | 0 | 0 | 0 | 0 | 2 | 5 |
| `car_t_signaling` | 67 | 35 | 10 | 0 | 0 | 4 | 9 | 9 |

- **No edge has the opposite sign in the database.** 40 of 47 GPNMB edges of tiers T1/T2 (85%) and 45 of 67 CAR T edges (67%) have a direct database edge, against a 10-12% chance level.
- **The hypothesis edges are not supported**: none of the seven applicable T3 edges has a direct database edge (SMAD1/5, PPARA, SOX2 and JARID2-EZH2 are absent).
- **Where the database does not settle the sign:** ERK -> MITF, the edge the report's melanoma citation rests on, is listed with both signs (16 and 10 resources); phosphorylation both activates and destabilises MITF.
  Ten CAR T edges are mixed as well (NFAT/JUN -> IL2, RELA -> TNF, IkB feedback, AKT -> FOXO1, ...). The table keeps the sign of the net effect on expression.
- **Weaker than I assumed:** TFEB -> GPNMB is not in the database (TFE3 -> GPNMB is, with 6 resources, and MITF -> GPNMB with 15). ADAM10 -> GPNMB (the shedding the report cites) has one resource and no sign. EPHA2 -> AKT1 exists only the other way round (AKT1 -> EPHA2, 11 resources).
- **Not in the database is not wrong:** the nine absent CAR T edges are the exhaustion edges from recent literature (NFATC1/NR4A1 -> TOX, TOX -> PDCD1/HAVCR2/LAG3, PD-1 -> ZAP70) and the 4-1BB receptor looked up as TNFRSF9; the five reverse-direction edges
  (CAR -> LCK, LCP2 -> ITK, PLCG1 -> PRKCQ, BCL10 -> MALT1, EPHA2 -> AKT1) differ in arrow convention (the database points from enzyme to substrate, the table follows signal flow). A two-step path is weak evidence:
  44% of non-edges have a sign-consistent one.
- **Database edges the tables lack** (2+ resources): 54 for GPNMB, 121 for CAR T. Notable for the GPNMB network: ERK phosphorylating and inhibiting BRAF, SMAD1 and TFEB, AKT inhibiting BRAF, TP53 -> GPNMB (17 resources), and HIF1A and EGFR -> GPNMB with unclear sign.
  For the CAR T network: JUN/FOS cross-activation, IKBKB -> RELA directly, LCK acting on ITK, LCP2 and PRKCQ, CD3-zeta -> ZAP70, EOMES/STAT5A -> IFNG. The tables were **not** changed after this check, so the benchmark above still describes the original edges.

## Reproduce

```
python scripts/build_cellgemma_cases.py                                    # datasets into examples/cellgemma_cases/datasets
python scripts/benchmark_cellgemma_cases.py --seeds 3 --out docs/results/cellgemma_cases.json
python scripts/benchmark_cellgemma_cases.py --render docs/results/cellgemma_cases.json   # the tables below
```

## Tables (mean ± sd over 3 seeds, sorted by AUPR)

### gpnmb_thyroid / core: 32 genes, 49 edges, 3 seeds

| algorithm | AUPR | base rate | lift | precision at K | recall T1 | recall T2 | recall T3 | random network of same size (AUPR) | into GPNMB | into GPNMB_surf |
|---|---|---|---|---|---|---|---|---|---|---|
| `ridge_cv` | 0.84 ± 0.00 | 0.049 | 17.1x | 0.84 ± 0.02 | 0.93 ± 0.09 | 0.83 ± 0.01 | - | 0.52 ± 0.22 | 0.97 ± 0.04 | 1.00 ± 0.00 |
| `inspre` | 0.83 ± 0.02 | 0.049 | 16.8x | 0.79 ± 0.03 | 0.93 ± 0.09 | 0.77 ± 0.05 | - | 0.66 ± 0.08 | 1.00 ± 0.00 | 1.00 ± 0.00 |
| `score_vote` | 0.83 ± 0.07 | 0.049 | 16.7x | 0.84 ± 0.04 | 0.87 ± 0.09 | 0.83 ± 0.05 | - | 0.54 ± 0.06 | 1.00 ± 0.00 | 1.00 ± 0.00 |
| `s2g` | 0.81 ± 0.04 | 0.049 | 16.5x | 0.84 ± 0.00 | 0.80 ± 0.16 | 0.84 ± 0.02 | - | 0.60 ± 0.16 | 0.88 ± 0.17 | 1.00 ± 0.00 |
| `nir` | 0.74 ± 0.07 | 0.049 | 15.0x | 0.76 ± 0.03 | 0.73 ± 0.25 | 0.77 ± 0.01 | - | 0.53 ± 0.06 | 0.72 ± 0.00 | 0.85 ± 0.21 |
| `sfinn` | 0.72 ± 0.02 | 0.049 | 14.6x | 0.76 ± 0.03 | 0.93 ± 0.09 | 0.74 ± 0.02 | - | 0.55 ± 0.13 | 0.69 ± 0.04 | 1.00 ± 0.00 |
| `cellbox` | 0.70 ± 0.03 | 0.049 | 14.2x | 0.70 ± 0.03 | 0.87 ± 0.09 | 0.68 ± 0.03 | - | 0.64 ± 0.05 | 0.90 ± 0.14 | 0.90 ± 0.14 |
| `llc_mean` | 0.68 ± 0.02 | 0.049 | 13.8x | 0.67 ± 0.03 | 0.80 ± 0.16 | 0.65 ± 0.01 | - | 0.61 ± 0.04 | 0.88 ± 0.18 | 0.90 ± 0.14 |
| `mean_difference` | 0.64 ± 0.01 | 0.049 | 12.9x | 0.66 ± 0.03 | 0.80 ± 0.16 | 0.64 ± 0.03 | - | 0.54 ± 0.04 | 0.41 ± 0.06 | 0.89 ± 0.16 |
| `atlasshift` | 0.62 ± 0.02 | 0.049 | 12.5x | 0.68 ± 0.03 | 0.87 ± 0.09 | 0.66 ± 0.02 | - | 0.46 ± 0.12 | 0.45 ± 0.14 | 0.89 ± 0.16 |
| `notears` | 0.59 ± 0.16 | 0.049 | 11.9x | 0.63 ± 0.10 | 1.00 ± 0.00 | 0.59 ± 0.11 | - | 0.62 ± 0.05 | 0.94 ± 0.09 | 1.00 ± 0.00 |
| `vote` | 0.59 ± 0.03 | 0.049 | 11.9x | 0.56 ± 0.03 | 0.87 ± 0.09 | 0.52 ± 0.02 | - | 0.41 ± 0.03 | 1.00 ± 0.00 | 1.00 ± 0.00 |
| `g2s` | 0.58 ± 0.03 | 0.049 | 11.7x | 0.56 ± 0.03 | 0.87 ± 0.09 | 0.52 ± 0.02 | - | 0.40 ± 0.03 | 1.00 ± 0.00 | 1.00 ± 0.00 |
| `causalgrn` | 0.57 ± 0.03 | 0.049 | 11.6x | 0.62 ± 0.04 | 1.00 ± 0.00 | 0.58 ± 0.05 | - | 0.53 ± 0.04 | 0.86 ± 0.08 | 1.00 ± 0.00 |
| `genie3` | 0.54 ± 0.03 | 0.049 | 10.9x | 0.52 ± 0.02 | 0.60 ± 0.16 | 0.51 ± 0.03 | - | 0.53 ± 0.06 | 0.67 ± 0.15 | 1.00 ± 0.00 |
| `deeprig` | 0.53 ± 0.05 | 0.049 | 10.8x | 0.60 ± 0.06 | 0.93 ± 0.09 | 0.56 ± 0.07 | - | 0.53 ± 0.07 | 0.49 ± 0.16 | 1.00 ± 0.00 |
| `fast` | 0.45 ± 0.04 | 0.049 | 9.2x | 0.49 ± 0.03 | 0.20 ± 0.16 | 0.52 ± 0.02 | - | 0.39 ± 0.06 | 0.68 ± 0.23 | 0.55 ± 0.25 |
| `grnboost` | 0.33 ± 0.10 | 0.049 | 6.7x | 0.41 ± 0.10 | 0.60 ± 0.16 | 0.39 ± 0.11 | - | 0.30 ± 0.04 | 0.64 ± 0.07 | 0.92 ± 0.12 |
| `pearson` | 0.32 ± 0.03 | 0.049 | 6.6x | 0.39 ± 0.09 | 0.73 ± 0.19 | 0.36 ± 0.08 | - | 0.40 ± 0.11 | 0.78 ± 0.04 | 1.00 ± 0.00 |
| `arachne` | 0.24 ± 0.03 | 0.049 | 4.9x | 0.39 ± 0.06 | 0.80 ± 0.16 | 0.35 ± 0.05 | - | 0.30 ± 0.10 | 0.55 ± 0.10 | 0.85 ± 0.21 |
| `netdeconv` | 0.23 ± 0.01 | 0.049 | 4.8x | 0.22 ± 0.03 | 0.60 ± 0.00 | 0.18 ± 0.03 | - | 0.34 ± 0.04 | 0.26 ± 0.15 | 0.81 ± 0.14 |
| `dmdgrn` | 0.22 ± 0.04 | 0.049 | 4.5x | 0.26 ± 0.03 | 0.07 ± 0.09 | 0.28 ± 0.02 | - | 0.22 ± 0.04 | 0.22 ± 0.04 | 0.36 ± 0.34 |
| `cpa_lite` | 0.11 ± 0.01 | 0.049 | 2.2x | 0.17 ± 0.01 | 0.53 ± 0.25 | 0.13 ± 0.02 | - | 0.13 ± 0.05 | 0.44 ± 0.02 | 0.13 ± 0.06 |
| `gene_features` | 0.08 ± 0.00 | 0.049 | 1.6x | 0.09 ± 0.01 | 0.27 ± 0.19 | 0.07 ± 0.02 | - | 0.14 ± 0.02 | 0.08 ± 0.01 | 0.08 ± 0.01 |
| `by_chance` | 0.06 ± 0.00 | 0.049 | 1.3x | 0.06 ± 0.00 | 0.20 ± 0.00 | 0.05 ± 0.00 | - | 0.09 ± 0.03 | 0.24 ± 0.00 | 0.06 ± 0.00 |

### gpnmb_thyroid / full: 38 genes, 57 edges, 3 seeds

| algorithm | AUPR | base rate | lift | precision at K | recall T1 | recall T2 | recall T3 | random network of same size (AUPR) | into GPNMB | into GPNMB_surf |
|---|---|---|---|---|---|---|---|---|---|---|
| `ridge_cv` | 0.83 ± 0.05 | 0.041 | 20.6x | 0.82 ± 0.02 | 0.93 ± 0.09 | 0.86 ± 0.04 | 0.58 ± 0.06 | 0.81 ± 0.06 | 0.74 ± 0.06 | 0.97 ± 0.04 |
| `s2g` | 0.76 ± 0.11 | 0.041 | 18.6x | 0.75 ± 0.08 | 0.87 ± 0.19 | 0.75 ± 0.08 | 0.71 ± 0.06 | 0.73 ± 0.12 | 0.82 ± 0.13 | 0.92 ± 0.12 |
| `score_vote` | 0.74 ± 0.06 | 0.041 | 18.3x | 0.78 ± 0.04 | 0.93 ± 0.09 | 0.75 ± 0.04 | 0.83 ± 0.06 | 0.49 ± 0.10 | 0.91 ± 0.07 | 0.97 ± 0.04 |
| `inspre` | 0.73 ± 0.08 | 0.041 | 18.1x | 0.72 ± 0.07 | 0.87 ± 0.09 | 0.73 ± 0.05 | 0.54 ± 0.26 | 0.74 ± 0.06 | 0.60 ± 0.33 | 1.00 ± 0.00 |
| `sfinn` | 0.72 ± 0.06 | 0.041 | 17.9x | 0.73 ± 0.05 | 0.93 ± 0.09 | 0.70 ± 0.05 | 0.71 ± 0.06 | 0.64 ± 0.17 | 0.70 ± 0.12 | 0.82 ± 0.15 |
| `cellbox` | 0.70 ± 0.11 | 0.041 | 17.3x | 0.68 ± 0.07 | 0.87 ± 0.19 | 0.64 ± 0.08 | 0.75 ± 0.10 | 0.72 ± 0.02 | 0.79 ± 0.15 | 0.97 ± 0.04 |
| `llc_mean` | 0.68 ± 0.11 | 0.041 | 16.8x | 0.68 ± 0.06 | 0.87 ± 0.19 | 0.64 ± 0.06 | 0.79 ± 0.12 | 0.68 ± 0.04 | 0.79 ± 0.16 | 1.00 ± 0.00 |
| `nir` | 0.65 ± 0.06 | 0.041 | 15.9x | 0.66 ± 0.03 | 0.73 ± 0.09 | 0.73 ± 0.04 | 0.25 ± 0.10 | 0.60 ± 0.09 | 0.38 ± 0.00 | 0.70 ± 0.00 |
| `mean_difference` | 0.60 ± 0.07 | 0.041 | 14.7x | 0.65 ± 0.06 | 0.87 ± 0.19 | 0.61 ± 0.08 | 0.75 ± 0.18 | 0.53 ± 0.18 | 0.62 ± 0.06 | 0.93 ± 0.05 |
| `atlasshift` | 0.59 ± 0.10 | 0.041 | 14.4x | 0.60 ± 0.05 | 0.87 ± 0.19 | 0.55 ± 0.04 | 0.75 ± 0.18 | 0.50 ± 0.18 | 0.60 ± 0.15 | 0.85 ± 0.15 |
| `causalgrn` | 0.58 ± 0.10 | 0.041 | 14.4x | 0.60 ± 0.04 | 0.93 ± 0.09 | 0.55 ± 0.06 | 0.67 ± 0.06 | 0.60 ± 0.08 | 0.74 ± 0.10 | 0.97 ± 0.04 |
| `notears` | 0.57 ± 0.12 | 0.041 | 14.0x | 0.59 ± 0.09 | 1.00 ± 0.00 | 0.53 ± 0.11 | 0.67 ± 0.12 | 0.63 ± 0.05 | 0.75 ± 0.10 | 1.00 ± 0.00 |
| `g2s` | 0.56 ± 0.05 | 0.041 | 13.8x | 0.56 ± 0.03 | 0.87 ± 0.19 | 0.47 ± 0.02 | 0.83 ± 0.06 | 0.33 ± 0.06 | 0.89 ± 0.07 | 1.00 ± 0.00 |
| `vote` | 0.56 ± 0.06 | 0.041 | 13.7x | 0.55 ± 0.03 | 0.87 ± 0.19 | 0.46 ± 0.03 | 0.83 ± 0.06 | 0.32 ± 0.06 | 0.91 ± 0.07 | 1.00 ± 0.00 |
| `deeprig` | 0.54 ± 0.06 | 0.041 | 13.3x | 0.58 ± 0.04 | 0.87 ± 0.09 | 0.55 ± 0.03 | 0.58 ± 0.16 | 0.55 ± 0.10 | 0.75 ± 0.07 | 0.74 ± 0.24 |
| `genie3` | 0.52 ± 0.09 | 0.041 | 12.8x | 0.53 ± 0.03 | 0.60 ± 0.16 | 0.53 ± 0.05 | 0.50 ± 0.10 | 0.47 ± 0.01 | 0.68 ± 0.07 | 0.96 ± 0.06 |
| `pearson` | 0.33 ± 0.04 | 0.041 | 8.1x | 0.42 ± 0.02 | 0.73 ± 0.09 | 0.38 ± 0.03 | 0.46 ± 0.12 | 0.39 ± 0.01 | 0.70 ± 0.10 | 0.90 ± 0.14 |
| `fast` | 0.32 ± 0.02 | 0.041 | 7.8x | 0.30 ± 0.02 | 0.13 ± 0.09 | 0.36 ± 0.04 | 0.08 ± 0.06 | 0.52 ± 0.05 | 0.33 ± 0.11 | 0.81 ± 0.26 |
| `netdeconv` | 0.27 ± 0.05 | 0.041 | 6.7x | 0.30 ± 0.05 | 0.67 ± 0.25 | 0.19 ± 0.03 | 0.67 ± 0.12 | 0.36 ± 0.04 | 0.74 ± 0.10 | 0.89 ± 0.10 |
| `grnboost` | 0.25 ± 0.02 | 0.041 | 6.0x | 0.30 ± 0.02 | 0.60 ± 0.00 | 0.26 ± 0.04 | 0.38 ± 0.10 | 0.29 ± 0.03 | 0.73 ± 0.05 | 0.96 ± 0.06 |
| `arachne` | 0.23 ± 0.05 | 0.041 | 5.7x | 0.40 ± 0.05 | 0.80 ± 0.00 | 0.34 ± 0.07 | 0.46 ± 0.06 | 0.31 ± 0.02 | 0.60 ± 0.06 | 1.00 ± 0.00 |
| `dmdgrn` | 0.17 ± 0.07 | 0.041 | 4.3x | 0.23 ± 0.04 | 0.33 ± 0.25 | 0.20 ± 0.07 | 0.33 ± 0.06 | 0.21 ± 0.03 | 0.58 ± 0.09 | 0.33 ± 0.27 |
| `gene_features` | 0.10 ± 0.00 | 0.041 | 2.5x | 0.16 ± 0.05 | 0.20 ± 0.16 | 0.08 ± 0.02 | 0.62 ± 0.18 | 0.13 ± 0.01 | 0.23 ± 0.03 | 0.08 ± 0.01 |
| `cpa_lite` | 0.09 ± 0.02 | 0.041 | 2.3x | 0.12 ± 0.01 | 0.47 ± 0.19 | 0.11 ± 0.03 | 0.00 ± 0.00 | 0.12 ± 0.02 | 0.36 ± 0.08 | 0.53 ± 0.08 |
| `by_chance` | 0.04 ± 0.00 | 0.041 | 1.0x | 0.02 ± 0.00 | 0.00 ± 0.00 | 0.02 ± 0.00 | 0.00 ± 0.00 | 0.08 ± 0.01 | 0.22 ± 0.00 | 0.07 ± 0.00 |

### car_t_signaling / core: 46 genes, 66 edges, 3 seeds

| algorithm | AUPR | base rate | lift | precision at K | recall T1 | recall T2 | recall T3 | random network of same size (AUPR) | into IL2 | into IFNG | into GZMB | into PDCD1 | into TOX |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `ridge_cv` | 0.91 ± 0.02 | 0.032 | 28.5x | 0.87 ± 0.02 | - | 0.87 ± 0.02 | - | 0.75 ± 0.08 | 0.93 ± 0.06 | 0.92 ± 0.04 | 1.00 ± 0.00 | 0.92 ± 0.12 | 1.00 ± 0.00 |
| `s2g` | 0.84 ± 0.06 | 0.032 | 26.3x | 0.78 ± 0.04 | - | 0.78 ± 0.04 | - | 0.63 ± 0.07 | 0.90 ± 0.08 | 0.92 ± 0.06 | 0.94 ± 0.09 | 1.00 ± 0.00 | 0.94 ± 0.08 |
| `sfinn` | 0.82 ± 0.02 | 0.032 | 25.6x | 0.81 ± 0.02 | - | 0.81 ± 0.02 | - | 0.57 ± 0.13 | 0.82 ± 0.13 | 0.85 ± 0.08 | 0.91 ± 0.08 | 0.89 ± 0.08 | 1.00 ± 0.00 |
| `inspre` | 0.77 ± 0.03 | 0.032 | 24.2x | 0.77 ± 0.03 | - | 0.77 ± 0.03 | - | 0.66 ± 0.07 | 0.83 ± 0.13 | 0.70 ± 0.24 | 0.90 ± 0.14 | 0.85 ± 0.21 | 0.94 ± 0.08 |
| `cellbox` | 0.77 ± 0.04 | 0.032 | 24.1x | 0.74 ± 0.02 | - | 0.74 ± 0.02 | - | 0.71 ± 0.05 | 0.96 ± 0.03 | 0.77 ± 0.22 | 0.91 ± 0.12 | 0.89 ± 0.16 | 1.00 ± 0.00 |
| `nir` | 0.70 ± 0.03 | 0.032 | 21.9x | 0.72 ± 0.02 | - | 0.72 ± 0.02 | - | 0.58 ± 0.07 | 0.51 ± 0.01 | 0.39 ± 0.08 | 0.69 ± 0.00 | 0.70 ± 0.22 | 1.00 ± 0.00 |
| `llc_mean` | 0.69 ± 0.04 | 0.032 | 21.7x | 0.67 ± 0.02 | - | 0.67 ± 0.02 | - | 0.70 ± 0.03 | 0.91 ± 0.07 | 0.72 ± 0.28 | 0.93 ± 0.10 | 0.87 ± 0.19 | 0.86 ± 0.20 |
| `score_vote` | 0.69 ± 0.04 | 0.032 | 21.5x | 0.71 ± 0.01 | - | 0.71 ± 0.01 | - | 0.43 ± 0.05 | 0.74 ± 0.09 | 0.74 ± 0.01 | 0.69 ± 0.00 | 0.53 ± 0.38 | 0.40 ± 0.24 |
| `causalgrn` | 0.67 ± 0.03 | 0.032 | 20.9x | 0.65 ± 0.03 | - | 0.65 ± 0.03 | - | 0.55 ± 0.12 | 0.64 ± 0.10 | 0.72 ± 0.20 | 0.71 ± 0.17 | 0.50 ± 0.24 | 0.89 ± 0.08 |
| `atlasshift` | 0.66 ± 0.05 | 0.032 | 20.8x | 0.70 ± 0.01 | - | 0.70 ± 0.01 | - | 0.46 ± 0.11 | 0.82 ± 0.13 | 0.79 ± 0.19 | 0.93 ± 0.10 | 0.77 ± 0.17 | 0.81 ± 0.27 |
| `notears` | 0.65 ± 0.13 | 0.032 | 20.5x | 0.67 ± 0.11 | - | 0.67 ± 0.11 | - | 0.43 ± 0.13 | 0.55 ± 0.31 | 0.53 ± 0.19 | 0.59 ± 0.29 | 0.70 ± 0.22 | 0.65 ± 0.25 |
| `mean_difference` | 0.65 ± 0.04 | 0.032 | 20.4x | 0.70 ± 0.02 | - | 0.70 ± 0.02 | - | 0.48 ± 0.11 | 0.84 ± 0.12 | 0.70 ± 0.27 | 0.91 ± 0.12 | 0.80 ± 0.18 | 0.72 ± 0.29 |
| `genie3` | 0.63 ± 0.04 | 0.032 | 19.8x | 0.60 ± 0.03 | - | 0.60 ± 0.03 | - | 0.45 ± 0.05 | 0.61 ± 0.16 | 0.48 ± 0.09 | 0.79 ± 0.04 | 0.42 ± 0.30 | 0.62 ± 0.02 |
| `vote` | 0.54 ± 0.04 | 0.032 | 16.8x | 0.53 ± 0.01 | - | 0.53 ± 0.01 | - | 0.30 ± 0.06 | 0.62 ± 0.17 | 0.29 ± 0.00 | 0.59 ± 0.15 | 0.53 ± 0.38 | 0.40 ± 0.24 |
| `g2s` | 0.53 ± 0.03 | 0.032 | 16.7x | 0.53 ± 0.01 | - | 0.53 ± 0.01 | - | 0.29 ± 0.07 | 0.62 ± 0.17 | 0.29 ± 0.00 | 0.59 ± 0.15 | 0.53 ± 0.38 | 0.40 ± 0.24 |
| `deeprig` | 0.51 ± 0.02 | 0.032 | 15.9x | 0.53 ± 0.02 | - | 0.53 ± 0.02 | - | 0.52 ± 0.10 | 0.39 ± 0.07 | 0.46 ± 0.06 | 0.51 ± 0.13 | 0.31 ± 0.37 | 0.19 ± 0.07 |
| `fast` | 0.35 ± 0.01 | 0.032 | 10.9x | 0.34 ± 0.01 | - | 0.34 ± 0.01 | - | 0.55 ± 0.05 | 0.68 ± 0.01 | 0.60 ± 0.01 | 0.76 ± 0.18 | 0.60 ± 0.32 | 0.75 ± 0.12 |
| `pearson` | 0.34 ± 0.01 | 0.032 | 10.6x | 0.43 ± 0.01 | - | 0.43 ± 0.01 | - | 0.34 ± 0.10 | 0.39 ± 0.04 | 0.29 ± 0.10 | 0.42 ± 0.02 | 0.39 ± 0.15 | 0.35 ± 0.08 |
| `arachne` | 0.28 ± 0.02 | 0.032 | 8.9x | 0.40 ± 0.01 | - | 0.40 ± 0.01 | - | 0.27 ± 0.09 | 0.35 ± 0.04 | 0.30 ± 0.11 | 0.38 ± 0.00 | 0.23 ± 0.25 | 0.23 ± 0.03 |
| `grnboost` | 0.23 ± 0.04 | 0.032 | 7.2x | 0.33 ± 0.05 | - | 0.33 ± 0.05 | - | 0.30 ± 0.05 | 0.32 ± 0.16 | 0.22 ± 0.09 | 0.47 ± 0.25 | 0.13 ± 0.01 | 0.18 ± 0.09 |
| `netdeconv` | 0.18 ± 0.00 | 0.032 | 5.8x | 0.21 ± 0.03 | - | 0.21 ± 0.03 | - | 0.32 ± 0.03 | 0.18 ± 0.08 | 0.17 ± 0.07 | 0.29 ± 0.12 | 0.22 ± 0.12 | 0.09 ± 0.03 |
| `dmdgrn` | 0.14 ± 0.02 | 0.032 | 4.4x | 0.16 ± 0.03 | - | 0.16 ± 0.03 | - | 0.19 ± 0.02 | 0.35 ± 0.10 | 0.43 ± 0.18 | 0.34 ± 0.08 | 0.09 ± 0.02 | 0.14 ± 0.09 |
| `gene_features` | 0.06 ± 0.01 | 0.032 | 1.8x | 0.08 ± 0.03 | - | 0.08 ± 0.03 | - | 0.11 ± 0.01 | 0.42 ± 0.17 | 0.39 ± 0.13 | 0.14 ± 0.03 | 0.23 ± 0.04 | 0.18 ± 0.02 |
| `cpa_lite` | 0.06 ± 0.01 | 0.032 | 1.7x | 0.09 ± 0.02 | - | 0.09 ± 0.02 | - | 0.09 ± 0.03 | 0.19 ± 0.02 | 0.20 ± 0.07 | 0.08 ± 0.01 | 0.11 ± 0.06 | 0.08 ± 0.05 |
| `by_chance` | 0.03 ± 0.00 | 0.032 | 1.1x | 0.00 ± 0.00 | - | 0.00 ± 0.00 | - | 0.06 ± 0.01 | 0.12 ± 0.00 | 0.13 ± 0.00 | 0.05 ± 0.00 | 0.24 ± 0.00 | 0.06 ± 0.00 |

### car_t_signaling / full: 47 genes, 67 edges, 3 seeds

| algorithm | AUPR | base rate | lift | precision at K | recall T1 | recall T2 | recall T3 | random network of same size (AUPR) | into IL2 | into IFNG | into GZMB | into PDCD1 | into TOX |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `inspre` | 0.83 ± 0.08 | 0.031 | 26.8x | 0.80 ± 0.06 | - | 0.80 ± 0.06 | - | 0.68 ± 0.04 | 0.83 ± 0.03 | 0.86 ± 0.02 | 0.96 ± 0.06 | 1.00 ± 0.00 | 1.00 ± 0.00 |
| `ridge_cv` | 0.81 ± 0.13 | 0.031 | 26.1x | 0.80 ± 0.10 | - | 0.80 ± 0.10 | - | 0.81 ± 0.05 | 0.85 ± 0.06 | 0.87 ± 0.09 | 1.00 ± 0.00 | 1.00 ± 0.00 | 0.82 ± 0.26 |
| `s2g` | 0.80 ± 0.10 | 0.031 | 25.7x | 0.77 ± 0.08 | - | 0.77 ± 0.08 | - | 0.70 ± 0.07 | 0.84 ± 0.14 | 0.86 ± 0.03 | 1.00 ± 0.00 | 1.00 ± 0.00 | 1.00 ± 0.00 |
| `sfinn` | 0.79 ± 0.05 | 0.031 | 25.7x | 0.79 ± 0.02 | - | 0.79 ± 0.02 | - | 0.59 ± 0.13 | 0.78 ± 0.04 | 0.83 ± 0.08 | 1.00 ± 0.00 | 1.00 ± 0.00 | 1.00 ± 0.00 |
| `cellbox` | 0.77 ± 0.07 | 0.031 | 24.8x | 0.74 ± 0.03 | - | 0.74 ± 0.03 | - | 0.68 ± 0.04 | 0.82 ± 0.11 | 0.90 ± 0.05 | 0.90 ± 0.07 | 1.00 ± 0.00 | 1.00 ± 0.00 |
| `notears` | 0.75 ± 0.09 | 0.031 | 24.3x | 0.74 ± 0.05 | - | 0.74 ± 0.05 | - | 0.52 ± 0.09 | 0.72 ± 0.06 | 0.73 ± 0.11 | 1.00 ± 0.00 | 0.59 ± 0.39 | 1.00 ± 0.00 |
| `mean_difference` | 0.73 ± 0.07 | 0.031 | 23.5x | 0.74 ± 0.07 | - | 0.74 ± 0.07 | - | 0.49 ± 0.14 | 0.70 ± 0.13 | 0.83 ± 0.11 | 0.92 ± 0.11 | 0.94 ± 0.08 | 1.00 ± 0.00 |
| `llc_mean` | 0.72 ± 0.08 | 0.031 | 23.1x | 0.69 ± 0.04 | - | 0.69 ± 0.04 | - | 0.67 ± 0.02 | 0.76 ± 0.11 | 0.89 ± 0.08 | 0.89 ± 0.11 | 0.94 ± 0.08 | 0.92 ± 0.12 |
| `nir` | 0.70 ± 0.12 | 0.031 | 22.7x | 0.75 ± 0.08 | - | 0.75 ± 0.08 | - | 0.57 ± 0.02 | 0.52 ± 0.01 | 0.45 ± 0.01 | 0.69 ± 0.00 | 1.00 ± 0.00 | 1.00 ± 0.00 |
| `score_vote` | 0.70 ± 0.04 | 0.031 | 22.6x | 0.69 ± 0.03 | - | 0.69 ± 0.03 | - | 0.43 ± 0.04 | 0.69 ± 0.14 | 0.65 ± 0.07 | 0.83 ± 0.13 | 0.52 ± 0.00 | 0.38 ± 0.23 |
| `causalgrn` | 0.68 ± 0.03 | 0.031 | 21.9x | 0.70 ± 0.01 | - | 0.70 ± 0.01 | - | 0.54 ± 0.07 | 0.73 ± 0.08 | 0.75 ± 0.13 | 0.97 ± 0.04 | 0.75 ± 0.20 | 1.00 ± 0.00 |
| `atlasshift` | 0.68 ± 0.08 | 0.031 | 21.8x | 0.70 ± 0.06 | - | 0.70 ± 0.06 | - | 0.48 ± 0.12 | 0.69 ± 0.05 | 0.77 ± 0.13 | 0.90 ± 0.13 | 1.00 ± 0.00 | 0.94 ± 0.08 |
| `genie3` | 0.60 ± 0.12 | 0.031 | 19.3x | 0.59 ± 0.05 | - | 0.59 ± 0.05 | - | 0.44 ± 0.04 | 0.65 ± 0.08 | 0.65 ± 0.14 | 0.94 ± 0.04 | 0.50 ± 0.18 | 0.83 ± 0.24 |
| `deeprig` | 0.54 ± 0.05 | 0.031 | 17.6x | 0.58 ± 0.02 | - | 0.58 ± 0.02 | - | 0.53 ± 0.08 | 0.70 ± 0.12 | 0.64 ± 0.10 | 0.61 ± 0.15 | 0.73 ± 0.20 | 0.83 ± 0.14 |
| `vote` | 0.54 ± 0.04 | 0.031 | 17.5x | 0.54 ± 0.02 | - | 0.54 ± 0.02 | - | 0.23 ± 0.04 | 0.51 ± 0.14 | 0.44 ± 0.22 | 0.58 ± 0.29 | 0.22 ± 0.22 | 0.06 ± 0.00 |
| `g2s` | 0.54 ± 0.04 | 0.031 | 17.5x | 0.54 ± 0.02 | - | 0.54 ± 0.02 | - | 0.23 ± 0.04 | 0.51 ± 0.14 | 0.43 ± 0.22 | 0.58 ± 0.29 | 0.22 ± 0.22 | 0.06 ± 0.00 |
| `pearson` | 0.37 ± 0.03 | 0.031 | 11.9x | 0.43 ± 0.02 | - | 0.43 ± 0.02 | - | 0.32 ± 0.03 | 0.64 ± 0.14 | 0.64 ± 0.26 | 0.74 ± 0.15 | 0.63 ± 0.26 | 0.82 ± 0.26 |
| `fast` | 0.29 ± 0.02 | 0.031 | 9.3x | 0.34 ± 0.02 | - | 0.34 ± 0.02 | - | 0.53 ± 0.03 | 0.38 ± 0.05 | 0.60 ± 0.01 | 0.72 ± 0.20 | 0.56 ± 0.23 | 0.70 ± 0.21 |
| `arachne` | 0.28 ± 0.05 | 0.031 | 9.1x | 0.46 ± 0.01 | - | 0.46 ± 0.01 | - | 0.26 ± 0.02 | 0.49 ± 0.15 | 0.57 ± 0.24 | 0.55 ± 0.13 | 0.44 ± 0.40 | 0.40 ± 0.18 |
| `netdeconv` | 0.19 ± 0.01 | 0.031 | 6.2x | 0.28 ± 0.01 | - | 0.28 ± 0.01 | - | 0.30 ± 0.02 | 0.41 ± 0.06 | 0.41 ± 0.18 | 0.24 ± 0.12 | 0.20 ± 0.06 | 0.63 ± 0.41 |
| `dmdgrn` | 0.17 ± 0.04 | 0.031 | 5.5x | 0.17 ± 0.04 | - | 0.17 ± 0.04 | - | 0.16 ± 0.02 | 0.30 ± 0.14 | 0.65 ± 0.29 | 0.41 ± 0.22 | 0.20 ± 0.23 | 0.33 ± 0.36 |
| `grnboost` | 0.16 ± 0.01 | 0.031 | 5.1x | 0.29 ± 0.02 | - | 0.29 ± 0.02 | - | 0.24 ± 0.04 | 0.39 ± 0.07 | 0.39 ± 0.18 | 0.17 ± 0.03 | 0.33 ± 0.17 | 0.09 ± 0.04 |
| `gene_features` | 0.06 ± 0.02 | 0.031 | 1.9x | 0.07 ± 0.04 | - | 0.07 ± 0.04 | - | 0.12 ± 0.02 | 0.38 ± 0.16 | 0.38 ± 0.15 | 0.14 ± 0.01 | 0.33 ± 0.14 | 0.38 ± 0.15 |
| `cpa_lite` | 0.06 ± 0.01 | 0.031 | 1.9x | 0.10 ± 0.03 | - | 0.10 ± 0.03 | - | 0.09 ± 0.01 | 0.21 ± 0.08 | 0.16 ± 0.02 | 0.14 ± 0.09 | 0.11 ± 0.05 | 0.07 ± 0.02 |
| `by_chance` | 0.04 ± 0.00 | 0.031 | 1.2x | 0.04 ± 0.00 | - | 0.04 ± 0.00 | - | 0.06 ± 0.01 | 0.10 ± 0.00 | 0.21 ± 0.00 | 0.05 ± 0.00 | 0.06 ± 0.00 | 0.05 ± 0.00 |
