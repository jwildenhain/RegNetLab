# CellGemma pathway graphs: inferred edges vs OmniPath and the Replogle measurements

Generated 2026-12-05 by `scripts/cellgemma_pathway_graphs.py`; interactive page: [cellgemma_pathways.html](cellgemma_pathways.html) (built by `scripts/build_cellgemma_pathways_page.py` with GRN-Sim's own graph, heat-map and chart code); all numbers in `cellgemma_pathways.json`.

**Inferred edges match the pathway databases barely better than chance.** Pathway graphs of four gene sets, laid out top-down from OmniPath, with the edges 25 algorithms infer. Against OmniPath, on CellGemma predicted knockdowns the best of 25 algorithms reaches 1.14-1.68x the chance AUPR in the 4 sets, above the best-of-25-random threshold only for NF-κB, JAK-STAT; on Replogle K562 measured knockdowns the best of 25 algorithms reaches 1.39-2.15x the chance AUPR in the 3 sets, never above what the best of 25 random rankings reaches. Most database edges in these pathways act on proteins, which expression data rarely see.

**Data.** CellGemma predictions: the pilot runs of 2026-12-05 (condition `links`, mean over cells), one predicted knockdown per gene. Measured: Replogle K562 essential CRISPRi pseudobulk; only genes both knocked down and measured there enter the measured matrix (NF-kB has 4, too few). Knowledge: OmniPath directed edges (signalling and TF-target tables, any support). Each algorithm is fit on the square knockdown x response matrix (BuildContext k_est=3, no regularisation) and its |A| ranks all ordered gene pairs.

**Columns.** AUPR x = average precision / prevalence of OmniPath edges (1 = chance). Known in top k: OmniPath edges among the k highest-ranked pairs (k = number of genes), with the number expected at random and a one-sided hypergeometric p (not corrected for 25 algorithms). Best-of-25 random: 95th percentile of the best AUPR x among 25 random rankings, the bar the top algorithm has to clear. Top-k make-up: known / reverse only / new / false / likely false (definitions on the page and in the script docstring).

## tRNA synthetases / integrated stress response

29 genes, 35 directed OmniPath edges among them. Knocked down and measured in Replogle (29): AARS1, ATF4, DARS1, EIF2B1, EIF2B2, EIF2B3, EIF2B4, EIF2B5, EIF2S1, EIF2S2, EIF2S3, EPRS1, FARSA, FARSB, GARS1, HARS1, IARS1, KARS1, LARS1, MARS1, NARS1, QARS1, RARS1, SARS1, TARS1, VARS1, WARS1, YARS1, CARS1.

**CellGemma predicted knockdowns** (28 genes, 34 OmniPath edges = 4.5% of ordered pairs, k = 28)

| # | algorithm | AUROC | AUPR x | known in top k (expected) | p | known / reverse / new / false / likely false |
|---|---|---|---|---|---|---|
| 1 | `by_chance` (baseline) | 0.49 | 1.68 | 1 (1.3) | 0.731 | 1 / 2 / 8 / 9 / 8 |
| 2 | `s2g` | 0.54 | 1.51 | 3 (1.3) | 0.126 | 3 / 0 / 4 / 9 / 12 |
| 3 | `nir` | 0.48 | 1.39 | 2 (1.3) | 0.362 | 2 / 0 / 6 / 8 / 12 |
| 4 | `score_vote` | 0.47 | 1.34 | 4 (1.3) | 0.032 | 4 / 0 / 7 / 10 / 7 |
| 5 | `grnboost` | 0.49 | 1.20 | 1 (1.3) | 0.731 | 1 / 0 / 8 / 9 / 10 |
| | best of 25 random, 95th pct | | 2.62 | 5 | | |
| | random pairs | 0.50 | 1.00 | 1.3 | | 1.3 / 0.5 / 7.3 / 8.7 / 10.3 |

**Replogle K562 measured knockdowns** (29 genes, 35 OmniPath edges = 4.3% of ordered pairs, k = 29)

| # | algorithm | AUROC | AUPR x | known in top k (expected) | p | known / reverse / new / false / likely false |
|---|---|---|---|---|---|---|
| 1 | `dmdgrn` | 0.52 | 1.88 | 3 (1.2) | 0.124 | 3 / 1 / 7 / 10 / 8 |
| 2 | `ridge_cv` | 0.50 | 1.79 | 5 (1.2) | 0.006 | 5 / 1 / 12 / 5 / 6 |
| 3 | `score_vote` | 0.57 | 1.56 | 3 (1.2) | 0.124 | 3 / 3 / 10 / 2 / 11 |
| 4 | `g2s` | 0.50 | 1.41 | 4 (1.2) | 0.032 | 4 / 2 / 7 / 5 / 11 |
| 5 | `fast` | 0.55 | 1.40 | 3 (1.2) | 0.124 | 3 / 1 / 11 / 3 / 11 |
| | best of 25 random, 95th pct | | 2.69 | 5 | | |
| | random pairs | 0.50 | 1.00 | 1.2 | | 1.2 / 0.5 / 10.0 / 6.8 / 10.5 |

**CellGemma predicted drug responses, A549 cells (tahoe decoder)** (29 genes, 7 OmniPath edges = 8.3% of ordered pairs, k = 29)

| # | algorithm | AUROC | AUPR x | known in top k (expected) | p | known / reverse / new / false / likely false |
|---|---|---|---|---|---|---|
| 1 | `arachne` | 0.58 | 4.65 | 4 (2.4) | 0.183 | 4 / 0 / 2 / 15 / 8 |
| 2 | `causalgrn` | 0.60 | 3.51 | 3 (2.4) | 0.458 | 3 / 0 / 3 / 12 / 11 |
| 3 | `deeprig` | 0.61 | 3.21 | 4 (2.4) | 0.183 | 4 / 0 / 5 / 13 / 7 |
| 4 | `cpa_lite` | 0.58 | 2.90 | 2 (2.4) | 0.770 | 2 / 0 / 5 / 12 / 10 |
| 5 | `cellbox` | 0.45 | 2.85 | 3 (2.4) | 0.458 | 3 / 0 / 4 / 11 / 11 |
| | best of 25 random, 95th pct | | 5.11 | 6 | | |
| | random pairs | 0.50 | 1.00 | 2.4 | | 2.4 / 0.0 / 4.1 / 13.1 / 9.3 |

**CellGemma predicted drug responses, K562 cells (k562 decoder)** (28 genes, 7 OmniPath edges = 8.6% of ordered pairs, k = 28)

| # | algorithm | AUROC | AUPR x | known in top k (expected) | p | known / reverse / new / false / likely false |
|---|---|---|---|---|---|---|
| 1 | `pearson` (baseline) | 0.54 | 3.59 | 3 (2.4) | 0.459 | 3 / 0 / 4 / 13 / 8 |
| 2 | `by_chance` (baseline) | 0.42 | 2.59 | 3 (2.4) | 0.459 | 3 / 0 / 7 / 10 / 8 |
| 3 | `cellbox` | 0.75 | 2.52 | 4 (2.4) | 0.183 | 4 / 0 / 6 / 9 / 9 |
| 4 | `gene_features` (baseline) | 0.57 | 2.02 | 2 (2.4) | 0.771 | 2 / 0 / 6 / 12 / 8 |
| 5 | `deeprig` | 0.49 | 2.00 | 3 (2.4) | 0.459 | 3 / 0 / 4 / 12 / 9 |
| | best of 25 random, 95th pct | | 5.44 | 6 | | |
| | random pairs | 0.50 | 1.00 | 2.4 | | 2.4 / 0.0 / 5.2 / 11.4 / 9.0 |

## NF-κB signalling

59 genes, 635 directed OmniPath edges among them. Knocked down and measured in Replogle (4): BCL2L1, CUL1, SKP1, UBE2N.

**CellGemma predicted knockdowns** (59 genes, 635 OmniPath edges = 18.6% of ordered pairs, k = 59)

| # | algorithm | AUROC | AUPR x | known in top k (expected) | p | known / reverse / new / false / likely false |
|---|---|---|---|---|---|---|
| 1 | `cpa_lite` | 0.52 | 1.17 | 24 (10.9) | 0.000 | 10 / 5 / 0 / 26 / 18 |
| 2 | `atlasshift` | 0.54 | 1.14 | 8 (10.9) | 0.881 | 8 / 9 / 0 / 0 / 42 |
| 3 | `sfinn` | 0.54 | 1.13 | 8 (10.9) | 0.881 | 8 / 9 / 0 / 0 / 42 |
| 4 | `notears` | 0.52 | 1.09 | 16 (10.9) | 0.067 | 10 / 15 / 0 / 10 / 24 |
| 5 | `nir` | 0.51 | 1.07 | 16 (10.9) | 0.067 | 14 / 6 / 0 / 4 / 35 |
| | best of 25 random, 95th pct | | 1.13 | 20 | | |
| | random pairs | 0.50 | 1.00 | 10.9 | | 8.5 / 6.1 / 0.0 / 4.8 / 39.7 |

**CellGemma predicted drug responses, A549 cells (tahoe decoder)** (59 genes, 106 OmniPath edges = 20.3% of ordered pairs, k = 59)

| # | algorithm | AUROC | AUPR x | known in top k (expected) | p | known / reverse / new / false / likely false |
|---|---|---|---|---|---|---|
| 1 | `fast` | 0.52 | 1.29 | 17 (12.0) | 0.064 | 17 / 6 / 0 / 5 / 31 |
| 2 | `by_chance` (baseline) | 0.53 | 1.17 | 14 (12.0) | 0.294 | 14 / 12 / 0 / 4 / 29 |
| 3 | `llc_mean` | 0.53 | 1.12 | 13 (12.0) | 0.419 | 13 / 5 / 0 / 7 / 34 |
| 4 | `arachne` | 0.50 | 1.12 | 14 (12.0) | 0.294 | 14 / 5 / 0 / 8 / 32 |
| 5 | `grnboost` | 0.51 | 1.08 | 14 (12.0) | 0.294 | 14 / 10 / 0 / 7 / 28 |
| | best of 25 random, 95th pct | | 1.36 | 20 | | |
| | random pairs | 0.50 | 1.00 | 12.0 | | 12.0 / 6.2 / 0.0 / 7.1 / 33.7 |

**CellGemma predicted drug responses, K562 cells (k562 decoder)** (59 genes, 106 OmniPath edges = 20.3% of ordered pairs, k = 59)

| # | algorithm | AUROC | AUPR x | known in top k (expected) | p | known / reverse / new / false / likely false |
|---|---|---|---|---|---|---|
| 1 | `vote` | 0.60 | 1.46 | 21 (12.0) | 0.003 | 21 / 6 / 0 / 0 / 32 |
| 2 | `s2g` | 0.54 | 1.33 | 21 (12.0) | 0.003 | 21 / 8 / 0 / 5 / 25 |
| 3 | `nir` | 0.58 | 1.19 | 13 (12.0) | 0.419 | 13 / 4 / 0 / 0 / 42 |
| 4 | `score_vote` | 0.55 | 1.18 | 15 (12.0) | 0.191 | 15 / 3 / 0 / 7 / 34 |
| 5 | `arachne` | 0.52 | 1.12 | 14 (12.0) | 0.294 | 14 / 6 / 0 / 8 / 31 |
| | best of 25 random, 95th pct | | 1.39 | 21 | | |
| | random pairs | 0.50 | 1.00 | 12.0 | | 12.0 / 6.2 / 0.0 / 7.1 / 33.7 |

## DNA damage response and repair

117 genes, 570 directed OmniPath edges among them. Knocked down and measured in Replogle (37): ATR, ATRIP, BARD1, BRCA1, BRCA2, BRIP1, CHEK1, CLSPN, DDB1, ERCC2, ERCC3, FEN1, H2AX, MAD2L2, PALB2, PCNA, RAD51, RAD51C, RAD51D, RBBP8, REV3L, RMI1, RNF168, RNF8, RPA1, RPA2, RPA3, TIMELESS, TIPIN, TOPBP1, WEE1, XAB2, XRCC1, XRCC2, XRCC3, XRCC5, XRCC6.

**CellGemma predicted knockdowns** (117 genes, 570 OmniPath edges = 4.2% of ordered pairs, k = 117)

| # | algorithm | AUROC | AUPR x | known in top k (expected) | p | known / reverse / new / false / likely false |
|---|---|---|---|---|---|---|
| 1 | `cpa_lite` | 0.52 | 1.14 | 11 (4.9) | 0.010 | 11 / 4 / 5 / 21 / 76 |
| 2 | `genie3` | 0.55 | 1.14 | 8 (4.9) | 0.119 | 7 / 3 / 0 / 32 / 75 |
| 3 | `deeprig` | 0.55 | 1.13 | 2 (4.9) | 0.960 | 2 / 1 / 0 / 18 / 96 |
| 4 | `mean_difference` | 0.54 | 1.11 | 7 (4.9) | 0.221 | 7 / 2 / 0 / 18 / 90 |
| 5 | `gene_features` (baseline) | 0.54 | 1.11 | 2 (4.9) | 0.960 | 2 / 4 / 0 / 19 / 92 |
| | best of 25 random, 95th pct | | 1.17 | 12 | | |
| | random pairs | 0.50 | 1.00 | 4.9 | | 4.8 / 2.8 / 0.3 / 21.4 / 87.7 |

**Replogle K562 measured knockdowns** (37 genes, 92 OmniPath edges = 6.9% of ordered pairs, k = 37)

| # | algorithm | AUROC | AUPR x | known in top k (expected) | p | known / reverse / new / false / likely false |
|---|---|---|---|---|---|---|
| 1 | `deeprig` | 0.61 | 1.39 | 3 (2.6) | 0.477 | 3 / 1 / 9 / 2 / 22 |
| 2 | `notears` | 0.58 | 1.30 | 1 (2.6) | 0.932 | 1 / 0 / 9 / 5 / 22 |
| 3 | `sfinn` | 0.60 | 1.30 | 3 (2.6) | 0.477 | 3 / 0 / 11 / 0 / 23 |
| 4 | `fast` | 0.53 | 1.27 | 5 (2.6) | 0.106 | 5 / 0 / 3 / 12 / 17 |
| 5 | `arachne` | 0.57 | 1.22 | 1 (2.6) | 0.932 | 1 / 0 / 7 / 19 / 10 |
| | best of 25 random, 95th pct | | 1.58 | 8 | | |
| | random pairs | 0.50 | 1.00 | 2.6 | | 2.5 / 0.5 / 0.7 / 22.4 / 10.9 |

**CellGemma predicted drug responses, A549 cells (tahoe decoder)** (117 genes, 192 OmniPath edges = 15.0% of ordered pairs, k = 117)

| # | algorithm | AUROC | AUPR x | known in top k (expected) | p | known / reverse / new / false / likely false |
|---|---|---|---|---|---|---|
| 1 | `ridge_cv` | 0.55 | 1.45 | 32 (17.6) | 0.000 | 32 / 8 / 0 / 10 / 67 |
| 2 | `cpa_lite` | 0.60 | 1.42 | 25 (17.6) | 0.035 | 25 / 8 / 1 / 15 / 68 |
| 3 | `g2s` | 0.56 | 1.40 | 40 (17.6) | 0.000 | 40 / 6 / 0 / 10 / 61 |
| 4 | `causalgrn` | 0.54 | 1.40 | 31 (17.6) | 0.001 | 31 / 3 / 0 / 10 / 73 |
| 5 | `llc_mean` | 0.55 | 1.33 | 28 (17.6) | 0.005 | 28 / 7 / 0 / 12 / 70 |
| | best of 25 random, 95th pct | | 1.29 | 29 | | |
| | random pairs | 0.50 | 1.00 | 17.6 | | 17.6 / 2.8 / 0.5 / 19.9 / 76.2 |

**CellGemma predicted drug responses, K562 cells (k562 decoder)** (117 genes, 192 OmniPath edges = 15.0% of ordered pairs, k = 117)

| # | algorithm | AUROC | AUPR x | known in top k (expected) | p | known / reverse / new / false / likely false |
|---|---|---|---|---|---|---|
| 1 | `cpa_lite` | 0.58 | 1.45 | 26 (17.6) | 0.019 | 26 / 4 / 0 / 16 / 71 |
| 2 | `notears` | 0.54 | 1.39 | 25 (17.6) | 0.035 | 25 / 3 / 0 / 13 / 76 |
| 3 | `causalgrn` | 0.56 | 1.31 | 23 (17.6) | 0.095 | 23 / 2 / 0 / 10 / 82 |
| 4 | `vote` | 0.57 | 1.22 | 24 (17.6) | 0.059 | 24 / 1 / 0 / 20 / 72 |
| 5 | `genie3` | 0.56 | 1.22 | 24 (17.6) | 0.059 | 24 / 5 / 0 / 14 / 74 |
| | best of 25 random, 95th pct | | 1.28 | 29 | | |
| | random pairs | 0.50 | 1.00 | 17.6 | | 17.6 / 2.8 / 0.2 / 20.4 / 76.1 |

## JAK-STAT signalling

54 genes, 688 directed OmniPath edges among them. Knocked down and measured in Replogle (8): BCL2L1, BCR, CRKL, GRB2, MCL1, MYC, PIAS4, STAT5A.

**CellGemma predicted knockdowns** (54 genes, 688 OmniPath edges = 24.0% of ordered pairs, k = 54)

| # | algorithm | AUROC | AUPR x | known in top k (expected) | p | known / reverse / new / false / likely false |
|---|---|---|---|---|---|---|
| 1 | `pearson` (baseline) | 0.57 | 1.19 | 19 (13.0) | 0.042 | 17 / 6 / 0 / 7 / 24 |
| 2 | `grnboost` | 0.54 | 1.16 | 22 (13.0) | 0.005 | 21 / 3 / 0 / 7 / 23 |
| 3 | `genie3` | 0.55 | 1.13 | 15 (13.0) | 0.306 | 15 / 6 / 0 / 5 / 28 |
| 4 | `netdeconv` | 0.53 | 1.10 | 15 (13.0) | 0.306 | 14 / 10 / 0 / 6 / 24 |
| 5 | `ridge_cv` | 0.54 | 1.09 | 12 (13.0) | 0.675 | 12 / 6 / 0 / 9 / 27 |
| | best of 25 random, 95th pct | | 1.11 | 22 | | |
| | random pairs | 0.50 | 1.00 | 13.0 | | 12.2 / 7.2 / 0.1 / 4.4 / 30.1 |

**Replogle K562 measured knockdowns** (8 genes, 12 OmniPath edges = 21.4% of ordered pairs, k = 8)

| # | algorithm | AUROC | AUPR x | known in top k (expected) | p | known / reverse / new / false / likely false |
|---|---|---|---|---|---|---|
| 1 | `cellbox` | 0.69 | 2.15 | 3 (1.7) | 0.224 | 3 / 0 / 0 / 2 / 3 |
| 2 | `score_vote` | 0.76 | 2.09 | 4 (1.7) | 0.055 | 3 / 1 / 0 / 2 / 2 |
| 3 | `llc_mean` | 0.57 | 1.93 | 3 (1.7) | 0.224 | 3 / 0 / 0 / 1 / 4 |
| 4 | `deeprig` | 0.58 | 1.90 | 3 (1.7) | 0.224 | 3 / 0 / 0 / 2 / 3 |
| 5 | `sfinn` | 0.52 | 1.79 | 3 (1.7) | 0.224 | 3 / 0 / 0 / 1 / 4 |
| | best of 25 random, 95th pct | | 2.51 | 5 | | |
| | random pairs | 0.50 | 1.00 | 1.7 | | 1.6 / 0.4 / 0.0 / 4.1 / 1.9 |

**CellGemma predicted drug responses, A549 cells (tahoe decoder)** (54 genes, 147 OmniPath edges = 30.8% of ordered pairs, k = 54)

| # | algorithm | AUROC | AUPR x | known in top k (expected) | p | known / reverse / new / false / likely false |
|---|---|---|---|---|---|---|
| 1 | `notears` | 0.64 | 1.40 | 25 (16.6) | 0.008 | 25 / 7 / 0 / 0 / 22 |
| 2 | `score_vote` | 0.60 | 1.32 | 26 (16.6) | 0.003 | 26 / 10 / 0 / 1 / 17 |
| 3 | `s2g` | 0.59 | 1.31 | 22 (16.6) | 0.066 | 22 / 14 / 0 / 3 / 15 |
| 4 | `vote` | 0.57 | 1.29 | 25 (16.6) | 0.008 | 25 / 12 / 0 / 1 / 16 |
| 5 | `gene_features` (baseline) | 0.57 | 1.27 | 25 (16.6) | 0.008 | 25 / 8 / 0 / 2 / 19 |
| | best of 25 random, 95th pct | | 1.25 | 26 | | |
| | random pairs | 0.50 | 1.00 | 16.6 | | 16.6 / 9.1 / 0.0 / 6.0 / 22.3 |

**CellGemma predicted drug responses, K562 cells (k562 decoder)** (54 genes, 147 OmniPath edges = 30.8% of ordered pairs, k = 54)

| # | algorithm | AUROC | AUPR x | known in top k (expected) | p | known / reverse / new / false / likely false |
|---|---|---|---|---|---|---|
| 1 | `nir` | 0.60 | 1.25 | 21 (16.6) | 0.115 | 21 / 12 / 0 / 2 / 19 |
| 2 | `s2g` | 0.59 | 1.22 | 23 (16.6) | 0.036 | 23 / 12 / 0 / 2 / 17 |
| 3 | `vote` | 0.59 | 1.19 | 21 (16.6) | 0.115 | 21 / 10 / 0 / 0 / 23 |
| 4 | `inspre` | 0.54 | 1.16 | 19 (16.6) | 0.277 | 19 / 11 / 0 / 4 / 20 |
| 5 | `by_chance` (baseline) | 0.52 | 1.15 | 23 (16.6) | 0.036 | 23 / 13 / 0 / 4 / 14 |
| | best of 25 random, 95th pct | | 1.28 | 26 | | |
| | random pairs | 0.50 | 1.00 | 16.6 | | 16.4 / 9.1 / 0.0 / 6.2 / 22.3 |

## Caveats

- Most OmniPath edges in these pathways are protein-level (phosphorylation, ubiquitination, binding) and need not change any mRNA; low recovery is expected even from perfect expression data.
- OmniPath is dense in NF-kB and JAK-STAT (19% and 24% of ordered pairs), so 'known' edges come up by chance too; compare with the random rows.
- CellGemma's prompts list the STRING partners of each knocked-down gene, so edges recovered from its predictions can be recall of those lists (share 'in prompt' on the page).
- 'New' means not in OmniPath and supported by the measured knockdown (|z| >= 3, also after removing the gene's average response to all knockdowns); it can be indirect through genes outside the set.
- K562 is unstimulated: NF-kB and JAK-STAT signalling is largely inactive. Per-algorithm p values are not corrected for the 25 algorithms.
