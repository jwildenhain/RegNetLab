# Edge-level view of the CellGemma pathway analysis: what the network re-engineering recovered

Generated 2026-12-07 by `scripts/cellgemma_edge_recovery.py` from `docs/results/cellgemma_pathways.json` (all numbers: `cellgemma_edge_recovery.json`). The 22 non-baseline algorithms were refitted on every knockdown matrix (3 seeds for the two stochastic ones); the **consensus** of a pair is its mean percentile over them. Truth = OmniPath edges regulator -> target between the set's genes. Lift = average precision / share of true pairs (1 = chance). p values come from 2000 draws that permute the gene identities of the OmniPath edges (degree structure kept); "recovered" = a true edge among the top 5 % of pairs by consensus.

## 1. Overall: how well did the re-engineering work per pathway

| pathway | data | genes | true edges (share of pairs) | median lift of 22 | best lift | consensus lift (p) | consensus AUROC (p) | hubness-only baseline lift | true edges in the top 5 % (expected by chance, 95th pct) |
|---|---|---|---|---|---|---|---|---|---|
| tRNA synthetases / integrated stress response | CellGemma | 28 | 34 (4.5 %) | 1.07 | 2.53 | 0.92 (0.742) | 0.470 (0.606) | 0.85 | 1 of 34 (1.7, 5) |
| tRNA synthetases / integrated stress response | measured (Replogle) | 29 | 35 (4.3 %) | 1.13 | 2.78 | 0.86 (0.879) | 0.453 (0.756) | 0.93 | 0 of 35 (1.8, 5) |
| NF-κB signalling | CellGemma | 59 | 635 (18.6 %) | 0.94 | 1.12 | 0.96 (0.694) | 0.468 (0.774) | 0.90 | 33 of 635 (31.6, 45) |
| DNA damage response and repair | CellGemma | 117 | 570 (4.2 %) | 1.23 | 2.89 | 1.22 (0.070) | 0.546 (0.138) | 1.16 | 38 of 570 (28.4, 43) |
| DNA damage response and repair | measured (Replogle) | 37 | 92 (6.9 %) | 1.26 | 2.47 | 1.47 (0.021) | 0.596 (0.010) | 1.18 | 4 of 92 (4.7, 8) |
| JAK-STAT signalling | CellGemma | 54 | 688 (24.0 %) | 0.97 | 1.11 | 1.04 (0.366) | 0.508 (0.433) | 1.03 | 41 of 688 (34.6, 47) |
| JAK-STAT signalling | measured (Replogle) | 8 | 12 (21.4 %) | 1.50 | 2.14 | 1.46 (0.263) | 0.574 (0.280) | 0.99 | 1 of 12 (0.6, 2) |

## 2. Subsets of pairs: where is the consensus better than chance

Pre-set subsets (regulator's own measured knockdown, CellGemma listing the own gene as lowered, prompt circularity, hubs). Lift is computed inside the subset and compared with a within-subset label shuffle. 46 subset tests were run, so the Bonferroni bar is p < 0.0011; an unmarked p is exploratory.

| pathway | data | subset | pairs | true | consensus lift | p | hubness-only baseline lift |
|---|---|---|---|---|---|---|---|
| tRNA synthetases / integrated stress response | cellgemma | regulator's own knockdown measured and strong (z <= -3) | 756 | 34 | 0.92 | 0.8566 | 0.85 |
| tRNA synthetases / integrated stress response | cellgemma | regulator's own gene listed as lowered by CellGemma | 756 | 34 | 0.92 | 0.8681 | 0.85 |
| tRNA synthetases / integrated stress response | cellgemma | pair named in the prompt (STRING partner sentence) | 247 | 30 | 0.91 | 0.8791 | 0.83 |
| tRNA synthetases / integrated stress response | cellgemma | regulator is a hub (top third by OmniPath out-degree) | 756 | 34 | 0.92 | 0.8721 | 0.85 |
| tRNA synthetases / integrated stress response | cellgemma | target gene measured in Replogle | 756 | 34 | 0.92 | 0.8691 | 0.85 |
| tRNA synthetases / integrated stress response | measured | regulator's own knockdown measured and strong (z <= -3) | 812 | 35 | 0.86 | 0.9440 | 0.93 |
| tRNA synthetases / integrated stress response | measured | regulator's own gene listed as lowered by CellGemma | 812 | 35 | 0.86 | 0.9470 | 0.93 |
| tRNA synthetases / integrated stress response | measured | pair named in the prompt (STRING partner sentence) | 258 | 30 | 0.83 | 0.9635 | 0.90 |
| tRNA synthetases / integrated stress response | measured | pair not named in the prompt | 554 | 5 | 1.42 | 0.4798 | 2.56 |
| tRNA synthetases / integrated stress response | measured | regulator is a hub (top third by OmniPath out-degree) | 812 | 35 | 0.86 | 0.9410 | 0.93 |
| tRNA synthetases / integrated stress response | measured | target gene measured in Replogle | 812 | 35 | 0.86 | 0.9435 | 0.93 |
| NF-κB signalling | cellgemma | regulator's own knockdown measured and strong (z <= -3) | 232 | 21 | 1.33 | 0.2949 | 2.52 |
| NF-κB signalling | cellgemma | regulator's own knockdown not strong or not measured | 3190 | 614 | 0.96 | 0.9050 | 0.89 |
| NF-κB signalling | cellgemma | regulator's own gene listed as lowered by CellGemma | 290 | 23 | 1.36 | 0.2714 | 1.68 |
| NF-κB signalling | cellgemma | regulator's own gene not listed as lowered | 3132 | 612 | 0.96 | 0.8956 | 0.89 |
| NF-κB signalling | cellgemma | pair named in the prompt (STRING partner sentence) | 580 | 275 | 0.97 | 0.8436 | 0.89 |
| NF-κB signalling | cellgemma | pair not named in the prompt | 2842 | 360 | 0.97 | 0.8081 | 0.97 |
| NF-κB signalling | cellgemma | regulator is a hub (top third by OmniPath out-degree) | 1160 | 452 | 1.07 | 0.0420 | 0.91 |
| NF-κB signalling | cellgemma | target gene measured in Replogle | 232 | 13 | 0.93 | 0.8386 | 2.65 |
| DNA damage response and repair | cellgemma | regulator's own knockdown measured and strong (z <= -3) | 4176 | 208 | 1.11 | 0.1449 | 1.17 |
| DNA damage response and repair | cellgemma | regulator's own knockdown not strong or not measured | 9396 | 362 | 1.30 | 0.0005 **(passes Bonferroni)** | 1.17 |
| DNA damage response and repair | cellgemma | regulator's own gene listed as lowered by CellGemma | 4292 | 214 | 1.11 | 0.1499 | 1.16 |
| DNA damage response and repair | cellgemma | regulator's own gene not listed as lowered | 9280 | 356 | 1.31 | 0.0010 **(passes Bonferroni)** | 1.18 |
| DNA damage response and repair | cellgemma | pair named in the prompt (STRING partner sentence) | 1356 | 267 | 1.12 | 0.0445 | 1.03 |
| DNA damage response and repair | cellgemma | pair not named in the prompt | 12216 | 303 | 1.14 | 0.0655 | 1.25 |
| DNA damage response and repair | cellgemma | regulator is a hub (top third by OmniPath out-degree) | 5336 | 493 | 1.10 | 0.0360 | 1.16 |
| DNA damage response and repair | cellgemma | target gene measured in Replogle | 4292 | 203 | 1.53 | 0.0005 **(passes Bonferroni)** | 1.29 |
| DNA damage response and repair | measured | regulator's own knockdown measured and strong (z <= -3) | 1296 | 90 | 1.44 | 0.0120 | 1.20 |
| DNA damage response and repair | measured | regulator's own gene listed as lowered by CellGemma | 1332 | 92 | 1.47 | 0.0080 | 1.18 |
| DNA damage response and repair | measured | pair named in the prompt (STRING partner sentence) | 187 | 45 | 1.54 | 0.0090 | 1.24 |
| DNA damage response and repair | measured | pair not named in the prompt | 1145 | 47 | 1.45 | 0.0915 | 1.31 |
| DNA damage response and repair | measured | regulator is a hub (top third by OmniPath out-degree) | 504 | 73 | 1.31 | 0.0530 | 1.09 |
| DNA damage response and repair | measured | target gene measured in Replogle | 1332 | 92 | 1.47 | 0.0045 | 1.18 |
| JAK-STAT signalling | cellgemma | regulator's own knockdown measured and strong (z <= -3) | 212 | 30 | 1.70 | 0.0270 | 2.44 |
| JAK-STAT signalling | cellgemma | regulator's own knockdown not strong or not measured | 2650 | 658 | 1.02 | 0.3268 | 0.99 |
| JAK-STAT signalling | cellgemma | regulator's own gene listed as lowered by CellGemma | 477 | 73 | 1.29 | 0.0500 | 1.68 |
| JAK-STAT signalling | cellgemma | regulator's own gene not listed as lowered | 2385 | 615 | 1.02 | 0.4048 | 0.98 |
| JAK-STAT signalling | cellgemma | pair named in the prompt (STRING partner sentence) | 364 | 233 | 0.98 | 0.8081 | 1.01 |
| JAK-STAT signalling | cellgemma | pair not named in the prompt | 2498 | 455 | 1.08 | 0.0765 | 1.06 |
| JAK-STAT signalling | cellgemma | regulator is a hub (top third by OmniPath out-degree) | 954 | 407 | 1.00 | 0.6162 | 0.99 |
| JAK-STAT signalling | cellgemma | target gene measured in Replogle | 424 | 103 | 1.25 | 0.0195 | 1.28 |
| JAK-STAT signalling | measured | regulator's own knockdown not strong or not measured | 28 | 8 | 1.58 | 0.1839 | 1.40 |
| JAK-STAT signalling | measured | regulator's own gene listed as lowered by CellGemma | 56 | 12 | 1.46 | 0.2214 | 0.99 |
| JAK-STAT signalling | measured | pair not named in the prompt | 49 | 8 | 1.76 | 0.1989 | 1.01 |
| JAK-STAT signalling | measured | regulator is a hub (top third by OmniPath out-degree) | 21 | 10 | 1.03 | 0.6492 | 0.89 |
| JAK-STAT signalling | measured | target gene measured in Replogle | 56 | 12 | 1.46 | 0.2379 | 0.99 |

The hubness-only baseline (`gene_features`) ranks pairs by how active the two genes are overall and knows nothing about the pair; a subset whose consensus lift is not above it is explained by hub genes, not by pair-specific prediction.

Share of the true edges that were named in the prompt (STRING partner sentences), all against the recovered ones:

| pathway | data | named, all true edges | named, recovered edges |
|---|---|---|---|
| tRNA synthetases / integrated stress response | cellgemma | 88 % | 0 % |
| NF-κB signalling | cellgemma | 43 % | 58 % |
| DNA damage response and repair | cellgemma | 47 % | 60 % |
| JAK-STAT signalling | cellgemma | 34 % | 32 % |

## 3. Kinds of true edge: are some recovered more often than others

Share of the true edges of a kind that fall in the top 5 % by consensus, against the number expected from the permutation null.

| pathway | data | kind of true edge | edges | recovered | expected |
|---|---|---|---|---|---|
| tRNA synthetases / integrated stress response | cellgemma | signalling edge | 31 | 1 (3 %) | 1.6 |
| tRNA synthetases / integrated stress response | cellgemma | activating edge | 28 | 1 (4 %) | 1.4 |
| tRNA synthetases / integrated stress response | cellgemma | edge with >= 3 OmniPath sources | 23 | 0 (0 %) | 1.1 |
| tRNA synthetases / integrated stress response | measured | signalling edge | 31 | 0 (0 %) | 1.6 |
| tRNA synthetases / integrated stress response | measured | activating edge | 29 | 0 (0 %) | 1.4 |
| tRNA synthetases / integrated stress response | measured | edge with >= 3 OmniPath sources | 24 | 0 (0 %) | 1.2 |
| NF-κB signalling | cellgemma | transcription-factor target edge | 203 | 15 (7 %) | 10.2 |
| NF-κB signalling | cellgemma | signalling edge | 464 | 20 (4 %) | 23.2 |
| NF-κB signalling | cellgemma | activating edge | 418 | 20 (5 %) | 21.1 |
| NF-κB signalling | cellgemma | inhibiting edge | 135 | 9 (7 %) | 6.7 |
| NF-κB signalling | cellgemma | edge with >= 3 OmniPath sources | 375 | 25 (7 %) | 18.5 |
| DNA damage response and repair | cellgemma | transcription-factor target edge | 50 | 2 (4 %) | 2.5 |
| DNA damage response and repair | cellgemma | signalling edge | 542 | 37 (7 %) | 26.9 |
| DNA damage response and repair | cellgemma | activating edge | 368 | 21 (6 %) | 18.5 |
| DNA damage response and repair | cellgemma | inhibiting edge | 153 | 14 (9 %) | 7.7 |
| DNA damage response and repair | cellgemma | edge with >= 3 OmniPath sources | 309 | 26 (8 %) | 15.4 |
| DNA damage response and repair | measured | signalling edge | 90 | 4 (4 %) | 4.5 |
| DNA damage response and repair | measured | activating edge | 63 | 2 (3 %) | 3.2 |
| DNA damage response and repair | measured | inhibiting edge | 22 | 2 (9 %) | 1.1 |
| DNA damage response and repair | measured | edge with >= 3 OmniPath sources | 50 | 1 (2 %) | 2.5 |
| JAK-STAT signalling | cellgemma | transcription-factor target edge | 119 | 10 (8 %) | 6.0 |
| JAK-STAT signalling | cellgemma | signalling edge | 621 | 37 (6 %) | 30.8 |
| JAK-STAT signalling | cellgemma | activating edge | 381 | 19 (5 %) | 18.9 |
| JAK-STAT signalling | cellgemma | inhibiting edge | 150 | 9 (6 %) | 7.6 |
| JAK-STAT signalling | cellgemma | edge with >= 3 OmniPath sources | 360 | 19 (5 %) | 18.1 |
| JAK-STAT signalling | measured | transcription-factor target edge | 5 | 0 (0 %) | 0.3 |
| JAK-STAT signalling | measured | signalling edge | 8 | 1 (12 %) | 0.4 |
| JAK-STAT signalling | measured | activating edge | 7 | 0 (0 %) | 0.4 |
| JAK-STAT signalling | measured | edge with >= 3 OmniPath sources | 8 | 0 (0 %) | 0.4 |

## 4. The best-ranked true edges

The 15 true edges with the highest consensus percentile per pathway and data source, so the reader can see what, if anything, stands out. Picking the top of a list after the fact always shows high values; the test of whether there are more of them than chance is in section 1 ("in the top 5 %" against the 95th percentile of the null).

**tRNA synthetases / integrated stress response, CellGemma** (top 5 % of 756 pairs = 38 pairs)

| regulator -> target | consensus percentile | in the top 5 % | named in the prompt | regulator's measured own-knockdown z |
|---|---|---|---|---|
| EIF2S1 -> ATF4 | 0.708 | yes | no | -10.87 |
| EIF2S1 -> EIF2B3 | 0.674 | no | yes | -10.87 |
| EIF2B5 -> EIF2S1 | 0.656 | no | yes | -6.18 |
| EIF2B3 -> EIF2S1 | 0.617 | no | yes | -9.44 |
| EIF2B4 -> EIF2B3 | 0.578 | no | yes | -4.85 |
| EIF2S1 -> EIF2B5 | 0.578 | no | yes | -10.87 |
| EIF2B2 -> EIF2S3 | 0.578 | no | yes | -4.7 |
| EIF2B2 -> EIF2B3 | 0.553 | no | yes | -4.7 |
| EIF2B5 -> EIF2B3 | 0.549 | no | yes | -6.18 |
| EIF2B2 -> EIF2S1 | 0.547 | no | yes | -4.7 |
| EIF2B1 -> EIF2B3 | 0.546 | no | yes | -8.75 |
| EIF2B4 -> EIF2S1 | 0.545 | no | yes | -4.85 |
| EIF2B1 -> EIF2S3 | 0.545 | no | yes | -8.75 |
| EIF2B4 -> EIF2S3 | 0.533 | no | yes | -4.85 |
| EIF2B1 -> EIF2B5 | 0.521 | no | yes | -8.75 |

**tRNA synthetases / integrated stress response, measured** (top 5 % of 812 pairs = 41 pairs)

| regulator -> target | consensus percentile | in the top 5 % | named in the prompt | regulator's measured own-knockdown z |
|---|---|---|---|---|
| EIF2B2 -> EIF2S1 | 0.609 | no | yes | -4.7 |
| EIF2B5 -> EIF2S1 | 0.602 | no | yes | -6.18 |
| ATF4 -> CARS1 | 0.589 | no | no | -8.51 |
| EIF2B4 -> EIF2S2 | 0.573 | no | yes | -4.85 |
| EIF2B5 -> EIF2B3 | 0.570 | no | yes | -6.18 |
| EIF2B4 -> EIF2B3 | 0.550 | no | yes | -4.85 |
| EIF2S1 -> ATF4 | 0.544 | no | no | -10.87 |
| ATF4 -> IARS1 | 0.534 | no | no | -8.51 |
| EIF2B1 -> EIF2S3 | 0.531 | no | yes | -8.75 |
| EIF2B1 -> EIF2B4 | 0.530 | no | yes | -8.75 |
| ATF4 -> LARS1 | 0.525 | no | no | -8.51 |
| EIF2S1 -> EIF2B3 | 0.523 | no | yes | -10.87 |
| EIF2B1 -> EIF2S2 | 0.521 | no | yes | -8.75 |
| EIF2B4 -> EIF2S3 | 0.510 | no | yes | -4.85 |
| EIF2S1 -> EIF2B2 | 0.508 | no | yes | -10.87 |

**NF-κB signalling, CellGemma** (top 5 % of 3422 pairs = 171 pairs)

| regulator -> target | consensus percentile | in the top 5 % | named in the prompt | regulator's measured own-knockdown z |
|---|---|---|---|---|
| RELB -> BCL3 | 0.840 | yes | yes |  |
| MAP3K7 -> NFKB1 | 0.777 | yes | no |  |
| MAP3K7 -> IKBKG | 0.772 | yes | yes |  |
| NFKB2 -> NFKBIZ | 0.761 | yes | yes |  |
| NFKBIA -> NFKB1 | 0.745 | yes | yes |  |
| TBK1 -> TRAF2 | 0.744 | yes | yes |  |
| NFKB2 -> RELB | 0.733 | yes | yes |  |
| RELB -> NFKB2 | 0.730 | yes | yes |  |
| CFLAR -> CASP8 | 0.720 | yes | yes |  |
| NFKB2 -> NFKBID | 0.719 | yes | yes |  |
| NFKB2 -> NFKB1 | 0.717 | yes | yes |  |
| NFKB1 -> MAP3K7 | 0.710 | yes | no |  |
| NFKB2 -> XIAP | 0.709 | yes | no |  |
| NFKB2 -> CFLAR | 0.708 | yes | no |  |
| IKBKB -> TNFRSF1A | 0.705 | yes | yes |  |

**DNA damage response and repair, CellGemma** (top 5 % of 13572 pairs = 679 pairs)

| regulator -> target | consensus percentile | in the top 5 % | named in the prompt | regulator's measured own-knockdown z |
|---|---|---|---|---|
| PRKDC -> XRCC5 | 0.851 | yes | yes |  |
| BRCA1 -> NTHL1 | 0.790 | yes | no | -8.17 |
| CHEK2 -> BRCA2 | 0.775 | yes | yes |  |
| ATM -> PRKDC | 0.769 | yes | no |  |
| RAD18 -> PCNA | 0.768 | yes | yes |  |
| WRN -> PRKDC | 0.762 | yes | yes |  |
| GADD45A -> PCNA | 0.760 | yes | yes |  |
| ATM -> CDC25A | 0.760 | yes | no |  |
| RAD51C -> H2AX | 0.759 | yes | no | -8.64 |
| XRCC5 -> PRKDC | 0.750 | yes | yes | -18.2 |
| USP1 -> PCNA | 0.750 | yes | yes |  |
| ATM -> H2AX | 0.744 | yes | yes |  |
| BRIP1 -> BRCA1 | 0.741 | yes | yes | -5.21 |
| CDKN1A -> PCNA | 0.738 | yes | yes |  |
| CHEK2 -> MDM4 | 0.730 | yes | no |  |

**DNA damage response and repair, measured** (top 5 % of 1332 pairs = 67 pairs)

| regulator -> target | consensus percentile | in the top 5 % | named in the prompt | regulator's measured own-knockdown z |
|---|---|---|---|---|
| RPA2 -> CHEK1 | 0.814 | yes | no | -9.43 |
| BRIP1 -> TOPBP1 | 0.807 | yes | yes | -5.21 |
| ATR -> XRCC2 | 0.784 | yes | no | -6.08 |
| BRIP1 -> BRCA1 | 0.760 | yes | yes | -5.21 |
| WEE1 -> RPA2 | 0.694 | no | no | -2.59 |
| PCNA -> CHEK1 | 0.692 | no | no | -9.49 |
| ATR -> BRCA1 | 0.689 | no | yes | -6.08 |
| BRCA2 -> RAD51 | 0.689 | no | yes | -6.68 |
| PCNA -> FEN1 | 0.687 | no | yes | -9.49 |
| TOPBP1 -> ATRIP | 0.679 | no | yes | -6.82 |
| ATRIP -> CLSPN | 0.676 | no | yes | -4.17 |
| TIMELESS -> TIPIN | 0.670 | no | yes | -6.88 |
| BRCA1 -> RAD51 | 0.660 | no | no | -8.17 |
| ATR -> BRCA2 | 0.656 | no | no | -6.08 |
| ATRIP -> TOPBP1 | 0.654 | no | yes | -4.17 |

**JAK-STAT signalling, CellGemma** (top 5 % of 2862 pairs = 143 pairs)

| regulator -> target | consensus percentile | in the top 5 % | named in the prompt | regulator's measured own-knockdown z |
|---|---|---|---|---|
| LYN -> CRKL | 0.877 | yes | no |  |
| STAT1 -> SOCS2 | 0.773 | yes | no |  |
| STAT5A -> PIM1 | 0.772 | yes | no | -6.17 |
| STAT5A -> MYC | 0.766 | yes | no | -6.17 |
| CISH -> STAT5A | 0.758 | yes | yes |  |
| PIK3CA -> MYC | 0.758 | yes | no |  |
| STAT3 -> PIM1 | 0.750 | yes | no |  |
| PTPN6 -> IFNGR2 | 0.750 | yes | no |  |
| IFNAR1 -> IFNGR1 | 0.746 | yes | yes |  |
| STAT5A -> SOCS2 | 0.745 | yes | no | -6.17 |
| PIK3CA -> PTPN11 | 0.744 | yes | yes |  |
| STAT1 -> MYC | 0.743 | yes | no |  |
| LEPR -> JAK1 | 0.740 | yes | no |  |
| SOCS1 -> IL6ST | 0.739 | yes | no |  |
| JAK1 -> SOCS1 | 0.735 | yes | yes |  |

**JAK-STAT signalling, measured** (top 5 % of 56 pairs = 3 pairs)

| regulator -> target | consensus percentile | in the top 5 % | named in the prompt | regulator's measured own-knockdown z |
|---|---|---|---|---|
| PIAS4 -> STAT5A | 0.788 | yes | no | -1.72 |
| MYC -> BCL2L1 | 0.752 | no | no | -2.41 |
| BCR -> GRB2 | 0.703 | no | yes | -1.34 |
| MYC -> BCR | 0.593 | no | no | -2.41 |
| STAT5A -> BCR | 0.535 | no | no | -6.17 |
| BCR -> MYC | 0.520 | no | no | -1.34 |
| STAT5A -> MYC | 0.482 | no | no | -6.17 |
| MYC -> PIAS4 | 0.472 | no | no | -2.41 |
| STAT5A -> BCL2L1 | 0.469 | no | no | -6.17 |
| BCR -> CRKL | 0.367 | no | yes | -1.34 |
| CRKL -> BCR | 0.332 | no | yes | -10.78 |
| BCR -> STAT5A | 0.326 | no | yes | -1.34 |

## Limits

- Truth is OmniPath, mostly protein-level and incomplete; a miss is not a false prediction, and a hit is not proof that the model knows the mechanism.
- The consensus averages algorithms that share inputs and often agree; its p value is against a gene-identity permutation, not against an independent replicate. There is no independent replicate of the CellGemma matrices (one control cell per knockdown).
- Subsets overlap and were tested together; only the Bonferroni-passing ones are claimed. Edge lists in section 4 are descriptive.
- Stress-regulator, CAR T and GPNMB results (partial or curated screens) are not re-fitted here; their summaries are in `CELLGEMMA_PATHWAYS_FINDINGS.md` results 7 and 9.
