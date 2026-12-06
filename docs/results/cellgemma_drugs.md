# CellGemma drug responses as perturbations

Generated 2026-12-06 by `scripts/score_cellgemma_drugs.py` from the drug runs of `pilot_drugs.py` (drug name, SMILES, 0.5 uM; control cells of A549 for the tahoe decoder, K562 for the k562 decoder) and the curated table `examples/cellgemma_pathways/pathway_drugs.tsv`. Interactive version: the *Drugs as perturbations* tab of [cellgemma_pathways.html](cellgemma_pathways.html).

## Runs

| decoder | drugs | cells | median genes listed | share hitting the 8,192-token limit | median pairwise Spearman between drugs (raw) |
|---|---|---|---|---|---|
| A549 cells, tahoe decoder | 39 | 2 | 1246 | 40% | 0.861 |
| K562 cells, k562 decoder | 39 | 1 | 870 | 26% | 0.824 |

A high pairwise Spearman means the model gives nearly the same response to every drug (a generic drug response), which retrieval cannot see through.

## Does the predicted drug response look like knocking down the drug's target?

Rank of the best-matching true target among the candidate genes of the pathway (Spearman of the drug response with each candidate's knockdown response, over the other genes of the pathway; targets and the candidate itself left out; profiles centred on the mean of their kind). Mean normalised rank: 0.5 = chance for one target, 0 = always first. p = share of 20,000 random target sets of the same sizes with a mean at least as good.

| pathway | drug response | compared with | drugs | mean rank | random | p | ranked 1st / top 3 |
|---|---|---|---|---|---|---|---|
| tRNA synthetases / integrated stress response | A549 cells, tahoe decoder | CellGemma-predicted knockdown (K562 decoder) | 3 | 0.411 | 0.384 | 0.5854 | 0 / 1 |
| tRNA synthetases / integrated stress response | A549 cells, tahoe decoder | Replogle K562 measured knockdown | 3 | 0.489 | 0.386 | 0.7625 | 0 / 0 |
| tRNA synthetases / integrated stress response | K562 cells, k562 decoder | CellGemma-predicted knockdown (K562 decoder) | 3 | 0.327 | 0.385 | 0.3662 | 1 / 1 |
| tRNA synthetases / integrated stress response | K562 cells, k562 decoder | Replogle K562 measured knockdown | 3 | 0.282 | 0.387 | 0.2543 | 0 / 0 |
| NF-κB signalling | A549 cells, tahoe decoder | CellGemma-predicted knockdown (K562 decoder) | 13 | 0.503 | 0.442 | 0.7910 | 0 / 0 |
| NF-κB signalling | A549 cells, tahoe decoder | Replogle K562 measured knockdown | 3 | 0.300 | 0.501 | 0.1602 | 1 / 3 |
| NF-κB signalling | K562 cells, k562 decoder | CellGemma-predicted knockdown (K562 decoder) | 13 | 0.548 | 0.441 | 0.9197 | 0 / 0 |
| NF-κB signalling | K562 cells, k562 decoder | Replogle K562 measured knockdown | 3 | 0.500 | 0.500 | 0.5759 | 1 / 2 |
| DNA damage response and repair | A549 cells, tahoe decoder | CellGemma-predicted knockdown (K562 decoder) | 13 | 0.612 | 0.500 | 0.9167 | 0 / 0 |
| DNA damage response and repair | A549 cells, tahoe decoder | Replogle K562 measured knockdown | 5 | 0.397 | 0.500 | 0.2219 | 0 / 0 |
| DNA damage response and repair | K562 cells, k562 decoder | CellGemma-predicted knockdown (K562 decoder) | 13 | 0.587 | 0.500 | 0.8613 | 0 / 0 |
| DNA damage response and repair | K562 cells, k562 decoder | Replogle K562 measured knockdown | 5 | 0.500 | 0.500 | 0.5093 | 0 / 2 |
| JAK-STAT signalling | A549 cells, tahoe decoder | CellGemma-predicted knockdown (K562 decoder) | 13 | 0.335 | 0.424 | 0.1149 | 1 / 1 |
| JAK-STAT signalling | A549 cells, tahoe decoder | Replogle K562 measured knockdown | 5 | 0.633 | 0.501 | 0.8621 | 1 / 1 |
| JAK-STAT signalling | K562 cells, k562 decoder | CellGemma-predicted knockdown (K562 decoder) | 13 | 0.360 | 0.423 | 0.1932 | 1 / 2 |
| JAK-STAT signalling | K562 cells, k562 decoder | Replogle K562 measured knockdown | 5 | 0.522 | 0.500 | 0.5972 | 1 / 2 |

Per drug (rank / candidates; `-` = not testable):

| drug | pathway | target | tahoe: vs cellgemma | tahoe: vs measured | k562: vs cellgemma | k562: vs measured |
|---|---|---|---|---|---|---|
| halofuginone | trna | EPRS1 | 20/28 | 17/29 | 10/28 | 4/29 |
| borrelidin | trna | TARS1 | 14/28 | 20/29 | 18/28 | 14/29 |
| ISRIB | trna | EIF2B1, EIF2B2, EIF2B3, EIF2B4, EIF2B5 | 2/28 | 7/29 | 1/28 | 8/29 |
| TPCA-1 | nfkb | IKBKB | 50/59 | - | 15/59 | - |
| BMS-345541 | nfkb | IKBKB | 32/59 | - | 40/59 | - |
| amlexanox | nfkb | TBK1, IKBKE | 26/59 | - | 41/59 | - |
| BX795 | nfkb | TBK1, IKBKE | 5/59 | - | 38/59 | - |
| takinib | nfkb | MAP3K7 | 59/59 | - | 59/59 | - |
| pevonedistat | nfkb | CUL1 | 53/59 | 3/5 | 27/59 | 5/5 |
| birinapant | nfkb | BIRC2, BIRC3 | 20/59 | - | 30/59 | - |
| LCL161 | nfkb | BIRC2, BIRC3, XIAP | 5/59 | - | 36/59 | - |
| navitoclax | nfkb | BCL2L1 | 35/59 | 1/5 | 17/59 | 1/5 |
| A-1331852 | nfkb | BCL2L1 | 39/59 | 2/5 | 20/59 | 3/5 |
| necrostatin-1s | nfkb | RIPK1 | 31/59 | - | 36/59 | - |
| zimlovisertib | nfkb | IRAK4 | 28/59 | - | 32/59 | - |
| enzastaurin | nfkb | PRKCB | 9/59 | - | 36/59 | - |
| pevonedistat | ddr | CUL4A | 100/117 | - | 88/117 | - |
| olaparib | ddr | PARP1 | 97/117 | - | 83/117 | - |
| talazoparib | ddr | PARP1 | 54/117 | - | 100/117 | - |
| ceralasertib | ddr | ATR | 52/117 | 7/37 | 55/117 | 2/37 |
| berzosertib | ddr | ATR | 26/117 | 16/37 | 63/117 | 2/37 |
| prexasertib | ddr | CHEK1 | 52/117 | 29/37 | 96/117 | 32/37 |
| adavosertib | ddr | WEE1 | 88/117 | 9/37 | 21/117 | 33/37 |
| AZD0156 | ddr | ATM | 105/117 | - | 56/117 | - |
| peposertib | ddr | PRKDC | 84/117 | - | 23/117 | - |
| nutlin-3a | ddr | MDM2 | 9/117 | - | 72/117 | - |
| mirin | ddr | MRE11 | 89/117 | - | 58/117 | - |
| B02 | ddr | RAD51 | 88/117 | 15/37 | 79/117 | 26/37 |
| ML323 | ddr | USP1 | 94/117 | - | 106/117 | - |
| navitoclax | jakstat | BCL2L1 | 15/54 | 7/9 | 9/54 | 1/9 |
| A-1331852 | jakstat | BCL2L1 | 45/54 | 1/9 | 5/54 | 5/9 |
| ruxolitinib | jakstat | JAK1, JAK2 | 6/54 | - | 31/54 | - |
| tofacitinib | jakstat | JAK1, JAK3 | 10/54 | - | 24/54 | - |
| fedratinib | jakstat | JAK2 | 39/54 | - | 27/54 | - |
| baricitinib | jakstat | JAK1, JAK2 | 6/54 | - | 31/54 | - |
| deucravacitinib | jakstat | TYK2 | 31/54 | - | 41/54 | - |
| ritlecitinib | jakstat | JAK3 | 27/54 | - | 33/54 | - |
| imatinib | jakstat | ABL1, BCR | 5/54 | 9/9 | 19/54 | 9/9 |
| dasatinib | jakstat | ABL1, BCR, LCK, LYN | 5/54 | 9/9 | 2/54 | 3/9 |
| S63845 | jakstat | MCL1 | 39/54 | 5/9 | 17/54 | 8/9 |
| alpelisib | jakstat | PIK3CA | 13/54 | - | 1/54 | - |
| capivasertib | jakstat | AKT1 | 1/54 | - | 19/54 | - |

## Network inference from the drug perturbations (partial screens)

Each drug acts on the first of its targets that lies in the pathway; the drugged genes are the perturbed genes of a partial screen and the whole pathway is the response. Only pairs with a drugged regulator are ranked (k = number of genes of the pathway). 'Shuffled' repeats the fit with each drug attributed to a random gene of the pathway with a similar number of OmniPath targets (degree-matched; the real targets are excluded): best algorithm per shuffle other than the three baselines (by_chance, gene_features, Pearson), mean (max); the real columns use the same rule. Hits are compared as hits / expected hits, because drugged genes with many OmniPath edges give many hits whatever the ranking; 'shuffles >= real' counts the shuffles whose best hits / expected is at least the real one. Detail per algorithm: `cellgemma_pathways.md` and the page.

| pathway | data | drugged genes | pairs | OmniPath edges | best algorithm | AUPR x | known in top k (expected) | best of 25 random (95th pct) | shuffled targets: best AUPR x mean (max) | best hits / expected: real | best hits / expected: shuffled mean (shuffles >= real) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| tRNA synthetases / integrated stress response | tahoe | 3 | 84 | 7 | ARACNE (MI+DPI) | 4.65 | 4 (2.4) | 5.11 | 3.98 (5.24) | 2.07 | 1.78 (2/10) |
| tRNA synthetases / integrated stress response | k562 | 3 | 81 | 7 | CellBox Neural ODE | 2.52 | 4 (2.4) | 5.44 | 3.99 (5.09) | 1.65 | 1.93 (7/10) |
| NF-κB signalling | tahoe | 9 | 522 | 106 | FAST (SVD) | 1.29 | 17 (12.0) | 1.36 | 1.37 (1.45) | 1.42 | 1.71 (10/10) |
| NF-κB signalling | k562 | 9 | 522 | 106 | Voting Ensemble | 1.46 | 21 (12.0) | 1.39 | 1.13 (1.27) | 1.75 | 1.23 (0/10) |
| DNA damage response and repair | tahoe | 11 | 1276 | 192 | RidgeCV (L2) | 1.45 | 32 (17.6) | 1.29 | 1.63 (2.09) | 2.27 | 2.10 (4/10) |
| DNA damage response and repair | k562 | 11 | 1276 | 192 | CPA-Lite Autoenc | 1.45 | 26 (17.6) | 1.28 | 1.45 (1.68) | 1.48 | 1.76 (8/10) |
| JAK-STAT signalling | tahoe | 9 | 477 | 147 | NOTEARS (DAG) | 1.40 | 25 (16.6) | 1.25 | 1.21 (1.36) | 1.56 | 1.31 (1/10) |
| JAK-STAT signalling | k562 | 9 | 477 | 147 | NIR (Multi-Reg) | 1.25 | 21 (16.6) | 1.28 | 1.14 (1.23) | 1.38 | 1.30 (3/10) |
