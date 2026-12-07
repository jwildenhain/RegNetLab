# S2G and G2S without an edge count, and an edge score for ranking

Measured 2026-12-07 with `scripts`-style runs on the studio's own pipeline (`_execute_simulation` and the registry builders): 16 Hill networks of 30 genes (power-law and random topology, seeds 1 to 8, k_av 1.8, noise 0.03; 52 true edges on average). Numbers are means over the 16 networks; differences of a few hundredths between neighbouring rows are not evidence of a ranking.

## Why

S2G and G2S were designed to choose the model size themselves with an information criterion. From 12 November 2026 (`a9e12a5`) the studio gave them the network's true mean in-degree as a cap on Hill data, because S2G's default MDL criterion over-selects there (94 edges predicted for 52 true). NIR and FAST get the same number as the ceiling of their per-row BIC search. No real screen has that number.

## What was measured (12 networks, before the change)

| S2G / G2S variant | F1 | edges predicted |
|---|---|---|
| S2G, MDL (the MATLAB criterion), no edge count | 0.33 | 94 |
| **S2G, AIC, no edge count** | **0.44** | 33 |
| S2G, true edge density as cap (the studio, before) | 0.43 | 51 |
| G2S, no edge count | 0.34 | 64 |
| G2S, 2 x true density as cap (the studio, before) | 0.35 | 60 |

NIR and FAST without the true density (a fixed ceiling of 6 instead): F1 0.39 and 0.43 (172 and 135 edges), against 0.58 with it. Their AUPR stays at 0.52 to 0.56: they rank well with or without the number; their F1 depends on it.

## What changed

1. **No edge count on small Hill networks.** For Hill-data fits of networks of known size up to 60 genes (`registry.NO_ORACLE_MAX_GENES`) S2G uses AIC and G2S the exact rule, neither with a cap. Larger networks keep the cap (it keeps G2S and S2G fast at 500 to 2,000 genes); additive data (SOS, benchmarks) keeps the MATLAB form (MDL).
2. **Edge scores** (`grn_sim.inference.edge_scores`). The 0/1 prediction of S2G and G2S is unchanged. They now also return a score for every candidate edge (`diagnostics["edge_score"]`, read by `InferenceResult.ranking_matrix()`): selected edges first, ordered by their share of the target's size; the others by their correlation with the final residual (the candidates that would enter next). The studio computes AUPR from it.

## Result (16 networks, after the change)

| algorithm | configuration | F1 | AUPR from \|coefficient\| | AUPR from the edge score | edges predicted |
|---|---|---|---|---|---|
| S2G | before (true density as cap) | 0.415 | 0.217 | 0.383 | 51 |
| S2G | **after (AIC, no edge count)** | **0.427** | 0.221 | **0.388** | 33 |
| G2S | before (2 x density cap) | 0.346 | 0.179 | 0.349 | 60 |
| G2S | **after (no edge count)** | **0.334** | 0.165 | **0.311** | 67 |
| Vote | before / after | 0.500 | 0.288 | 0.288 | 45 |
| Score vote | before / after | 0.563 / 0.570 | 0.359 / 0.369 | same | 60 |
| NIR, FAST | unchanged | 0.572, 0.579 | 0.489, 0.475 | same | 59, 52 |

- S2G keeps its F1 without the true edge count, and its AUPR rises from 0.22 to 0.39 once all candidates are ranked.
- G2S loses about 0.01 F1 without the cap and its AUPR doubles (0.17 to 0.31).
- The vote and NIR/FAST do not use the new score; the vote's ensemble is unchanged.
- Caveats: 16 networks of one size; the Hill data of the studio's default generator; the edge score is an engineering choice (not part of the 2006 method) and was not tuned.
