# Matched simulation of the four CellGemma pathway sets

Generated 2026-12-06 by `scripts/cellgemma_pathway_matched_simulation.py` (3 seeds, 100 cells per knockdown). Each set's OmniPath edges between the genes of its CellGemma source are simulated as a network with anchored Hill kinetics and a full knockdown screen, and the 25 algorithms are scored against those edges (lift = AUPR / share of true pairs, as in `cellgemma_pathways.md`). Edges without a recorded sign are simulated as activating. Median over the 22 algorithms that are not direction-blind baselines.

| set | genes | OmniPath edges | simulated screen: median / best lift | CellGemma knockdowns: median / best | measured Replogle knockdowns: median / best |
|---|---|---|---|---|---|
| DNA damage response and repair | 117 | 570 (share of pairs 0.042) | 4.09x / 6.85x | 1.06x / 1.14x (117 genes) | 1.18x / 1.39x (37 genes) |
| JAK-STAT signalling | 54 | 688 (share of pairs 0.240) | 0.98x / 1.13x | 1.03x / 1.16x (54 genes) | 1.50x / 2.15x (8 genes) |
| NF-κB signalling | 59 | 635 (share of pairs 0.186) | 1.03x / 1.76x | 1.01x / 1.17x (59 genes) | - |
| tRNA synthetases / integrated stress response | 28 | 34 (share of pairs 0.045) | 5.72x / 15.04x | 0.95x / 1.51x (28 genes) | 1.01x / 1.88x (29 genes) |

Per algorithm, mean lift over the seeds:

| algorithm | ddr | jakstat | nfkb | trna |
|---|---|---|---|---|
| `s2g` | 5.97x | 0.91x | 1.11x | 9.91x |
| `g2s` | 4.47x | 0.87x | 0.93x | 5.94x |
| `vote` | 4.79x | 0.86x | 0.89x | 5.71x |
| `score_vote` | 5.24x | 0.89x | 0.98x | 7.40x |
| `nir` | 4.52x | 0.91x | 0.97x | 5.62x |
| `fast` | 4.34x | 0.86x | 0.96x | 6.42x |
| `by_chance` (baseline) | 1.97x | 0.90x | 0.89x | 2.70x |
| `atlasshift` | 3.52x | 0.98x | 1.24x | 6.20x |
| `cellbox` | 5.93x | 1.10x | 1.37x | 6.35x |
| `genie3` | 2.99x | 0.99x | 1.03x | 3.77x |
| `netdeconv` | 2.29x | 0.99x | 0.80x | 4.02x |
| `ridge_cv` | 4.84x | 1.03x | 1.26x | 15.04x |
| `cpa_lite` | 1.18x | 1.02x | 0.93x | 1.14x |
| `arachne` | 3.13x | 0.91x | 0.86x | 4.33x |
| `causalgrn` | 3.89x | 1.04x | 1.10x | 5.69x |
| `dmdgrn` | 2.16x | 0.95x | 1.03x | 2.67x |
| `deeprig` | 3.54x | 1.00x | 1.28x | 5.97x |
| `sfinn` | 4.01x | 0.98x | 1.26x | 6.93x |
| `notears` | 4.80x | 1.01x | 1.01x | 5.73x |
| `inspre` | 4.17x | 0.91x | 0.99x | 6.98x |
| `llc_mean` | 6.85x | 1.13x | 1.76x | 5.52x |
| `mean_difference` | 3.49x | 1.03x | 1.25x | 5.45x |
| `pearson` (baseline) | 1.99x | 0.93x | 0.69x | 4.36x |
| `grnboost` | 2.57x | 0.99x | 1.13x | 1.72x |
| `gene_features` (baseline) | 1.83x | 1.01x | 1.33x | 3.68x |
