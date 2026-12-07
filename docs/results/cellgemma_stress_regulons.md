# Stress-response regulators: 25 algorithms on CellGemma's predicted knockdowns (regulon-style test)

Generated 2026-12-07 by `scripts/cellgemma_stress_regulons.py` from `data/downloads/cellgemma/pilot/stress_regulons.jsonl`. 9 regulators (ATF4, DDIT3, ATF3, ATF6, XBP1, TP53, NFE2L2, FOXO3, CEBPB) are knocked down in CellGemma's K562 decoder (3 control cells each), 150 of their OmniPath targets are only read; the reference is the 327 signed regulator -> target edges among them (the 9 x 150 = 1,350 regulator-target pairs are ranked; 24 % are true, so the best possible lift is 4.1). The design, the decisions and the decision rule were fixed before the generation (`docs/TODO.md`, `examples/cellgemma_stress_regulators/`); how everything is computed is in the script's docstring. All numbers: `cellgemma_stress_regulons.json`.

**Outcome by the pre-set rule: no recovery.** Median lift of the 22 algorithms on the knowledge-graph prompt 1.04x (success needs 3x and a paired p < 0.05 above both controls: not met); simulated counterpart median 3.11x.

## What was run

| prompt | generations | hit the 8,192-token limit | own gene listed as lowered | own response negative | genes listed per generation | own entries replaced |
|---|---|---|---|---|---|---|
| links | 27 | 13 | 1 | 4 | 1954.7 | 7 of 9 |
| symbol | 27 | 15 | 4 | 7 | 2188.6 | 6 of 9 |
| shuffled | 27 | 10 | 6 | 5 | 1884.4 | 7 of 9 |

Reference edges per regulator: ATF3 30, ATF4 31, ATF6 29, CEBPB 49, DDIT3 36, FOXO3 33, NFE2L2 31, TP53 62, XBP1 26. Dropped by the rule: HSF1 (not in the K562 panel).

## Summary (median over the 22 algorithms that read the data; baselines are in the tables only)

| variant | prompt | median lift | chance lift | median AUROC | best algorithm (lift) | algorithms with p < 0.05 |
|---|---|---|---|---|---|---|
| as_predicted | links | 1.04x | 1.00x | 0.51 | `nir` (1.13x) | 2 of 22 |
| as_predicted | symbol | 1.03x | 1.00x | 0.50 | `vote` (1.11x) | 0 of 22 |
| as_predicted | shuffled | 1.02x | 1.01x | 0.51 | `causalgrn` (1.13x) | 4 of 22 |
| centred | links | 1.07x | 1.01x | 0.52 | `fast` (1.14x) | 4 of 22 |
| centred | symbol | 1.03x | 1.00x | 0.50 | `vote` (1.09x) | 0 of 22 |
| centred | shuffled | 1.06x | 1.01x | 0.51 | `s2g` (1.14x) | 1 of 22 |
| no_pc1 | links | 1.04x | 1.01x | 0.51 | `fast` (1.08x) | 0 of 22 |
| no_pc1 | symbol | 1.03x | 1.00x | 0.50 | `genie3` (1.07x) | 0 of 22 |
| no_pc1 | shuffled | 1.05x | 1.01x | 0.51 | `sfinn` (1.25x) | 1 of 22 |

Simulated counterpart (same graph, partial screen of the 9 regulators, 3 seeds): median 3.11x, best 3.72x.

## Knowledge-graph prompt against the controls (paired over the 22 algorithms)

| variant | control | mean lift difference | algorithms with links higher | p (one-sided) |
|---|---|---|---|---|
| as_predicted | symbol | +0.012 | 11 of 22 | 0.1181 |
| as_predicted | shuffled | +0.006 | 10 of 22 | 0.2983 |
| centred | symbol | +0.040 | 18 of 22 | 0.0006 |
| centred | shuffled | +0.009 | 12 of 22 | 0.1757 |
| no_pc1 | symbol | +0.004 | 13 of 22 | 0.2894 |
| no_pc1 | shuffled | -0.023 | 10 of 22 | 0.8816 |

## Per algorithm (variant `as_predicted`): lift (p)

| algorithm | links | symbol | shuffled | simulated |
|---|---|---|---|---|
| `nir` | 1.13x (0.087) | 1.08x (0.262) | 0.99x (0.584) | 3.48x |
| `by_chance` (baseline) | 1.11x (0.031) | 1.11x (0.032) | 1.11x (0.032) | 1.11x |
| `pearson` (baseline) | 1.10x (0.079) | 1.00x (0.434) | 1.04x (0.173) | 3.46x |
| `inspre` | 1.10x (0.291) | 1.05x (0.327) | 0.98x (0.650) | 3.35x |
| `causalgrn` | 1.09x (0.040) | 1.03x (0.251) | 1.13x (0.012) | 3.18x |
| `notears` | 1.09x (0.049) | 1.03x (0.175) | 1.10x (0.028) | 3.04x |
| `fast` | 1.08x (0.260) | 1.08x (0.294) | 1.04x (0.644) | 1.09x |
| `genie3` | 1.08x (0.085) | 1.00x (0.522) | 1.01x (0.392) | 2.38x |
| `cellbox` | 1.07x (0.236) | 1.01x (0.227) | 1.02x (0.353) | 1.06x |
| `ridge_cv` | 1.06x (0.115) | 1.04x (0.234) | 1.05x (0.196) | 2.69x |
| `deeprig` | 1.06x (0.125) | 1.06x (0.163) | 1.11x (0.010) | 2.99x |
| `llc_mean` | 1.05x (0.063) | 1.05x (0.141) | 1.07x (0.112) | 3.36x |
| `grnboost` | 1.05x (0.160) | 1.00x (0.443) | 1.08x (0.086) | 1.69x |
| `target_responsiveness` (baseline) | 1.04x (0.259) | 1.04x (0.306) | 1.01x (0.532) | 1.43x |
| `arachne` | 1.04x (0.276) | 1.07x (0.109) | 1.12x (0.020) | 2.48x |
| `netdeconv` | 1.04x (0.201) | 1.00x (0.229) | 1.03x (0.390) | 1.08x |
| `score_vote` | 1.04x (0.241) | 0.96x (0.590) | 1.00x (0.393) | 3.49x |
| `s2g` | 1.02x (0.615) | 1.02x (0.304) | 1.02x (0.351) | 3.39x |
| `gene_features` (baseline) | 1.01x (0.283) | 1.00x (0.331) | 1.01x (0.501) | 1.57x |
| `cpa_lite` | 1.01x (0.333) | 1.03x (0.102) | 0.97x (0.495) | 1.20x |
| `vote` | 1.01x (0.128) | 1.11x (0.158) | 1.03x (0.501) | 3.52x |
| `mean_difference` | 1.01x (0.452) | 1.01x (0.352) | 1.02x (0.428) | 3.65x |
| `sfinn` | 1.00x (0.414) | 1.04x (0.612) | 1.02x (0.397) | 3.72x |
| `g2s` | 0.99x (0.355) | 0.99x (0.729) | 1.00x (0.154) | 3.27x |
| `atlasshift` | 0.99x (0.515) | 1.04x (0.635) | 1.01x (0.482) | 3.57x |
| `dmdgrn` | 0.96x (0.463) | 0.98x (0.599) | 1.01x (0.613) | 0.98x |
| `regulator_strength` (baseline) | 0.89x (0.731) | 0.91x (0.166) | 0.98x (0.310) | 1.29x |
