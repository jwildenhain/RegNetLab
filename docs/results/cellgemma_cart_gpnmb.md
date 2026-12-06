# CAR T and GPNMB: 25 algorithms on CellGemma's predicted knockdowns

Generated 2026-12-06 by `scripts/cellgemma_cart_gpnmb.py` from `data/downloads/cellgemma/pilot/cart_gpnmb.jsonl` (66 genes, K562 decoder, one control cell per prompt). All numbers are in `cellgemma_cart_gpnmb.json`. What is compared and how is in the script's docstring. A lift is AUPR divided by the share of true gene pairs; on networks this small the mean of a random ranking is a little above 1 (the 'chance' column: the mean over 2,000 permutations of the reference's gene labels), and one random ranking scatters widely around it (see the `by_chance` row), so a lift counts against its chance value and its p.

## What was run

| prompt | knockdowns | hit the 8,192-token limit | own gene listed as lowered | own response negative | genes listed per knockdown |
|---|---|---|---|---|---|
| knowledge-graph partners | 66 | 26 | 6 | 8 | 1743.2 |
| partners shuffled (control) | 66 | 21 | 3 | 7 | 1618.2 |

Reference sets (genes of the extended network that CellGemma's K562 panel has; edges whose two genes are in the matrices):

| case | genes in the matrices | not in the panel | supported edges | extended edges | OmniPath edges between the genes |
|---|---|---|---|---|---|
| `gpnmb_thyroid` | 29 | PTEN, ID3, GPNMB_surf | 53 of 58 | 60 of 65 | 125 |
| `car_t_signaling` | 42 | CAR_CD3Z, CAR_41BB, ZAP70, PTEN, TNF | 84 of 94 | 100 of 116 | 236 |

## Summary (22 algorithms that read the data; the three direction-blind baselines are in the tables but not in these numbers)

| case | reference | prompt | median lift | chance lift | best algorithm (lift) | algorithms with p < 0.05 | simulated screen: median / best lift |
|---|---|---|---|---|---|---|---|
| `gpnmb_thyroid` | supported | links | 1.08x | 1.11x | `fast` (1.65x) | 2 of 22 | 7.8x / 12.0x |
| `gpnmb_thyroid` | supported | shuffled | 1.28x | 1.11x | `g2s` (1.62x) | 4 of 22 |  |
| `gpnmb_thyroid` | extended | links | 1.14x | 1.10x | `sfinn` (1.68x) | 3 of 22 | 7.6x / 11.7x |
| `gpnmb_thyroid` | extended | shuffled | 1.27x | 1.10x | `score_vote` (1.62x) | 4 of 22 |  |
| `gpnmb_thyroid` | omnipath | links | 1.07x | 1.05x | `fast` (1.30x) | 1 of 22 | - |
| `gpnmb_thyroid` | omnipath | shuffled | 1.24x | 1.05x | `notears` (1.56x) | 7 of 22 |  |
| `car_t_signaling` | supported | links | 1.25x | 1.09x | `inspre` (2.02x) | 3 of 22 | 7.2x / 15.9x |
| `car_t_signaling` | supported | shuffled | 1.16x | 1.09x | `fast` (1.68x) | 4 of 22 |  |
| `car_t_signaling` | extended | links | 1.18x | 1.07x | `inspre` (1.55x) | 2 of 22 | 6.9x / 12.1x |
| `car_t_signaling` | extended | shuffled | 1.13x | 1.07x | `fast` (1.56x) | 2 of 22 |  |
| `car_t_signaling` | omnipath | links | 1.19x | 1.03x | `llc_mean` (1.34x) | 5 of 22 | - |
| `car_t_signaling` | omnipath | shuffled | 1.19x | 1.04x | `inspre` (1.36x) | 3 of 22 |  |

With 22 algorithms and a threshold of 0.05, about one algorithm per row is expected below it by chance; the algorithms are not independent, so read the count as a rough guide, not a test.

## gpnmb_thyroid

Correlation of CellGemma's predicted changes with and without the partner sentences (off-diagonal, 29 genes): 0.18.

### against `extended` (60 edges among 29 genes)

| algorithm | knowledge-graph prompt: AUPR (lift, p) | shuffled partners: AUPR (lift, p) | simulated screen lift |
|---|---|---|---|
| `sfinn` | 0.124 (1.68x, chance 1.10x, p 0.011) | 0.114 (1.54x, chance 1.09x, p 0.016) | 8.5x |
| `fast` | 0.121 (1.64x, chance 1.11x, p 0.012) | 0.085 (1.15x, chance 1.10x, p 0.312) | 6.8x |
| `atlasshift` | 0.121 (1.64x, chance 1.09x, p 0.006) | 0.098 (1.33x, chance 1.10x, p 0.102) | 7.3x |
| `gene_features` (baseline) | 0.119 (1.62x, chance 1.10x, p 0.023) | 0.111 (1.50x, chance 1.10x, p 0.041) | 1.9x |
| `by_chance` (baseline) | 0.098 (1.32x, chance 1.10x, p 0.101) | 0.098 (1.32x, chance 1.09x, p 0.089) | 1.4x |
| `vote` | 0.097 (1.31x, chance 1.10x, p 0.124) | 0.099 (1.34x, chance 1.10x, p 0.102) | 8.0x |
| `nir` | 0.097 (1.31x, chance 1.10x, p 0.108) | 0.095 (1.28x, chance 1.10x, p 0.137) | 9.8x |
| `mean_difference` | 0.096 (1.29x, chance 1.11x, p 0.159) | 0.106 (1.43x, chance 1.11x, p 0.069) | 7.4x |
| `arachne` | 0.092 (1.25x, chance 1.09x, p 0.177) | 0.089 (1.20x, chance 1.10x, p 0.244) | 3.2x |
| `notears` | 0.091 (1.24x, chance 1.11x, p 0.216) | 0.109 (1.47x, chance 1.10x, p 0.047) | 7.9x |
| `ridge_cv` | 0.088 (1.19x, chance 1.10x, p 0.270) | 0.083 (1.12x, chance 1.09x, p 0.370) | 11.2x |
| `s2g` | 0.086 (1.16x, chance 1.10x, p 0.312) | 0.092 (1.24x, chance 1.10x, p 0.193) | 11.7x |
| `inspre` | 0.084 (1.14x, chance 1.10x, p 0.334) | 0.101 (1.37x, chance 1.10x, p 0.076) | 11.7x |
| `g2s` | 0.084 (1.14x, chance 1.10x, p 0.356) | 0.118 (1.60x, chance 1.11x, p 0.012) | 7.9x |
| `score_vote` | 0.082 (1.11x, chance 1.10x, p 0.415) | 0.120 (1.62x, chance 1.10x, p 0.010) | 10.9x |
| `deeprig` | 0.080 (1.08x, chance 1.09x, p 0.476) | 0.099 (1.34x, chance 1.10x, p 0.110) | 6.4x |
| `cpa_lite` | 0.077 (1.04x, chance 1.10x, p 0.549) | 0.108 (1.46x, chance 1.10x, p 0.064) | 1.3x |
| `dmdgrn` | 0.075 (1.01x, chance 1.10x, p 0.658) | 0.093 (1.26x, chance 1.10x, p 0.177) | 2.5x |
| `cellbox` | 0.074 (1.00x, chance 1.11x, p 0.668) | 0.093 (1.26x, chance 1.10x, p 0.182) | 10.6x |
| `llc_mean` | 0.071 (0.96x, chance 1.10x, p 0.767) | 0.088 (1.20x, chance 1.10x, p 0.268) | 10.1x |
| `causalgrn` | 0.068 (0.91x, chance 1.10x, p 0.854) | 0.085 (1.15x, chance 1.10x, p 0.331) | 6.9x |
| `netdeconv` | 0.065 (0.88x, chance 1.10x, p 0.933) | 0.084 (1.13x, chance 1.10x, p 0.378) | 3.7x |
| `grnboost` | 0.062 (0.84x, chance 1.10x, p 0.963) | 0.092 (1.25x, chance 1.10x, p 0.191) | 4.6x |
| `pearson` (baseline) | 0.060 (0.81x, chance 1.11x, p 0.981) | 0.086 (1.16x, chance 1.10x, p 0.313) | 3.8x |
| `genie3` | 0.058 (0.79x, chance 1.10x, p 0.991) | 0.092 (1.25x, chance 1.11x, p 0.195) | 6.2x |

### against `omnipath` (125 edges among 29 genes)

| algorithm | knowledge-graph prompt: AUPR (lift, p) | shuffled partners: AUPR (lift, p) | simulated screen lift |
|---|---|---|---|
| `gene_features` (baseline) | 0.212 (1.38x, chance 1.05x, p 0.033) | 0.217 (1.41x, chance 1.05x, p 0.021) | - |
| `fast` | 0.201 (1.30x, chance 1.05x, p 0.033) | 0.167 (1.09x, chance 1.05x, p 0.358) | - |
| `mean_difference` | 0.189 (1.23x, chance 1.04x, p 0.078) | 0.201 (1.30x, chance 1.05x, p 0.039) | - |
| `vote` | 0.188 (1.22x, chance 1.05x, p 0.117) | 0.204 (1.33x, chance 1.06x, p 0.048) | - |
| `by_chance` (baseline) | 0.186 (1.21x, chance 1.05x, p 0.099) | 0.186 (1.21x, chance 1.05x, p 0.103) | - |
| `arachne` | 0.182 (1.18x, chance 1.05x, p 0.185) | 0.198 (1.29x, chance 1.06x, p 0.081) | - |
| `nir` | 0.176 (1.14x, chance 1.05x, p 0.186) | 0.186 (1.21x, chance 1.05x, p 0.096) | - |
| `s2g` | 0.176 (1.14x, chance 1.05x, p 0.189) | 0.187 (1.21x, chance 1.05x, p 0.093) | - |
| `notears` | 0.175 (1.14x, chance 1.06x, p 0.264) | 0.240 (1.56x, chance 1.07x, p 0.018) | - |
| `ridge_cv` | 0.173 (1.12x, chance 1.05x, p 0.248) | 0.183 (1.19x, chance 1.05x, p 0.158) | - |
| `cellbox` | 0.170 (1.10x, chance 1.05x, p 0.311) | 0.198 (1.29x, chance 1.06x, p 0.102) | - |
| `g2s` | 0.166 (1.08x, chance 1.05x, p 0.367) | 0.228 (1.48x, chance 1.05x, p 0.001) | - |
| `cpa_lite` | 0.166 (1.08x, chance 1.07x, p 0.414) | 0.238 (1.54x, chance 1.06x, p 0.019) | - |
| `inspre` | 0.165 (1.07x, chance 1.05x, p 0.412) | 0.191 (1.24x, chance 1.05x, p 0.102) | - |
| `dmdgrn` | 0.164 (1.07x, chance 1.04x, p 0.395) | 0.189 (1.23x, chance 1.05x, p 0.086) | - |
| `sfinn` | 0.163 (1.06x, chance 1.04x, p 0.374) | 0.204 (1.32x, chance 1.05x, p 0.018) | - |
| `score_vote` | 0.163 (1.06x, chance 1.05x, p 0.451) | 0.223 (1.45x, chance 1.05x, p 0.003) | - |
| `llc_mean` | 0.162 (1.06x, chance 1.05x, p 0.450) | 0.196 (1.27x, chance 1.06x, p 0.096) | - |
| `atlasshift` | 0.161 (1.05x, chance 1.05x, p 0.448) | 0.146 (0.95x, chance 1.04x, p 0.765) | - |
| `grnboost` | 0.141 (0.91x, chance 1.05x, p 0.849) | 0.174 (1.13x, chance 1.05x, p 0.236) | - |
| `deeprig` | 0.139 (0.90x, chance 1.05x, p 0.880) | 0.186 (1.21x, chance 1.05x, p 0.123) | - |
| `causalgrn` | 0.138 (0.90x, chance 1.06x, p 0.878) | 0.187 (1.22x, chance 1.05x, p 0.137) | - |
| `netdeconv` | 0.135 (0.88x, chance 1.05x, p 0.958) | 0.166 (1.08x, chance 1.04x, p 0.360) | - |
| `pearson` (baseline) | 0.135 (0.87x, chance 1.06x, p 0.912) | 0.183 (1.19x, chance 1.06x, p 0.181) | - |
| `genie3` | 0.126 (0.82x, chance 1.05x, p 0.973) | 0.171 (1.11x, chance 1.05x, p 0.312) | - |

## car_t_signaling

Correlation of CellGemma's predicted changes with and without the partner sentences (off-diagonal, 42 genes): 0.46.

### against `extended` (100 edges among 42 genes)

| algorithm | knowledge-graph prompt: AUPR (lift, p) | shuffled partners: AUPR (lift, p) | simulated screen lift |
|---|---|---|---|
| `inspre` | 0.090 (1.55x, chance 1.09x, p 0.031) | 0.081 (1.39x, chance 1.08x, p 0.069) | 8.4x |
| `arachne` | 0.088 (1.51x, chance 1.08x, p 0.018) | 0.077 (1.32x, chance 1.08x, p 0.076) | 3.0x |
| `vote` | 0.078 (1.34x, chance 1.09x, p 0.091) | 0.077 (1.33x, chance 1.08x, p 0.076) | 5.8x |
| `notears` | 0.077 (1.33x, chance 1.07x, p 0.074) | 0.086 (1.48x, chance 1.07x, p 0.022) | 6.9x |
| `llc_mean` | 0.075 (1.29x, chance 1.07x, p 0.080) | 0.064 (1.09x, chance 1.07x, p 0.380) | 10.2x |
| `nir` | 0.073 (1.26x, chance 1.09x, p 0.127) | 0.076 (1.31x, chance 1.08x, p 0.076) | 6.8x |
| `netdeconv` | 0.073 (1.25x, chance 1.07x, p 0.101) | 0.065 (1.12x, chance 1.06x, p 0.325) | 3.2x |
| `cellbox` | 0.073 (1.25x, chance 1.07x, p 0.126) | 0.065 (1.13x, chance 1.07x, p 0.304) | 10.4x |
| `pearson` (baseline) | 0.072 (1.24x, chance 1.07x, p 0.125) | 0.059 (1.02x, chance 1.07x, p 0.552) | 3.3x |
| `grnboost` | 0.071 (1.23x, chance 1.06x, p 0.115) | 0.063 (1.08x, chance 1.07x, p 0.420) | 4.3x |
| `by_chance` (baseline) | 0.071 (1.22x, chance 1.08x, p 0.162) | 0.071 (1.22x, chance 1.07x, p 0.165) | 1.4x |
| `dmdgrn` | 0.070 (1.20x, chance 1.08x, p 0.201) | 0.057 (0.98x, chance 1.07x, p 0.691) | 2.5x |
| `s2g` | 0.069 (1.19x, chance 1.08x, p 0.209) | 0.073 (1.25x, chance 1.08x, p 0.141) | 11.3x |
| `gene_features` (baseline) | 0.068 (1.18x, chance 1.07x, p 0.203) | 0.058 (0.99x, chance 1.07x, p 0.656) | 2.5x |
| `g2s` | 0.068 (1.16x, chance 1.08x, p 0.243) | 0.072 (1.24x, chance 1.08x, p 0.154) | 5.9x |
| `genie3` | 0.067 (1.16x, chance 1.06x, p 0.226) | 0.061 (1.05x, chance 1.07x, p 0.496) | 7.8x |
| `score_vote` | 0.066 (1.14x, chance 1.07x, p 0.269) | 0.070 (1.20x, chance 1.08x, p 0.195) | 8.7x |
| `cpa_lite` | 0.065 (1.12x, chance 1.07x, p 0.308) | 0.075 (1.29x, chance 1.08x, p 0.115) | 1.3x |
| `fast` | 0.065 (1.12x, chance 1.07x, p 0.349) | 0.091 (1.56x, chance 1.08x, p 0.014) | 7.3x |
| `causalgrn` | 0.064 (1.10x, chance 1.07x, p 0.359) | 0.056 (0.97x, chance 1.07x, p 0.739) | 7.3x |
| `mean_difference` | 0.062 (1.06x, chance 1.07x, p 0.445) | 0.060 (1.03x, chance 1.07x, p 0.554) | 6.2x |
| `deeprig` | 0.061 (1.06x, chance 1.07x, p 0.463) | 0.057 (0.98x, chance 1.07x, p 0.712) | 6.6x |
| `atlasshift` | 0.059 (1.02x, chance 1.08x, p 0.579) | 0.055 (0.95x, chance 1.08x, p 0.783) | 5.9x |
| `sfinn` | 0.059 (1.02x, chance 1.07x, p 0.550) | 0.055 (0.94x, chance 1.07x, p 0.781) | 8.0x |
| `ridge_cv` | 0.057 (0.99x, chance 1.07x, p 0.675) | 0.066 (1.14x, chance 1.07x, p 0.284) | 12.1x |

### against `omnipath` (236 edges among 42 genes)

| algorithm | knowledge-graph prompt: AUPR (lift, p) | shuffled partners: AUPR (lift, p) | simulated screen lift |
|---|---|---|---|
| `llc_mean` | 0.184 (1.34x, chance 1.03x, p 0.015) | 0.164 (1.20x, chance 1.03x, p 0.119) | - |
| `arachne` | 0.184 (1.34x, chance 1.04x, p 0.018) | 0.159 (1.16x, chance 1.04x, p 0.153) | - |
| `inspre` | 0.175 (1.28x, chance 1.06x, p 0.114) | 0.187 (1.36x, chance 1.05x, p 0.050) | - |
| `netdeconv` | 0.173 (1.27x, chance 1.03x, p 0.028) | 0.155 (1.13x, chance 1.03x, p 0.181) | - |
| `mean_difference` | 0.172 (1.25x, chance 1.04x, p 0.043) | 0.171 (1.25x, chance 1.04x, p 0.051) | - |
| `deeprig` | 0.171 (1.25x, chance 1.03x, p 0.039) | 0.162 (1.18x, chance 1.03x, p 0.099) | - |
| `gene_features` (baseline) | 0.170 (1.24x, chance 1.03x, p 0.069) | 0.157 (1.15x, chance 1.04x, p 0.177) | - |
| `pearson` (baseline) | 0.169 (1.23x, chance 1.04x, p 0.064) | 0.152 (1.11x, chance 1.04x, p 0.260) | - |
| `cellbox` | 0.168 (1.22x, chance 1.03x, p 0.077) | 0.161 (1.18x, chance 1.04x, p 0.151) | - |
| `atlasshift` | 0.166 (1.21x, chance 1.03x, p 0.082) | 0.171 (1.24x, chance 1.04x, p 0.065) | - |
| `sfinn` | 0.165 (1.20x, chance 1.04x, p 0.092) | 0.170 (1.24x, chance 1.03x, p 0.053) | - |
| `causalgrn` | 0.165 (1.20x, chance 1.03x, p 0.083) | 0.149 (1.09x, chance 1.03x, p 0.311) | - |
| `nir` | 0.165 (1.20x, chance 1.04x, p 0.088) | 0.173 (1.26x, chance 1.04x, p 0.043) | - |
| `notears` | 0.163 (1.19x, chance 1.04x, p 0.123) | 0.163 (1.19x, chance 1.04x, p 0.130) | - |
| `vote` | 0.161 (1.18x, chance 1.04x, p 0.165) | 0.180 (1.31x, chance 1.05x, p 0.048) | - |
| `cpa_lite` | 0.161 (1.18x, chance 1.04x, p 0.170) | 0.167 (1.22x, chance 1.04x, p 0.132) | - |
| `ridge_cv` | 0.159 (1.16x, chance 1.03x, p 0.152) | 0.169 (1.23x, chance 1.04x, p 0.078) | - |
| `s2g` | 0.157 (1.15x, chance 1.04x, p 0.176) | 0.163 (1.19x, chance 1.04x, p 0.113) | - |
| `dmdgrn` | 0.154 (1.13x, chance 1.03x, p 0.212) | 0.145 (1.06x, chance 1.04x, p 0.397) | - |
| `by_chance` (baseline) | 0.152 (1.11x, chance 1.03x, p 0.247) | 0.152 (1.11x, chance 1.04x, p 0.252) | - |
| `score_vote` | 0.151 (1.10x, chance 1.03x, p 0.253) | 0.156 (1.14x, chance 1.04x, p 0.180) | - |
| `genie3` | 0.151 (1.10x, chance 1.03x, p 0.242) | 0.147 (1.07x, chance 1.03x, p 0.346) | - |
| `grnboost` | 0.151 (1.10x, chance 1.03x, p 0.254) | 0.142 (1.04x, chance 1.03x, p 0.456) | - |
| `g2s` | 0.150 (1.10x, chance 1.04x, p 0.292) | 0.158 (1.15x, chance 1.04x, p 0.176) | - |
| `fast` | 0.144 (1.05x, chance 1.03x, p 0.396) | 0.169 (1.23x, chance 1.05x, p 0.104) | - |

