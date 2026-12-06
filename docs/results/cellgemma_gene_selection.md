# Does choosing different genes within the sets improve CellGemma's results?

Generated 2026-12-05 by `scripts/cellgemma_gene_selection.py` from the consolidated data (`docs/results/cellgemma_consolidated`). Criteria, outcomes and the random-subset comparison are defined in the script docstring. Agreement and retrieval compare CellGemma's predicted knockdown profiles with the measured Replogle K562 profiles of the same genes; edges = AUPR x of the 25 registered algorithms against OmniPath on the subset's own matrix (1 = chance). p = share of random subsets of the same size at least as good. **Many subsets and outcomes are tested: read p values as exploratory.**

## trna (pool 28 genes with a CellGemma prediction and a measured knockdown)

| subset | n | agreement (random) p | retrieval rank (random) p | edges CellGemma: median / best AUPR x (random) p | edges measured: median / best (random) p |
|---|---|---|---|---|---|
| all | 28 | 0.08 | 0.432 | 0.95 / 1.66 | 1.01 / 1.79 |
| triggered | 24 | 0.126 (0.08) p 0.0603 | 0.388 (0.433) p 0.048 | 1.06 / 1.37 (1.04 / 1.91) p 0.366 / 0.878 | 1.18 / 2.33 (1.01 / 2.55) p 0.049 / 0.61 |
| lowered | 14 | 0.145 (0.081) p 0.1826 | 0.383 (0.432) p 0.2196 | 1.18 / 1.73 (1.21 / 4.13) p 0.439 / 0.927 | 1.16 / 1.78 (1.26 / 6.69) p 0.463 / 1.0 |
| no_limit | 6 | - | - | - | - |
| specific | 13 | 0.138 (0.08) p 0.2222 | 0.38 (0.431) p 0.2388 | 1.01 / 5.83 (1.26 / 4.02) p 0.902 / 0.171 | 1.13 / 1.98 (1.26 / 6.01) p 0.561 / 0.951 |
| triggered+lowered | 14 | 0.145 (0.081) p 0.1827 | 0.383 (0.433) p 0.2197 | 1.18 / 1.73 (1.26 / 5.08) p 0.585 / 0.951 | 1.16 / 1.78 (1.28 / 6.15) p 0.512 / 0.976 |

- triggered: AARS1, DARS1, EIF2B1, EIF2B2, EIF2B3, EIF2B4, EIF2B5, EIF2S1, EIF2S2, EIF2S3, EPRS1, FARSA, FARSB, HARS1, IARS1, KARS1, LARS1, MARS1, NARS1, QARS1, RARS1, SARS1, TARS1, VARS1
- lowered: EIF2B1, EIF2B2, EIF2B3, EIF2B4, EIF2B5, EIF2S1, EIF2S3, FARSA, FARSB, HARS1, KARS1, LARS1, RARS1, VARS1
- no_limit: EIF2B1, EIF2S2, EIF2S3, EPRS1, NARS1, QARS1
- specific: AARS1, ATF4, EIF2B1, EIF2B2, EIF2B3, EIF2S2, EPRS1, FARSA, MARS1, NARS1, TARS1, VARS1, YARS1
- triggered+lowered: EIF2B1, EIF2B2, EIF2B3, EIF2B4, EIF2B5, EIF2S1, EIF2S3, FARSA, FARSB, HARS1, KARS1, LARS1, RARS1, VARS1

## nfkb (pool 5 genes with a CellGemma prediction and a measured knockdown)

pool below 16 genes: no subset analysis

## ddr (pool 37 genes with a CellGemma prediction and a measured knockdown)

| subset | n | agreement (random) p | retrieval rank (random) p | edges CellGemma: median / best AUPR x (random) p | edges measured: median / best (random) p |
|---|---|---|---|---|---|
| all | 37 | 0.036 | 0.455 | 1.07 / 1.79 | 1.17 / 1.51 |
| triggered | 11 | 0.022 (0.036) p 0.6914 | 0.495 (0.454) p 0.7444 | 1.47 / 3.51 (1.37 / 3.9) p 0.317 / 0.415 | 1.34 / 3.12 (2.0 / 5.29) p 0.683 / 0.512 |
| lowered | 16 | 0.031 (0.036) p 0.5974 | 0.444 (0.455) p 0.4221 | 1.08 / 1.45 (1.25 / 2.75) p 0.707 / 0.951 | 1.18 / 1.55 (1.42 / 2.86) p 0.732 / 0.878 |
| no_limit | 20 | 0.041 (0.036) p 0.3826 | 0.482 (0.454) p 0.774 | 0.98 / 1.44 (1.15 / 1.95) p 0.902 / 0.927 | 1.15 / 1.48 (1.31 / 2.38) p 0.829 / 0.854 |
| specific | 17 | 0.025 (0.036) p 0.7138 | 0.47 (0.454) p 0.6433 | 1.15 / 1.75 (1.17 / 2.47) p 0.512 / 0.78 | 1.16 / 1.61 (1.38 / 2.81) p 0.854 / 0.854 |
| triggered+lowered | 6 | - | - | - | - |

- triggered: CHEK1, ERCC2, PCNA, RPA2, RPA3, TIMELESS, WEE1, XAB2, XRCC3, XRCC5, XRCC6
- lowered: BRCA2, CHEK1, DDB1, FEN1, H2AX, MAD2L2, PCNA, RAD51, RMI1, RPA1, RPA3, TIPIN, XAB2, XRCC1, XRCC5, XRCC6
- no_limit: ATR, ATRIP, BRIP1, ERCC2, ERCC3, MAD2L2, PALB2, PCNA, RAD51, RAD51D, RBBP8, RNF168, RNF8, RPA2, TIMELESS, TOPBP1, WEE1, XRCC3, XRCC5, XRCC6
- specific: BRCA1, CLSPN, DDB1, ERCC2, ERCC3, FEN1, H2AX, PCNA, REV3L, RPA1, RPA2, TIMELESS, TIPIN, XAB2, XRCC1, XRCC2, XRCC6
- triggered+lowered: CHEK1, PCNA, RPA3, XAB2, XRCC5, XRCC6

## jakstat (pool 9 genes with a CellGemma prediction and a measured knockdown)

pool below 16 genes: no subset analysis

