# Which genes of the pathway sets are triggered in the measured K562 CRISPRi data

Generated 2026-12-05 by `scripts/cellgemma_triggered_genes.py` from the local Replogle K562 essential pseudobulk (2057 knockdowns, 8561 measured genes, 109 non-targeting rows). **Triggered** = number of other genes with |z| >= 5 above the 99th percentile of the same count over the non-targeting rows (41; 95th percentile 11, maximum 61); **specifically triggered** = the same after removing the average response of all knockdowns; **strong** = at least 50 genes with |z| >= 5. z = response / sd of the non-targeting rows. Own z <= -3 = efficient knockdown of a measured gene. These are z-score counts on pseudobulk, not the paper's Anderson-Darling DEG test or TRADE impact. Genes that are not essential in K562 are missing from this screen and have no measured knockdown here.

| set | genes | knocked down in screen | own z <= -3 | triggered | specifically triggered | strong (z5 >= 50) |
|---|---|---|---|---|---|---|
| tRNA synthetases / integrated stress response | 29 | 29 | 29 | 25 | 24 | 24 |
| NF-κB signalling | 59 | 5 | 4 | 2 | 2 | 2 |
| DNA damage response and repair | 117 | 37 | 36 | 11 | 8 | 9 |
| JAK-STAT signalling | 54 | 9 | 4 | 3 | 2 | 3 |
| CAR T signalling (curated, extended nodes) | 45 | 3 | 3 | 1 | 1 | 1 |
| GPNMB / thyroid (curated, extended nodes) | 31 | 1 | 1 | 1 | 1 | 1 |

## tRNA synthetases / integrated stress response

CellGemma's response spread vs the measured number of genes with |z| >= 5: Spearman 0.071 over 28 knockdowns.

| gene | own z | genes z>=3 | genes z>=5 | genes specific z>=5 | triggered | specifically | CellGemma: genes listed | set genes listed | spread | rho generic | own lowered | hit limit | rho cells | rho shuffled |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| CARS1 | -5.21 | 2909 | 1020 | 927 | yes | yes | - | - | - | - | - | - | - | - |
| EIF2S3 | -14.89 | 2472 | 970 | 801 | yes | yes | 413 | 8 | 0.0929 | 0.781 | True | 0.0 | 0.786 | 0.525 |
| EIF2S1 | -10.87 | 2181 | 928 | 787 | yes | yes | 2328 | 15 | 0.2593 | 0.777 | True | 1.0 | 0.793 | 0.94 |
| AARS1 | -6.89 | 2248 | 812 | 684 | yes | yes | 1928 | 18 | 0.2606 | 0.737 | False | 0.5 | 0.656 | 0.148 |
| SARS1 | -5.75 | 2505 | 814 | 676 | yes | yes | 1519 | 13 | 0.2252 | 0.852 | False | 0.5 | 0.773 | 0.509 |
| HARS1 | -7.77 | 1264 | 447 | 343 | yes | yes | 2593 | 20 | 0.3058 | 0.943 | True | 1.0 | 0.881 | 0.274 |
| QARS1 | -9.03 | 1114 | 353 | 281 | yes | yes | 1478 | 16 | 0.2008 | 0.777 | False | 0.0 | 0.611 | 0.092 |
| EIF2B4 | -4.85 | 1011 | 332 | 237 | yes | yes | 1752 | 18 | 0.2367 | 0.821 | True | 0.5 | 0.747 | 0.596 |
| EIF2B3 | -9.44 | 1062 | 321 | 233 | yes | yes | 1777 | 10 | 0.1601 | 0.667 | True | 0.5 | 0.78 | 0.521 |
| EIF2B2 | -4.7 | 972 | 320 | 227 | yes | yes | 2114 | 16 | 0.2333 | 0.699 | True | 1.0 | 0.8 | 0.629 |
| VARS1 | -10.2 | 919 | 289 | 227 | yes | yes | 2071 | 14 | 0.2267 | 0.767 | True | 0.5 | 0.744 | 0.085 |
| NARS1 | -6.95 | 950 | 286 | 226 | yes | yes | 1682 | 14 | 0.2199 | 0.753 | False | 0.0 | 0.802 | 0.392 |
| EIF2B5 | -6.18 | 901 | 295 | 203 | yes | yes | 1991 | 16 | 0.2216 | 0.879 | True | 0.5 | 0.897 | 0.432 |
| DARS1 | -11.79 | 985 | 235 | 193 | yes | yes | 1967 | 14 | 0.2126 | 0.836 | False | 0.5 | 0.77 | 0.354 |
| FARSB | -11.74 | 943 | 240 | 171 | yes | yes | 2702 | 15 | 0.3209 | 0.819 | True | 1.0 | 0.876 | 0.526 |
| IARS1 | -12.73 | 999 | 204 | 153 | yes | yes | 2535 | 18 | 0.2669 | 0.817 | False | 1.0 | 0.785 | 0.4 |
| FARSA | -10.5 | 775 | 189 | 150 | yes | yes | 1842 | 13 | 0.2415 | 0.638 | True | 0.5 | 0.54 | 0.539 |
| RARS1 | -10.12 | 602 | 169 | 125 | yes | yes | 2099 | 18 | 0.2394 | 0.865 | True | 0.5 | 0.54 | 0.206 |
| LARS1 | -12.74 | 644 | 163 | 113 | yes | yes | 1614 | 14 | 0.2366 | 0.911 | True | 0.5 | 0.868 | 0.421 |
| KARS1 | -7.81 | 866 | 127 | 87 | yes | yes | 1635 | 15 | 0.2129 | 0.853 | True | 0.5 | 0.62 | 0.426 |
| TARS1 | -15.12 | 584 | 119 | 85 | yes | yes | 2632 | 18 | 0.2864 | 0.75 | False | 1.0 | 0.79 | 0.389 |
| MARS1 | -8.25 | 609 | 101 | 75 | yes | yes | 1200 | 4 | 0.082 | 0.501 | False | 0.5 | 0.735 | 0.651 |
| EIF2S2 | -11.87 | 382 | 86 | 65 | yes | yes | 304 | 6 | 0.0706 | 0.687 | False | 0.0 | 0.96 | 0.878 |
| EPRS1 | -17.65 | 624 | 86 | 51 | yes | yes | 1395 | 14 | 0.1874 | 0.72 | False | 0.0 | 0.774 | 0.306 |
| EIF2B1 | -8.75 | 286 | 45 | 32 | yes | no | 292 | 7 | 0.0722 | 0.756 | True | 0.0 | 0.896 | 0.863 |
| ATF4 | -8.51 | 217 | 16 | 16 | no | no | 1776 | 8 | 0.1099 | 0.282 | False | 0.5 | 0.788 | 0.818 |
| GARS1 | -6.48 | 35 | 4 | 4 | no | no | 2506 | 16 | 0.2752 | 0.908 | False | 1.0 | 0.848 | 0.21 |
| WARS1 | -6.16 | 93 | 2 | 0 | no | no | 2524 | 18 | 0.2655 | 0.868 | False | 1.0 | 0.842 | 0.428 |
| YARS1 | -12.73 | 13 | 1 | 0 | no | no | 1946 | 15 | 0.2411 | 0.772 | False | 0.5 | 0.467 | 0.491 |

Not knocked down in the screen: none


## NF-κB signalling

| gene | own z | genes z>=3 | genes z>=5 | genes specific z>=5 | triggered | specifically | CellGemma: genes listed | set genes listed | spread | rho generic | own lowered | hit limit | rho cells | rho shuffled |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| SKP1 | -20.93 | 793 | 136 | 120 | yes | yes | 383 | 5 | 0.0259 | 0.804 | True | 0.0 | - | - |
| NFKBIE | - | 889 | 110 | 82 | yes | yes | 3195 | 15 | 0.1396 | 0.702 | False | 1.0 | - | - |
| UBE2N | -9.59 | 15 | 2 | 2 | no | no | 2673 | 17 | 0.0456 | 0.573 | True | 1.0 | - | - |
| BCL2L1 | -3.63 | 9 | 2 | 1 | no | no | 585 | 4 | 0.0254 | 0.725 | False | 0.0 | - | - |
| CUL1 | -6.54 | 16 | 1 | 1 | no | no | 1356 | 7 | 0.026 | 0.748 | True | 0.0 | - | - |
| BCL10 | - | - | - | - | no | no | 653 | 2 | 0.0257 | 0.799 | False | 0.0 | - | - |
| BCL3 | - | - | - | - | no | no | 538 | 1 | 0.0256 | 0.809 | False | 0.0 | - | - |
| BIRC2 | - | - | - | - | no | no | 2960 | 20 | 0.1241 | 0.457 | True | 1.0 | - | - |
| BIRC3 | - | - | - | - | no | no | 2644 | 20 | 0.0566 | 0.727 | False | 1.0 | - | - |
| BTRC | - | - | - | - | no | no | 952 | 3 | 0.0263 | 0.836 | False | 0.0 | - | - |
| CARD11 | - | - | - | - | no | no | 1966 | 12 | 0.1005 | 0.808 | False | 0.0 | - | - |
| CASP8 | - | - | - | - | no | no | 3233 | 13 | 0.076 | 0.706 | False | 1.0 | - | - |
| CD40 | - | - | - | - | no | no | 821 | 8 | 0.0257 | 0.717 | False | 0.0 | - | - |
| CFLAR | - | - | - | - | no | no | 3061 | 21 | 0.0931 | 0.528 | False | 1.0 | - | - |
| CHUK | - | - | - | - | no | no | 694 | 2 | 0.0259 | 0.807 | False | 0.0 | - | - |
| COMMD1 | - | - | - | - | no | no | 864 | 2 | 0.0251 | 0.873 | False | 0.0 | - | - |
| CYLD | - | - | - | - | no | no | 613 | 3 | 0.0258 | 0.844 | False | 0.0 | - | - |
| FADD | - | - | - | - | no | no | 2721 | 21 | 0.1034 | 0.523 | False | 1.0 | - | - |
| FBXW11 | - | - | - | - | no | no | 3114 | 18 | 0.0526 | 0.725 | False | 1.0 | - | - |
| ICAM1 | - | - | - | - | no | no | 775 | 1 | 0.0325 | 0.868 | False | 0.0 | - | - |
| IKBKB | - | - | - | - | no | no | 344 | 2 | 0.0269 | 0.805 | False | 0.0 | - | - |
| IKBKE | - | - | - | - | no | no | 499 | 8 | 0.0285 | 0.748 | False | 0.0 | - | - |
| IKBKG | - | - | - | - | no | no | 1302 | 6 | 0.0522 | 0.868 | True | 0.0 | - | - |
| IRAK1 | - | - | - | - | no | no | 345 | 2 | 0.0255 | 0.791 | False | 0.0 | - | - |
| IRAK4 | - | - | - | - | no | no | 851 | 3 | 0.0261 | 0.796 | False | 0.0 | - | - |
| LTBR | - | - | - | - | no | no | 885 | 3 | 0.0258 | 0.726 | False | 0.0 | - | - |
| MALT1 | - | - | - | - | no | no | 820 | 1 | 0.0685 | 0.873 | False | 0.0 | - | - |
| MAP3K14 | - | - | - | - | no | no | 448 | 1 | 0.0258 | 0.871 | False | 0.0 | - | - |
| MAP3K7 | - | - | - | - | no | no | 3363 | 15 | 0.1327 | 0.553 | True | 1.0 | - | - |
| MYD88 | - | - | - | - | no | no | 1449 | 6 | 0.0378 | 0.736 | False | 0.0 | - | - |
| NFKB1 | - | - | - | - | no | no | 3060 | 15 | 0.0937 | 0.788 | False | 1.0 | - | - |
| NFKB2 | - | - | - | - | no | no | 892 | 1 | 0.0325 | 0.876 | False | 0.0 | - | - |
| NFKBIA | - | - | - | - | no | no | 3254 | 12 | 0.0423 | 0.728 | True | 1.0 | - | - |
| NFKBID | - | - | - | - | no | no | 816 | 3 | 0.0394 | 0.812 | False | 0.0 | - | - |
| NFKBIZ | - | - | - | - | no | no | 1081 | 5 | 0.0608 | 0.771 | False | 0.0 | - | - |
| OTULIN | - | - | - | - | no | no | 3342 | 20 | 0.0755 | 0.734 | True | 1.0 | - | - |
| PRKCB | - | - | - | - | no | no | 1777 | 5 | 0.0456 | 0.856 | False | 0.0 | - | - |
| RBCK1 | - | - | - | - | no | no | 1435 | 9 | 0.0528 | 0.805 | False | 0.0 | - | - |
| REL | - | - | - | - | no | no | 2970 | 18 | 0.0882 | 0.655 | False | 1.0 | - | - |
| RELA | - | - | - | - | no | no | 2730 | 12 | 0.0765 | 0.815 | False | 1.0 | - | - |
| RELB | - | - | - | - | no | no | 849 | 4 | 0.0318 | 0.819 | False | 0.0 | - | - |
| RIPK1 | - | - | - | - | no | no | 1690 | 5 | 0.0476 | 0.723 | False | 0.0 | - | - |
| SHARPIN | - | - | - | - | no | no | 2738 | 19 | 0.0443 | 0.567 | False | 1.0 | - | - |
| TAB1 | - | - | - | - | no | no | 587 | 0 | 0.0256 | 0.872 | False | 0.0 | - | - |
| TAB2 | - | - | - | - | no | no | 980 | 4 | 0.0543 | 0.801 | False | 0.0 | - | - |
| TAB3 | - | - | - | - | no | no | 795 | 2 | 0.028 | 0.87 | False | 0.0 | - | - |
| TBK1 | - | - | - | - | no | no | 3022 | 16 | 0.0873 | 0.803 | True | 1.0 | - | - |
| TICAM1 | - | - | - | - | no | no | 2161 | 11 | 0.046 | 0.63 | False | 0.0 | - | - |
| TNFAIP3 | - | - | - | - | no | no | 1177 | 3 | 0.0354 | 0.856 | False | 0.0 | - | - |
| TNFRSF1A | - | - | - | - | no | no | 392 | 2 | 0.0259 | 0.867 | False | 0.0 | - | - |
| TNFRSF1B | - | - | - | - | no | no | 3007 | 25 | 0.1183 | 0.699 | False | 1.0 | - | - |
| TRADD | - | - | - | - | no | no | 1121 | 6 | 0.0423 | 0.81 | False | 1.0 | - | - |
| TRAF1 | - | - | - | - | no | no | 2913 | 24 | 0.1727 | 0.634 | False | 1.0 | - | - |
| TRAF2 | - | - | - | - | no | no | 2784 | 20 | 0.0854 | 0.56 | True | 1.0 | - | - |
| TRAF3 | - | - | - | - | no | no | 367 | 2 | 0.0256 | 0.829 | False | 0.0 | - | - |
| TRAF5 | - | - | - | - | no | no | 1041 | 1 | 0.0272 | 0.873 | False | 0.0 | - | - |
| TRAF6 | - | - | - | - | no | no | 3174 | 19 | 0.115 | 0.366 | False | 1.0 | - | - |
| UBE2V1 | - | - | - | - | no | no | 665 | 4 | 0.0257 | 0.766 | False | 0.0 | - | - |
| XIAP | - | - | - | - | no | no | 2577 | 15 | 0.056 | 0.782 | False | 0.0 | - | - |

Not knocked down in the screen: BCL10, BCL3, BIRC2, BIRC3, BTRC, CARD11, CASP8, CD40, CFLAR, CHUK, COMMD1, CYLD, FADD, FBXW11, ICAM1, IKBKB, IKBKE, IKBKG, IRAK1, IRAK4, LTBR, MALT1, MAP3K14, MAP3K7, MYD88, NFKB1, NFKB2, NFKBIA, NFKBID, NFKBIZ, OTULIN, PRKCB, RBCK1, REL, RELA, RELB, RIPK1, SHARPIN, TAB1, TAB2, TAB3, TBK1, TICAM1, TNFAIP3, TNFRSF1A, TNFRSF1B, TRADD, TRAF1, TRAF2, TRAF3, TRAF5, TRAF6, UBE2V1, XIAP


## DNA damage response and repair

CellGemma's response spread vs the measured number of genes with |z| >= 5: Spearman -0.221 over 37 knockdowns.

| gene | own z | genes z>=3 | genes z>=5 | genes specific z>=5 | triggered | specifically | CellGemma: genes listed | set genes listed | spread | rho generic | own lowered | hit limit | rho cells | rho shuffled |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| PCNA | -9.49 | 1233 | 391 | 313 | yes | yes | 1040 | 11 | 0.0486 | 0.876 | True | 0.0 | - | - |
| XRCC6 | -16.92 | 1520 | 378 | 306 | yes | yes | 654 | 8 | 0.0498 | 0.871 | True | 0.0 | - | - |
| XAB2 | -3.35 | 936 | 225 | 196 | yes | yes | 2643 | 29 | 0.1337 | 0.77 | True | 1.0 | - | - |
| RPA2 | -9.43 | 811 | 199 | 135 | yes | yes | 2022 | 15 | 0.0885 | 0.819 | False | 0.0 | - | - |
| WEE1 | -2.59 | 918 | 124 | 98 | yes | yes | 589 | 1 | 0.0357 | 0.952 | False | 0.0 | - | - |
| CHEK1 | -5.69 | 219 | 70 | 70 | yes | yes | 3181 | 19 | 0.0889 | 0.9 | True | 1.0 | - | - |
| XRCC5 | -18.2 | 580 | 84 | 60 | yes | yes | 319 | 3 | 0.0328 | 0.904 | True | 0.0 | - | - |
| RPA3 | -8.42 | 434 | 84 | 54 | yes | yes | 2394 | 19 | 0.0812 | 0.938 | True | 1.0 | - | - |
| ERCC2 | -5.42 | 357 | 41 | 32 | yes | no | 1587 | 13 | 0.0701 | 0.844 | False | 0.0 | - | - |
| TIMELESS | -6.88 | 367 | 44 | 29 | yes | no | 1241 | 11 | 0.0754 | 0.864 | False | 0.0 | - | - |
| XRCC3 | -3.28 | 527 | 56 | 29 | yes | no | 871 | 6 | 0.036 | 0.895 | False | 0.0 | - | - |
| TOPBP1 | -6.82 | 452 | 40 | 24 | no | no | 215 | 0 | 0.035 | 0.952 | False | 0.0 | - | - |
| RPA1 | -3.9 | 139 | 27 | 19 | no | no | 2925 | 23 | 0.117 | 0.869 | True | 1.0 | - | - |
| RAD51C | -8.64 | 285 | 30 | 18 | no | no | 3143 | 31 | 0.1348 | 0.892 | False | 1.0 | - | - |
| RAD51 | -4.66 | 132 | 25 | 12 | no | no | 373 | 2 | 0.035 | 0.941 | True | 0.0 | - | - |
| CLSPN | -8.69 | 164 | 23 | 11 | no | no | 3240 | 30 | 0.1176 | 0.781 | False | 1.0 | - | - |
| ERCC3 | -4.35 | 120 | 17 | 8 | no | no | 1353 | 17 | 0.118 | 0.695 | False | 0.0 | - | - |
| ATR | -6.08 | 132 | 12 | 6 | no | no | 933 | 7 | 0.0895 | 0.898 | False | 0.0 | - | - |
| RBBP8 | -4.67 | 89 | 8 | 3 | no | no | 415 | 3 | 0.0556 | 0.906 | False | 0.0 | - | - |
| RMI1 | -5.28 | 19 | 4 | 3 | no | no | 3140 | 22 | 0.115 | 0.926 | True | 1.0 | - | - |
| ATRIP | -4.17 | 42 | 4 | 2 | no | no | 901 | 0 | 0.035 | 0.95 | False | 0.0 | - | - |
| BRCA2 | -6.68 | 31 | 5 | 2 | no | no | 3082 | 18 | 0.124 | 0.896 | True | 1.0 | - | - |
| RNF168 | -3.27 | 126 | 2 | 2 | no | no | 898 | 7 | 0.0822 | 0.905 | False | 0.0 | - | - |
| BARD1 | -4.66 | 10 | 1 | 1 | no | no | 3269 | 26 | 0.1402 | 0.912 | False | 1.0 | - | - |
| BRCA1 | -8.17 | 57 | 2 | 1 | no | no | 2081 | 12 | 0.0824 | 0.881 | False | 1.0 | - | - |
| FEN1 | -9.44 | 11 | 1 | 1 | no | no | 2911 | 23 | 0.107 | 0.869 | True | 1.0 | - | - |
| REV3L | -4.11 | 33 | 1 | 1 | no | no | 2967 | 22 | 0.1077 | 0.848 | False | 1.0 | - | - |
| XRCC1 | -5.05 | 6 | 1 | 1 | no | no | 3302 | 24 | 0.113 | 0.868 | True | 1.0 | - | - |
| BRIP1 | -5.21 | 32 | 0 | 0 | no | no | 315 | 2 | 0.035 | 0.941 | False | 0.0 | - | - |
| DDB1 | -6.31 | 35 | 1 | 0 | no | no | 3015 | 21 | 0.1434 | 0.854 | True | 1.0 | - | - |
| H2AX | -7.19 | 12 | 0 | 0 | no | no | 2967 | 25 | 0.1039 | 0.823 | True | 1.0 | - | - |
| MAD2L2 | -8.61 | 5 | 1 | 0 | no | no | 769 | 8 | 0.0511 | 0.892 | True | 0.0 | - | - |
| PALB2 | -4.42 | 51 | 1 | 0 | no | no | 483 | 2 | 0.0376 | 0.905 | False | 0.0 | - | - |
| RAD51D | -3.76 | 16 | 0 | 0 | no | no | 720 | 4 | 0.0351 | 0.935 | False | 0.0 | - | - |
| RNF8 | -7.64 | 4 | 1 | 0 | no | no | 862 | 6 | 0.0989 | 0.912 | False | 0.0 | - | - |
| TIPIN | -6.54 | 41 | 0 | 0 | no | no | 2515 | 21 | 0.114 | 0.886 | True | 1.0 | - | - |
| XRCC2 | -7.69 | 4 | 0 | 0 | no | no | 3102 | 26 | 0.1229 | 0.769 | False | 1.0 | - | - |
| ATM | - | - | - | - | no | no | 3283 | 17 | 0.1147 | 0.814 | False | 1.0 | - | - |
| BLM | - | - | - | - | no | no | 418 | 0 | 0.035 | 0.95 | False | 0.0 | - | - |
| CDC25A | - | - | - | - | no | no | 700 | 4 | 0.0407 | 0.955 | False | 0.0 | - | - |
| CDC25C | - | - | - | - | no | no | 2368 | 26 | 0.1055 | 0.704 | False | 0.0 | - | - |
| CDKN1A | - | - | - | - | no | no | 3038 | 25 | 0.1244 | 0.924 | False | 1.0 | - | - |
| CHEK2 | - | - | - | - | no | no | 3027 | 24 | 0.1268 | 0.771 | False | 1.0 | - | - |
| CUL4A | - | - | - | - | no | no | 794 | 3 | 0.036 | 0.935 | False | 0.0 | - | - |
| DCLRE1C | - | - | - | - | no | no | 2976 | 20 | 0.0868 | 0.898 | False | 1.0 | - | - |
| DDB2 | - | - | - | - | no | no | 294 | 0 | 0.035 | 0.951 | False | 0.0 | - | - |
| DNA2 | - | - | - | - | no | no | 3026 | 20 | 0.0895 | 0.88 | False | 1.0 | - | - |
| EME1 | - | - | - | - | no | no | 2921 | 24 | 0.0867 | 0.872 | False | 1.0 | - | - |
| ERCC1 | - | - | - | - | no | no | 993 | 6 | 0.0517 | 0.933 | False | 0.0 | - | - |
| ERCC4 | - | - | - | - | no | no | 2827 | 16 | 0.0635 | 0.807 | False | 1.0 | - | - |
| ERCC5 | - | - | - | - | no | no | 1642 | 24 | 0.133 | 0.71 | False | 0.0 | - | - |
| ERCC6 | - | - | - | - | no | no | 981 | 10 | 0.1173 | 0.917 | False | 0.0 | - | - |
| ERCC8 | - | - | - | - | no | no | 1683 | 13 | 0.0693 | 0.83 | False | 0.0 | - | - |
| EXO1 | - | - | - | - | no | no | 2885 | 22 | 0.1197 | 0.919 | True | 1.0 | - | - |
| FANCA | - | - | - | - | no | no | 837 | 14 | 0.0786 | 0.793 | False | 0.0 | - | - |
| FANCB | - | - | - | - | no | no | 897 | 6 | 0.0596 | 0.902 | False | 0.0 | - | - |
| FANCC | - | - | - | - | no | no | 2798 | 24 | 0.1641 | 0.861 | False | 1.0 | - | - |
| FANCD2 | - | - | - | - | no | no | 568 | 4 | 0.0694 | 0.903 | False | 0.0 | - | - |
| FANCE | - | - | - | - | no | no | 222 | 1 | 0.035 | 0.939 | False | 0.0 | - | - |
| FANCF | - | - | - | - | no | no | 3023 | 24 | 0.1297 | 0.861 | False | 1.0 | - | - |
| FANCG | - | - | - | - | no | no | 565 | 2 | 0.0433 | 0.951 | False | 0.0 | - | - |
| FANCI | - | - | - | - | no | no | 1124 | 9 | 0.0593 | 0.894 | False | 0.0 | - | - |
| FANCL | - | - | - | - | no | no | 3052 | 31 | 0.1377 | 0.685 | True | 1.0 | - | - |
| FANCM | - | - | - | - | no | no | 3126 | 17 | 0.0876 | 0.798 | False | 1.0 | - | - |
| GADD45A | - | - | - | - | no | no | 3020 | 16 | 0.1008 | 0.909 | False | 1.0 | - | - |
| GEN1 | - | - | - | - | no | no | 2984 | 32 | 0.129 | 0.85 | False | 1.0 | - | - |
| LIG1 | - | - | - | - | no | no | 3061 | 24 | 0.1034 | 0.705 | False | 1.0 | - | - |
| LIG3 | - | - | - | - | no | no | 2935 | 25 | 0.0995 | 0.878 | False | 1.0 | - | - |
| LIG4 | - | - | - | - | no | no | 1650 | 12 | 0.076 | 0.948 | False | 0.0 | - | - |
| MDM2 | - | - | - | - | no | no | 2971 | 23 | 0.1241 | 0.824 | False | 1.0 | - | - |
| MDM4 | - | - | - | - | no | no | 754 | 10 | 0.0965 | 0.906 | False | 0.0 | - | - |
| MLH1 | - | - | - | - | no | no | 354 | 1 | 0.0403 | 0.95 | False | 0.0 | - | - |
| MPG | - | - | - | - | no | no | 734 | 4 | 0.0448 | 0.871 | False | 0.0 | - | - |
| MRE11 | - | - | - | - | no | no | 846 | 3 | 0.0469 | 0.905 | False | 0.0 | - | - |
| MSH2 | - | - | - | - | no | no | 2633 | 23 | 0.1312 | 0.867 | True | 1.0 | - | - |
| MSH3 | - | - | - | - | no | no | 3030 | 26 | 0.0998 | 0.811 | True | 1.0 | - | - |
| MSH6 | - | - | - | - | no | no | 2546 | 17 | 0.0987 | 0.908 | False | 1.0 | - | - |
| MUS81 | - | - | - | - | no | no | 3153 | 17 | 0.0881 | 0.771 | False | 1.0 | - | - |
| MUTYH | - | - | - | - | no | no | 1293 | 13 | 0.055 | 0.834 | False | 1.0 | - | - |
| NBN | - | - | - | - | no | no | 373 | 1 | 0.035 | 0.94 | False | 0.0 | - | - |
| NEIL1 | - | - | - | - | no | no | 3070 | 31 | 0.1918 | 0.768 | False | 1.0 | - | - |
| NHEJ1 | - | - | - | - | no | no | 869 | 1 | 0.0357 | 0.951 | False | 0.0 | - | - |
| NTHL1 | - | - | - | - | no | no | 1131 | 7 | 0.0873 | 0.885 | True | 0.0 | - | - |
| OGG1 | - | - | - | - | no | no | 1026 | 6 | 0.0581 | 0.915 | False | 0.0 | - | - |
| PARP1 | - | - | - | - | no | no | 3128 | 32 | 0.1544 | 0.774 | True | 1.0 | - | - |
| PAXX | - | - | - | - | no | no | 698 | 9 | 0.0391 | 0.8 | False | 0.0 | - | - |
| PMS1 | - | - | - | - | no | no | 327 | 1 | 0.0348 | 0.948 | False | 0.0 | - | - |
| PMS2 | - | - | - | - | no | no | 725 | 3 | 0.0366 | 0.951 | False | 0.0 | - | - |
| POLB | - | - | - | - | no | no | 762 | 4 | 0.0355 | 0.946 | True | 0.0 | - | - |
| POLH | - | - | - | - | no | no | 1323 | 12 | 0.0616 | 0.894 | False | 0.0 | - | - |
| POLI | - | - | - | - | no | no | 3011 | 18 | 0.0491 | 0.871 | False | 1.0 | - | - |
| POLK | - | - | - | - | no | no | 1523 | 10 | 0.0598 | 0.91 | False | 0.0 | - | - |
| POLQ | - | - | - | - | no | no | 1012 | 5 | 0.042 | 0.937 | False | 0.0 | - | - |
| PPM1D | - | - | - | - | no | no | 718 | 4 | 0.0626 | 0.938 | False | 0.0 | - | - |
| PRKDC | - | - | - | - | no | no | 264 | 5 | 0.0338 | 0.885 | True | 0.0 | - | - |
| RAD18 | - | - | - | - | no | no | 2940 | 27 | 0.1136 | 0.797 | True | 0.0 | - | - |
| RAD23B | - | - | - | - | no | no | 1035 | 11 | 0.085 | 0.919 | True | 0.0 | - | - |
| RAD50 | - | - | - | - | no | no | 135 | 2 | 0.0328 | 0.891 | False | 0.0 | - | - |
| RAD51B | - | - | - | - | no | no | 380 | 2 | 0.0341 | 0.894 | False | 0.0 | - | - |
| RAD52 | - | - | - | - | no | no | 344 | 0 | 0.035 | 0.951 | False | 0.0 | - | - |
| RAD54L | - | - | - | - | no | no | 2394 | 24 | 0.1329 | 0.836 | True | 0.0 | - | - |
| REV1 | - | - | - | - | no | no | 2107 | 13 | 0.0981 | 0.893 | False | 1.0 | - | - |
| RMI2 | - | - | - | - | no | no | 3020 | 19 | 0.079 | 0.854 | False | 1.0 | - | - |
| SLX4 | - | - | - | - | no | no | 2995 | 29 | 0.1307 | 0.887 | False | 1.0 | - | - |
| TDG | - | - | - | - | no | no | 1037 | 7 | 0.0384 | 0.856 | True | 0.0 | - | - |
| TP53 | - | - | - | - | no | no | 2801 | 27 | 0.1312 | 0.858 | False | 1.0 | - | - |
| TP53BP1 | - | - | - | - | no | no | 1411 | 9 | 0.0437 | 0.897 | False | 0.0 | - | - |
| UBE2A | - | - | - | - | no | no | 546 | 2 | 0.0389 | 0.889 | False | 0.0 | - | - |
| UBE2B | - | - | - | - | no | no | 2229 | 26 | 0.12 | 0.65 | True | 1.0 | - | - |
| UBE2T | - | - | - | - | no | no | 2940 | 34 | 0.1015 | 0.835 | True | 1.0 | - | - |
| UNG | - | - | - | - | no | no | 2112 | 19 | 0.134 | 0.903 | True | 1.0 | - | - |
| USP1 | - | - | - | - | no | no | 3013 | 25 | 0.0958 | 0.826 | True | 1.0 | - | - |
| WDR48 | - | - | - | - | no | no | 543 | 4 | 0.0734 | 0.901 | False | 0.0 | - | - |
| WRN | - | - | - | - | no | no | 740 | 5 | 0.0433 | 0.908 | False | 0.0 | - | - |
| XPA | - | - | - | - | no | no | 1192 | 6 | 0.055 | 0.95 | True | 0.0 | - | - |
| XPC | - | - | - | - | no | no | 1483 | 16 | 0.1005 | 0.773 | False | 0.0 | - | - |
| XRCC4 | - | - | - | - | no | no | 3162 | 31 | 0.1213 | 0.823 | True | 1.0 | - | - |

Not knocked down in the screen: ATM, BLM, CDC25A, CDC25C, CDKN1A, CHEK2, CUL4A, DCLRE1C, DDB2, DNA2, EME1, ERCC1, ERCC4, ERCC5, ERCC6, ERCC8, EXO1, FANCA, FANCB, FANCC, FANCD2, FANCE, FANCF, FANCG, FANCI, FANCL, FANCM, GADD45A, GEN1, LIG1, LIG3, LIG4, MDM2, MDM4, MLH1, MPG, MRE11, MSH2, MSH3, MSH6, MUS81, MUTYH, NBN, NEIL1, NHEJ1, NTHL1, OGG1, PARP1, PAXX, PMS1, PMS2, POLB, POLH, POLI, POLK, POLQ, PPM1D, PRKDC, RAD18, RAD23B, RAD50, RAD51B, RAD52, RAD54L, REV1, RMI2, SLX4, TDG, TP53, TP53BP1, UBE2A, UBE2B, UBE2T, UNG, USP1, WDR48, WRN, XPA, XPC, XRCC4


## JAK-STAT signalling

CellGemma's response spread vs the measured number of genes with |z| >= 5: Spearman -0.409 over 9 knockdowns.

| gene | own z | genes z>=3 | genes z>=5 | genes specific z>=5 | triggered | specifically | CellGemma: genes listed | set genes listed | spread | rho generic | own lowered | hit limit | rho cells | rho shuffled |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| BCR | -1.34 | 837 | 234 | 179 | yes | yes | 2442 | 17 | 0.1103 | 0.439 | True | 1.0 | - | - |
| PIAS4 | -1.72 | 455 | 111 | 71 | yes | yes | 1707 | 10 | 0.115 | 0.818 | True | 0.0 | - | - |
| MYC | -2.41 | 430 | 58 | 31 | yes | no | 480 | 2 | 0.0316 | 0.834 | True | 0.0 | - | - |
| GRB2 | -2.49 | 145 | 14 | 15 | no | no | 2437 | 15 | 0.0718 | 0.635 | False | 1.0 | - | - |
| MCL1 | -4.8 | 50 | 0 | 4 | no | no | 3041 | 27 | 0.0694 | 0.807 | False | 1.0 | - | - |
| BCL2L1 | -3.63 | 9 | 2 | 1 | no | no | 689 | 4 | 0.0589 | 0.659 | False | 0.0 | - | - |
| CCND1 | - | 8 | 0 | 0 | no | no | 3033 | 22 | 0.1269 | 0.662 | False | 1.0 | - | - |
| CRKL | -10.78 | 11 | 0 | 0 | no | no | 3003 | 22 | 0.1631 | 0.7 | True | 1.0 | - | - |
| STAT5A | -6.17 | 9 | 0 | 0 | no | no | 2929 | 22 | 0.222 | 0.75 | True | 1.0 | - | - |
| ABL1 | - | - | - | - | no | no | 2131 | 11 | 0.1451 | 0.838 | False | 0.0 | - | - |
| AKT1 | - | - | - | - | no | no | 2686 | 18 | 0.1151 | 0.689 | False | 0.0 | - | - |
| CCND2 | - | - | - | - | no | no | 819 | 2 | 0.0382 | 0.867 | False | 0.0 | - | - |
| CISH | - | - | - | - | no | no | 3008 | 19 | 0.1621 | 0.622 | False | 1.0 | - | - |
| CSF2RB | - | - | - | - | no | no | 3534 | 19 | 0.1665 | 0.67 | False | 1.0 | - | - |
| EPO | - | - | - | - | no | no | 720 | 4 | 0.107 | 0.802 | False | 0.0 | - | - |
| EPOR | - | - | - | - | no | no | 2931 | 19 | 0.1923 | 0.766 | False | 1.0 | - | - |
| GHR | - | - | - | - | no | no | 2914 | 18 | 0.2084 | 0.665 | False | 1.0 | - | - |
| IFNAR1 | - | - | - | - | no | no | 2409 | 13 | 0.1072 | 0.716 | False | 0.0 | - | - |
| IFNAR2 | - | - | - | - | no | no | 2855 | 16 | 0.1757 | 0.842 | False | 0.0 | - | - |
| IFNGR1 | - | - | - | - | no | no | 1837 | 9 | 0.0787 | 0.586 | False | 0.0 | - | - |
| IFNGR2 | - | - | - | - | no | no | 1474 | 8 | 0.1265 | 0.855 | False | 0.0 | - | - |
| IL10RB | - | - | - | - | no | no | 436 | 2 | 0.0415 | 0.88 | False | 0.0 | - | - |
| IL2RG | - | - | - | - | no | no | 2852 | 21 | 0.2114 | 0.763 | False | 1.0 | - | - |
| IL6ST | - | - | - | - | no | no | 3034 | 24 | 0.2033 | 0.796 | False | 1.0 | - | - |
| IRF1 | - | - | - | - | no | no | 3291 | 18 | 0.1103 | 0.515 | False | 1.0 | - | - |
| JAK1 | - | - | - | - | no | no | 1308 | 8 | 0.1204 | 0.741 | False | 0.0 | - | - |
| JAK2 | - | - | - | - | no | no | 3121 | 20 | 0.124 | 0.486 | False | 1.0 | - | - |
| JAK3 | - | - | - | - | no | no | 811 | 9 | 0.0914 | 0.767 | False | 0.0 | - | - |
| LCK | - | - | - | - | no | no | 1081 | 8 | 0.0706 | 0.713 | False | 0.0 | - | - |
| LEPR | - | - | - | - | no | no | 3068 | 18 | 0.1677 | 0.606 | True | 1.0 | - | - |
| LYN | - | - | - | - | no | no | 1024 | 7 | 0.103 | 0.66 | False | 0.0 | - | - |
| MPL | - | - | - | - | no | no | 2845 | 25 | 0.1532 | 0.601 | False | 1.0 | - | - |
| PIAS1 | - | - | - | - | no | no | 2434 | 13 | 0.1456 | 0.736 | False | 0.0 | - | - |
| PIAS3 | - | - | - | - | no | no | 373 | 1 | 0.0382 | 0.878 | False | 0.0 | - | - |
| PIK3CA | - | - | - | - | no | no | 864 | 2 | 0.047 | 0.827 | False | 0.0 | - | - |
| PIK3R1 | - | - | - | - | no | no | 1396 | 6 | 0.0567 | 0.84 | False | 0.0 | - | - |
| PIM1 | - | - | - | - | no | no | 687 | 3 | 0.0595 | 0.664 | False | 0.0 | - | - |
| PRLR | - | - | - | - | no | no | 337 | 2 | 0.0385 | 0.783 | False | 0.0 | - | - |
| PTPN1 | - | - | - | - | no | no | 432 | 4 | 0.0477 | 0.823 | False | 0.0 | - | - |
| PTPN11 | - | - | - | - | no | no | 265 | 2 | 0.0389 | 0.862 | False | 0.0 | - | - |
| PTPN2 | - | - | - | - | no | no | 841 | 4 | 0.0804 | 0.846 | False | 0.0 | - | - |
| PTPN6 | - | - | - | - | no | no | 948 | 9 | 0.1124 | 0.754 | False | 0.0 | - | - |
| SH2B3 | - | - | - | - | no | no | 2902 | 23 | 0.1869 | 0.527 | False | 1.0 | - | - |
| SOCS1 | - | - | - | - | no | no | 791 | 5 | 0.0697 | 0.813 | False | 0.0 | - | - |
| SOCS2 | - | - | - | - | no | no | 3146 | 18 | 0.1226 | 0.451 | False | 1.0 | - | - |
| SOCS3 | - | - | - | - | no | no | 3144 | 14 | 0.1081 | 0.793 | False | 1.0 | - | - |
| SOS1 | - | - | - | - | no | no | 3084 | 21 | 0.0736 | 0.793 | False | 1.0 | - | - |
| STAT1 | - | - | - | - | no | no | 398 | 2 | 0.0727 | 0.88 | False | 0.0 | - | - |
| STAT2 | - | - | - | - | no | no | 725 | 5 | 0.0593 | 0.832 | False | 0.0 | - | - |
| STAT3 | - | - | - | - | no | no | 1764 | 11 | 0.1307 | 0.72 | False | 0.0 | - | - |
| STAT4 | - | - | - | - | no | no | 1513 | 10 | 0.0834 | 0.627 | False | 0.0 | - | - |
| STAT5B | - | - | - | - | no | no | 2893 | 16 | 0.2155 | 0.901 | True | 1.0 | - | - |
| STAT6 | - | - | - | - | no | no | 304 | 2 | 0.0391 | 0.885 | True | 0.0 | - | - |
| TYK2 | - | - | - | - | no | no | 1802 | 14 | 0.1464 | 0.777 | False | 0.0 | - | - |

Not knocked down in the screen: ABL1, AKT1, CCND2, CISH, CSF2RB, EPO, EPOR, GHR, IFNAR1, IFNAR2, IFNGR1, IFNGR2, IL10RB, IL2RG, IL6ST, IRF1, JAK1, JAK2, JAK3, LCK, LEPR, LYN, MPL, PIAS1, PIAS3, PIK3CA, PIK3R1, PIM1, PRLR, PTPN1, PTPN11, PTPN2, PTPN6, SH2B3, SOCS1, SOCS2, SOCS3, SOS1, STAT1, STAT2, STAT3, STAT4, STAT5B, STAT6, TYK2


## CAR T signalling (curated, extended nodes)

| gene | own z | genes z>=3 | genes z>=5 | genes specific z>=5 | triggered | specifically | CellGemma: genes listed | set genes listed | spread | rho generic | own lowered | hit limit | rho cells | rho shuffled |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| MTOR | -4.85 | 686 | 153 | 116 | yes | yes | - | - | - | - | - | - | - | - |
| BCL2L1 | -3.63 | 9 | 2 | 1 | no | no | - | - | - | - | - | - | - | - |
| STAT5A | -6.17 | 9 | 0 | 0 | no | no | - | - | - | - | - | - | - | - |

Not knocked down in the screen: LCK, PIK3CD, TRAF1, TRAF2, ZAP70, LAT, LCP2, ITK, PLCG1, PPP3CA, NFATC1, RASGRP1, NRAS, RAF1, MAP2K1, MAPK1, FOS, JUN, PRKCQ, CARD11, BCL10, MALT1, IKBKB, NFKBIA, RELA, AKT1, PTEN, FOXO1, TCF7, IL2, TNF, IFNG, TBX21, GZMB, PRF1, EOMES, IL2RA, NR4A1, TOX, PDCD1, HAVCR2, LAG3


## GPNMB / thyroid (curated, extended nodes)

| gene | own z | genes z>=3 | genes z>=5 | genes specific z>=5 | triggered | specifically | CellGemma: genes listed | set genes listed | spread | rho generic | own lowered | hit limit | rho cells | rho shuffled |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| MTOR | -4.85 | 686 | 153 | 116 | yes | yes | - | - | - | - | - | - | - | - |

Not knocked down in the screen: EGFR, SOS1, KRAS, RET, EPHA2, AKT1, NF1, BRAF, RAF1, MAP2K1, MAPK1, MAPK3, DUSP6, ETV4, MITF, GPNMB, PIK3CB, PTEN, TFEB, TFE3, BMP4, BMPR1A, BMPR1B, ACVR1, SMAD1, SMAD5, ID1, ID3, SMAD6, ADAM10

