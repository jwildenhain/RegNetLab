# Which knockdowns raise the readout? Inducer ranking on the CellGemma-report networks

The report's task is a ranking: which perturbations raise a surface antigen (GPNMB) so that CAR T cells can kill the tumour cells. This page scores how well the networks that the 25 algorithms infer from a simulated
screen rank the knockdowns of the curated networks (`cellgemma_cases.md`: `gpnmb_thyroid` and `car_t_signaling`, `supported` and `extended`), and compares them with two references: reading the measured effect of each knockdown off the screen,
and the true network used the same way. Script: `scripts/score_cellgemma_inducers.py`; results: `cellgemma_inducers.json` (10 seeds), `cellgemma_inducers_edges_2n.json` and `cellgemma_inducers_edges_dense.json` (sensitivity, 4 seeds).

## What is scored

- **Truth**: the simulator's steady-state total effect of every single-gene knockdown on a readout gene (GPNMB mRNA, surface GPNMB; IL2, IFNG, GZMB, PDCD1, TOX on CAR T). A knockdown is an *inducer* when that effect is at least +0.1, the simulator's own threshold for an effect.
  Readouts with no inducer in a seed (GZMB and PDCD1 on `supported` CAR T, 0.2 per seed) add nothing to that seed's average. Inducers per readout are listed above each table.
- **Screen**: every gene knocked down, 100 cells per knockdown, droplet measurement, calibrated ACE estimate (the same screens as `cellgemma_cases.md`, seeds 1-10), every registered algorithm fitted to the same (X, U).
- **Rankings from an inferred network** (signed S[regulator, target]): `direct` is minus the signed edge from the knocked-down gene into the readout. `propagated` is minus the response of the readout to a unit drive on the knocked-down gene in the linear model x = W^T x + drive,
  with W the algorithm's strongest K edges rescaled to spectral radius 0.8. K is the number of true edges, which an analyst would not know (sensitivity below).
- **References**: *measured* = the measured log-fold change of the readout in each knockdown, no network involved; *oracle* = the true signed network ranked the same two ways; *chance* = random scores.
- **Metrics** (per readout and seed, then averaged over the readouts of a seed, then over seeds): AUROC of the inducers against the other knockdowns; recall of the inducers among the five top-ranked knockdowns (out of min(5, number of inducers));
  the rank of the strongest true inducer (1 = first); Spearman correlation with the true effects of all knockdowns; AUROC of the unsigned score for knockdowns that move the readout in either direction ("movers"). The two "minus measured" columns are paired differences
  with a bootstrap 95% interval over the seeds. The AUROC interval is the same bootstrap.
- **Sign convention**: nine algorithms return the opposite sign of the edge on ACE screens (the fraction of their recovered true edges with the right sign is 0.00-0.05: `s2g`, `g2s`, `vote`, `score_vote`, `mean_difference`, `sfinn`, `causalgrn`, `deeprig`, `dmdgrn`; `mean_difference` is
  the effect of the knockdown, which has the opposite sign of the edge). Each algorithm's sign is fixed per seed on a screen of a *different* random modular network of the same size (multiply by -1 when under half of the recovered true edges have the right sign there), so the scored
  network's truth is not used; "(sign flipped)" marks it. For algorithms that recover few true edges (`arachne`, `fast`, `by_chance`) this calibration is noise.
- **Not possible: held-out knockdowns.** These algorithms identify a gene's outgoing edges only from its own knockdown (`grn_sim.inference.partial`), so a knockdown that was not measured cannot be ranked. This is the best case for the algorithms: every gene was knocked down.

## What stands out

1. **Reading the screen already finds the inducers.** The measured log-fold change ranks them with AUROC 0.87 (`gpnmb_thyroid` supported), 0.93 (extended), 0.88 and 0.88 (CAR T, wide intervals: few inducers per readout), top-5 recall 0.66, 0.82, 0.72 and 0.75, and ranks the strongest inducer at 1.3-6.7.
2. **A network inferred from the same screen matches that, and only once beats it.** Counting the 25 algorithms (random baselines included) by the interval of the paired AUROC difference to the measured ranking: better / no different / worse is 1 / 9 / 15 on GPNMB `supported`, 0 / 7 / 18 on GPNMB `extended`,
   0 / 6 / 19 on CAR T `supported` and 0 / 4 / 21 on CAR T `extended`. The one gain is `nir` on GPNMB `supported`: AUROC 0.94 against 0.87 (+0.06 [+0.02, +0.11]) and top-5 recall 0.92 against 0.66 (+0.26 [+0.15, +0.37]); its strongest inducer ranks 2.5 against 2.2.
   The next best are within the noise of the measured ranking: `s2g` and `inspre` 0.87 and 0.86 on GPNMB `supported`, `inspre` 0.94 and `score_vote` 0.92 on `extended`, `s2g` 0.88 / 0.85 and `ridge_cv` 0.87 / 0.81 on CAR T.
3. **The ceiling is high on the GPNMB networks and not on CAR T.** The true signed network, propagated the same way, reaches AUROC 0.98 and 0.99 on GPNMB (+0.10 and +0.06 over measured), so the best inferred network (0.94 on both) is 0.04-0.05 below the truth and the next ones 0.07-0.12 below.
   On CAR T the true network gives 0.82 and 0.77, no better than measured (-0.05 [-0.16, +0.08], -0.11 [-0.26, +0.04]), only its top-5 recall is higher on `supported` (+0.19 [+0.07, +0.34]). The linear propagation of a dense kinase network with feedback is a poor model of the Hill dynamics, whatever network goes in.
4. **Ranking by direct edges into the readout is poor even with the true edges** (AUROC 0.67 and 0.68 on GPNMB, 0.61 on CAR T). Finding the regulators of the antigen (the "into GPNMB" columns of `cellgemma_cases.md`) is not the same as finding the knockdowns that raise it.
5. **Many algorithms are at or below chance** (`fast`, `grnboost`, `gene_features`, `by_chance`, `arachne`, `dmdgrn`, `cpa_lite`; `grnboost` is below it, AUROC 0.26-0.42): see the tables. Edge recovery (AUPR, `cellgemma_cases.md`) and inducer ranking order the 25 algorithms similarly (rank correlation 0.71, 0.88, 0.78 and 0.72 on the four networks);
   `ridge_cv` and `s2g` lead both, `nir` and `inspre` move up on the GPNMB networks, `sfinn` and `atlasshift` enter the top three on CAR T.
6. **Differences under about 0.1 cannot be resolved.** The chance row has an AUROC of 0.46-0.56 with an interval of about ±0.1, and the measured ranking's own interval on CAR T is [0.78, 0.95]. Ten seeds, 0.2-10 inducers per readout on average (up to 22 for IL2).

Sensitivity to the number of edges kept for the propagation (supported networks, seeds 1-4, AUROC propagated for K = true edges / 2n / all edges): `nir` 0.96 / 0.96 / 0.96 and `s2g` 0.86 / 0.87 / 0.95 on GPNMB, `s2g` 0.88 / 0.87 / 0.83 and `ridge_cv` 0.83 / 0.85 / 0.72 and `sfinn`
0.84 / 0.85 / 0.59 on CAR T. The rank correlation of the 25 algorithms with the K = true edges ranking is 0.94 and 0.95 for 2n, 0.86 and 0.73 for all edges; the best algorithm does not change (`nir` on GPNMB, `s2g` on CAR T). Keeping every edge helps some fits (`s2g`, `genie3` on GPNMB) and hurts the dense ones on CAR T.

Not done: the same task on real data; CellGemma's own ranking of these knockdowns (the model predicts expression, not networks, and the GPU is busy with the pathway pilot); a threshold other than +0.1; other propagation models (a nonlinear one would be the natural next step for CAR T).

## Reproduce

```
python scripts/score_cellgemma_inducers.py --seeds 10 --out docs/results/cellgemma_inducers.json
python scripts/score_cellgemma_inducers.py --render docs/results/cellgemma_inducers.json      # the tables below
python scripts/score_cellgemma_inducers.py --variants supported --seeds 4 --edges-kept 2n --out docs/results/cellgemma_inducers_edges_2n.json     # likewise: dense
```

## Tables (mean over seeds of the mean over readouts; intervals are bootstrap 95% over seeds; sorted by propagated AUROC)

### gpnmb_thyroid / supported: 10 seeds

Inducers per readout (true total effect >= +0.1, knockdowns other than the readout itself): GPNMB 4.6 (range 1-8, 30 knockdowns); GPNMB_surf 2.1 (range 1-4, 30 knockdowns)

| ranking | AUROC direct | AUROC propagated (95% CI over seeds) | AUROC propagated minus measured (95% CI) | top-5 recall (prop.) | top-5 recall minus measured (95% CI) | rank of the strongest inducer (prop.) | Spearman (prop.) | movers AUROC (prop.) | sign right among recovered edges (raw / after the convention) |
|---|---|---|---|---|---|---|---|---|---|
| oracle: the true signed network | 0.67 | 0.98 [0.96, 0.99] | +0.10 [+0.07, +0.14] | 0.89 | +0.23 [+0.12, +0.35] | 1.4 | 0.91 | 0.96 | - / - |
| `nir` | 0.69 | 0.94 [0.91, 0.96] | +0.06 [+0.02, +0.11] | 0.92 | +0.26 [+0.15, +0.37] | 2.5 | 0.62 | 0.85 | 1.00 / 1.00 |
| measured log-fold change (no network) | 0.87 [0.83, 0.91] | - | - | 0.66 | - | 2.2 | 0.67 | 0.81 | - |
| `s2g` (sign flipped) | 0.64 | 0.87 [0.80, 0.92] | -0.01 [-0.08, +0.06] | 0.76 | +0.10 [-0.00, +0.20] | 4.8 | 0.61 | 0.84 | 0.00 / 1.00 |
| `inspre` | 0.73 | 0.86 [0.80, 0.92] | -0.01 [-0.08, +0.06] | 0.70 | +0.04 [-0.11, +0.18] | 3.4 | 0.63 | 0.86 | 1.00 / 1.00 |
| `score_vote` (sign flipped) | 0.67 | 0.85 [0.79, 0.91] | -0.02 [-0.09, +0.06] | 0.65 | -0.02 [-0.18, +0.15] | 4.5 | 0.71 | 0.84 | 0.00 / 1.00 |
| `genie3` | 0.77 | 0.82 [0.71, 0.91] | -0.05 [-0.17, +0.06] | 0.70 | +0.04 [-0.13, +0.21] | 4.2 | 0.48 | 0.78 | 0.89 / 0.89 |
| `deeprig` (sign flipped) | 0.88 | 0.79 [0.70, 0.88] | -0.08 [-0.19, +0.03] | 0.70 | +0.04 [-0.16, +0.24] | 5.2 | 0.43 | 0.76 | 0.01 / 0.99 |
| `causalgrn` (sign flipped) | 0.84 | 0.78 [0.68, 0.87] | -0.10 [-0.20, +0.02] | 0.63 | -0.03 [-0.18, +0.14] | 4.3 | 0.37 | 0.78 | 0.00 / 1.00 |
| `ridge_cv` | 0.64 | 0.77 [0.65, 0.87] | -0.10 [-0.22, +0.01] | 0.57 | -0.09 [-0.24, +0.07] | 6.8 | 0.40 | 0.72 | 1.00 / 1.00 |
| `mean_difference` (sign flipped) | 0.87 | 0.76 [0.68, 0.85] | -0.11 [-0.21, -0.00] | 0.68 | +0.02 [-0.14, +0.18] | 4.2 | 0.39 | 0.80 | 0.00 / 1.00 |
| `netdeconv` | 0.77 | 0.76 [0.68, 0.83] | -0.11 [-0.19, -0.04] | 0.63 | -0.03 [-0.18, +0.13] | 4.2 | 0.28 | 0.64 | 0.90 / 0.90 |
| `pearson` | 0.82 | 0.74 [0.66, 0.85] | -0.13 [-0.22, -0.02] | 0.56 | -0.10 [-0.28, +0.11] | 7.9 | 0.33 | 0.65 | 0.88 / 0.88 |
| `notears` | 0.68 | 0.74 [0.59, 0.89] | -0.13 [-0.29, +0.03] | 0.63 | -0.03 [-0.23, +0.19] | 11.2 | 0.51 | 0.77 | 0.96 / 0.96 |
| `llc_mean` | 0.69 | 0.74 [0.64, 0.84] | -0.13 [-0.23, -0.02] | 0.65 | -0.01 [-0.17, +0.15] | 6.6 | 0.39 | 0.73 | 0.99 / 0.99 |
| `cellbox` | 0.68 | 0.73 [0.67, 0.80] | -0.14 [-0.21, -0.06] | 0.50 | -0.16 [-0.26, -0.06] | 6.5 | 0.36 | 0.66 | 0.99 / 0.99 |
| `vote` (sign flipped) | 0.66 | 0.73 [0.67, 0.79] | -0.14 [-0.21, -0.07] | 0.50 | -0.16 [-0.29, -0.03] | 6.7 | 0.56 | 0.73 | 0.00 / 0.89 |
| `atlasshift` | 0.86 | 0.72 [0.61, 0.82] | -0.15 [-0.27, -0.02] | 0.63 | -0.03 [-0.23, +0.16] | 6.5 | 0.29 | 0.72 | 0.99 / 0.99 |
| `g2s` (sign flipped) | 0.66 | 0.72 [0.66, 0.79] | -0.15 [-0.23, -0.07] | 0.52 | -0.14 [-0.29, -0.00] | 6.6 | 0.56 | 0.73 | 0.00 / 0.89 |
| `sfinn` (sign flipped) | 0.86 | 0.71 [0.61, 0.81] | -0.16 [-0.28, -0.04] | 0.56 | -0.10 [-0.25, +0.06] | 6.3 | 0.29 | 0.75 | 0.00 / 1.00 |
| `dmdgrn` (sign flipped) | 0.61 | 0.61 [0.51, 0.70] | -0.26 [-0.37, -0.17] | 0.39 | -0.27 [-0.42, -0.12] | 12.4 | 0.05 | 0.60 | 0.05 / 0.85 |
| `cpa_lite` | 0.62 | 0.60 [0.53, 0.67] | -0.27 [-0.34, -0.20] | 0.38 | -0.28 [-0.45, -0.11] | 12.8 | 0.12 | 0.58 | 0.92 / 0.92 |
| `by_chance` | 0.50 | 0.56 [0.52, 0.60] | -0.31 [-0.36, -0.26] | 0.04 | -0.62 [-0.72, -0.54] | 11.7 | -0.10 | 0.32 | 0.50 / 0.50 |
| `arachne` (sign flipped) | 0.52 | 0.53 [0.42, 0.64] | -0.34 [-0.48, -0.22] | 0.34 | -0.32 [-0.50, -0.16] | 17.2 | 0.07 | 0.73 | 0.62 / 0.34 |
| chance | 0.49 [0.40, 0.58] | - | - | 0.19 | - | 16.6 | -0.01 | 0.48 | - |
| `gene_features` | 0.35 | 0.46 [0.35, 0.56] | -0.41 [-0.53, -0.31] | 0.11 | -0.55 [-0.63, -0.46] | 19.9 | -0.07 | 0.54 | 0.19 / 0.23 |
| `fast` | 0.42 | 0.44 [0.38, 0.50] | -0.43 [-0.52, -0.35] | 0.12 | -0.54 [-0.68, -0.41] | 19.9 | 0.02 | 0.51 | 0.88 / 0.76 |
| `grnboost` | 0.39 | 0.26 [0.17, 0.35] | -0.62 [-0.72, -0.52] | 0.04 | -0.62 [-0.72, -0.54] | 26.9 | 0.02 | 0.72 | 0.57 / 0.57 |

### gpnmb_thyroid / extended: 10 seeds

Inducers per readout (true total effect >= +0.1, knockdowns other than the readout itself): GPNMB 8.1 (range 3-11, 31 knockdowns); GPNMB_surf 2.7 (range 1-8, 31 knockdowns)

| ranking | AUROC direct | AUROC propagated (95% CI over seeds) | AUROC propagated minus measured (95% CI) | top-5 recall (prop.) | top-5 recall minus measured (95% CI) | rank of the strongest inducer (prop.) | Spearman (prop.) | movers AUROC (prop.) | sign right among recovered edges (raw / after the convention) |
|---|---|---|---|---|---|---|---|---|---|
| oracle: the true signed network | 0.68 | 0.99 [0.98, 1.00] | +0.06 [+0.03, +0.09] | 0.98 | +0.16 [+0.07, +0.25] | 1.1 | 0.89 | 0.96 | - / - |
| `inspre` | 0.71 | 0.94 [0.88, 0.98] | +0.01 [-0.03, +0.04] | 0.90 | +0.08 [-0.02, +0.18] | 1.6 | 0.79 | 0.89 | 1.00 / 1.00 |
| measured log-fold change (no network) | 0.93 [0.90, 0.96] | - | - | 0.82 | - | 1.3 | 0.75 | 0.82 | - |
| `score_vote` (sign flipped) | 0.68 | 0.92 [0.89, 0.94] | -0.01 [-0.04, +0.01] | 0.82 | +0.01 [-0.12, +0.12] | 2.1 | 0.76 | 0.84 | 0.00 / 0.98 |
| `s2g` (sign flipped) | 0.66 | 0.91 [0.86, 0.95] | -0.02 [-0.08, +0.02] | 0.84 | +0.02 [-0.04, +0.10] | 1.9 | 0.66 | 0.84 | 0.00 / 1.00 |
| `llc_mean` | 0.71 | 0.90 [0.84, 0.95] | -0.04 [-0.09, +0.03] | 0.86 | +0.05 [-0.05, +0.16] | 1.6 | 0.64 | 0.84 | 0.99 / 0.99 |
| `vote` (sign flipped) | 0.67 | 0.89 [0.84, 0.93] | -0.04 [-0.10, -0.00] | 0.86 | +0.04 [-0.08, +0.14] | 2.4 | 0.71 | 0.81 | 0.00 / 0.90 |
| `cellbox` | 0.69 | 0.88 [0.82, 0.94] | -0.05 [-0.13, +0.01] | 0.83 | +0.01 [-0.12, +0.13] | 1.6 | 0.63 | 0.84 | 1.00 / 1.00 |
| `g2s` (sign flipped) | 0.67 | 0.88 [0.83, 0.92] | -0.05 [-0.11, -0.01] | 0.80 | -0.02 [-0.13, +0.06] | 2.8 | 0.70 | 0.79 | 0.00 / 0.90 |
| `notears` | 0.72 | 0.87 [0.82, 0.92] | -0.06 [-0.10, -0.02] | 0.79 | -0.02 [-0.12, +0.08] | 2.6 | 0.63 | 0.78 | 0.99 / 0.99 |
| `ridge_cv` | 0.62 | 0.86 [0.77, 0.93] | -0.07 [-0.17, +0.00] | 0.74 | -0.08 [-0.24, +0.07] | 3.2 | 0.63 | 0.81 | 1.00 / 1.00 |
| `causalgrn` (sign flipped) | 0.91 | 0.85 [0.79, 0.91] | -0.08 [-0.15, -0.01] | 0.82 | -0.00 [-0.13, +0.12] | 1.6 | 0.54 | 0.80 | 0.01 / 0.99 |
| `nir` | 0.66 | 0.85 [0.80, 0.89] | -0.09 [-0.14, -0.03] | 0.83 | +0.01 [-0.11, +0.13] | 2.6 | 0.54 | 0.84 | 1.00 / 1.00 |
| `mean_difference` (sign flipped) | 0.93 | 0.81 [0.73, 0.88] | -0.12 [-0.20, -0.05] | 0.75 | -0.06 [-0.19, +0.06] | 1.6 | 0.51 | 0.79 | 0.01 / 0.99 |
| `sfinn` (sign flipped) | 0.94 | 0.80 [0.73, 0.87] | -0.13 [-0.22, -0.05] | 0.78 | -0.04 [-0.19, +0.10] | 3.1 | 0.48 | 0.80 | 0.01 / 0.99 |
| `atlasshift` | 0.94 | 0.80 [0.72, 0.87] | -0.13 [-0.23, -0.05] | 0.74 | -0.08 [-0.24, +0.06] | 2.8 | 0.51 | 0.82 | 0.99 / 0.99 |
| `netdeconv` | 0.82 | 0.79 [0.75, 0.84] | -0.14 [-0.20, -0.08] | 0.70 | -0.11 [-0.23, +0.01] | 1.9 | 0.42 | 0.68 | 0.94 / 0.94 |
| `pearson` | 0.88 | 0.78 [0.71, 0.84] | -0.15 [-0.24, -0.08] | 0.71 | -0.10 [-0.24, +0.03] | 3.4 | 0.43 | 0.73 | 0.90 / 0.90 |
| `deeprig` (sign flipped) | 0.89 | 0.76 [0.70, 0.82] | -0.17 [-0.23, -0.12] | 0.73 | -0.09 [-0.20, +0.02] | 2.9 | 0.45 | 0.78 | 0.02 / 0.98 |
| `genie3` | 0.78 | 0.75 [0.70, 0.79] | -0.18 [-0.25, -0.13] | 0.62 | -0.20 [-0.29, -0.10] | 3.0 | 0.47 | 0.69 | 0.87 / 0.87 |
| `cpa_lite` | 0.69 | 0.57 [0.54, 0.61] | -0.36 [-0.41, -0.30] | 0.30 | -0.51 [-0.65, -0.37] | 15.4 | 0.22 | 0.58 | 0.88 / 0.88 |
| `dmdgrn` (sign flipped) | 0.53 | 0.55 [0.49, 0.63] | -0.38 [-0.45, -0.29] | 0.39 | -0.43 [-0.61, -0.24] | 20.4 | 0.03 | 0.55 | 0.12 / 0.60 |
| `fast` | 0.57 | 0.55 [0.46, 0.62] | -0.38 [-0.48, -0.30] | 0.32 | -0.50 [-0.63, -0.36] | 19.0 | 0.04 | 0.62 | 0.86 / 0.86 |
| `arachne` (sign flipped) | 0.51 | 0.54 [0.47, 0.61] | -0.39 [-0.46, -0.32] | 0.41 | -0.41 [-0.52, -0.29] | 15.7 | 0.12 | 0.74 | 0.60 / 0.38 |
| `by_chance` | 0.49 | 0.50 [0.46, 0.55] | -0.43 [-0.48, -0.38] | 0.05 | -0.77 [-0.88, -0.66] | 17.0 | 0.09 | 0.42 | 0.80 / 0.56 |
| chance | 0.50 [0.44, 0.56] | - | - | 0.22 | - | 16.6 | 0.06 | 0.47 | - |
| `gene_features` | 0.41 | 0.45 [0.34, 0.56] | -0.49 [-0.59, -0.37] | 0.28 | -0.54 [-0.68, -0.40] | 20.0 | -0.07 | 0.65 | 0.18 / 0.33 |
| `grnboost` | 0.43 | 0.42 [0.33, 0.51] | -0.51 [-0.61, -0.41] | 0.27 | -0.55 [-0.72, -0.39] | 21.6 | -0.01 | 0.62 | 0.62 / 0.58 |

### car_t_signaling / supported: 10 seeds

Inducers per readout (true total effect >= +0.1, knockdowns other than the readout itself): GZMB 0.2 (range 0-1, 43 knockdowns); IFNG 2.4 (range 1-4, 43 knockdowns); IL2 8.6 (range 3-17, 43 knockdowns); PDCD1 0.2 (range 0-1, 43 knockdowns)

| ranking | AUROC direct | AUROC propagated (95% CI over seeds) | AUROC propagated minus measured (95% CI) | top-5 recall (prop.) | top-5 recall minus measured (95% CI) | rank of the strongest inducer (prop.) | Spearman (prop.) | movers AUROC (prop.) | sign right among recovered edges (raw / after the convention) |
|---|---|---|---|---|---|---|---|---|---|
| `s2g` (sign flipped) | 0.63 | 0.88 [0.83, 0.93] | +0.00 [-0.08, +0.10] | 0.83 | +0.11 [-0.05, +0.25] | 4.1 | 0.57 | 0.83 | 0.00 / 1.00 |
| measured log-fold change (no network) | 0.88 [0.78, 0.95] | - | - | 0.72 | - | 6.0 | 0.18 | 0.76 | - |
| `ridge_cv` | 0.71 | 0.87 [0.80, 0.93] | -0.01 [-0.09, +0.08] | 0.82 | +0.10 [-0.03, +0.22] | 3.2 | 0.69 | 0.89 | 1.00 / 1.00 |
| `sfinn` (sign flipped) | 0.88 | 0.85 [0.79, 0.91] | -0.03 [-0.11, +0.06] | 0.73 | +0.01 [-0.08, +0.12] | 5.5 | 0.28 | 0.69 | 0.03 / 0.97 |
| oracle: the true signed network | 0.61 | 0.82 [0.75, 0.90] | -0.05 [-0.16, +0.08] | 0.92 | +0.19 [+0.07, +0.34] | 1.5 | 0.71 | 0.91 | - / - |
| `llc_mean` | 0.70 | 0.82 [0.77, 0.88] | -0.05 [-0.13, +0.03] | 0.76 | +0.04 [-0.08, +0.16] | 4.0 | 0.30 | 0.82 | 0.99 / 0.99 |
| `score_vote` (sign flipped) | 0.61 | 0.82 [0.74, 0.89] | -0.06 [-0.14, +0.04] | 0.71 | -0.01 [-0.19, +0.15] | 3.7 | 0.26 | 0.69 | 0.00 / 0.91 |
| `cellbox` | 0.69 | 0.81 [0.74, 0.88] | -0.07 [-0.16, +0.04] | 0.67 | -0.05 [-0.15, +0.06] | 5.5 | 0.39 | 0.81 | 0.99 / 0.99 |
| `causalgrn` (sign flipped) | 0.82 | 0.77 [0.71, 0.84] | -0.10 [-0.17, -0.03] | 0.61 | -0.11 [-0.18, -0.04] | 7.0 | 0.22 | 0.68 | 0.02 / 0.98 |
| `notears` | 0.76 | 0.76 [0.68, 0.84] | -0.11 [-0.21, -0.02] | 0.62 | -0.10 [-0.29, +0.07] | 9.3 | 0.29 | 0.68 | 0.98 / 0.98 |
| `nir` | 0.58 | 0.75 [0.66, 0.84] | -0.13 [-0.21, -0.04] | 0.67 | -0.05 [-0.15, +0.05] | 9.0 | 0.13 | 0.80 | 0.94 / 0.94 |
| `atlasshift` | 0.88 | 0.75 [0.69, 0.81] | -0.13 [-0.21, -0.03] | 0.67 | -0.05 [-0.17, +0.07] | 6.7 | 0.25 | 0.71 | 0.94 / 0.94 |
| `inspre` | 0.68 | 0.74 [0.64, 0.83] | -0.14 [-0.22, -0.06] | 0.63 | -0.09 [-0.18, -0.01] | 8.0 | 0.13 | 0.71 | 1.00 / 1.00 |
| `vote` (sign flipped) | 0.58 | 0.72 [0.63, 0.80] | -0.16 [-0.24, -0.08] | 0.49 | -0.24 [-0.44, -0.04] | 10.4 | 0.22 | 0.58 | 0.00 / 0.72 |
| `mean_difference` (sign flipped) | 0.88 | 0.72 [0.59, 0.83] | -0.16 [-0.29, -0.05] | 0.55 | -0.17 [-0.38, +0.02] | 7.7 | 0.23 | 0.74 | 0.05 / 0.95 |
| `g2s` (sign flipped) | 0.59 | 0.71 [0.61, 0.81] | -0.16 [-0.26, -0.07] | 0.48 | -0.24 [-0.44, -0.04] | 8.4 | 0.22 | 0.61 | 0.00 / 0.73 |
| `deeprig` (sign flipped) | 0.86 | 0.71 [0.59, 0.81] | -0.17 [-0.32, -0.04] | 0.57 | -0.16 [-0.36, +0.02] | 11.4 | 0.24 | 0.66 | 0.04 / 0.96 |
| `pearson` | 0.71 | 0.69 [0.63, 0.75] | -0.18 [-0.26, -0.09] | 0.53 | -0.20 [-0.36, -0.07] | 14.8 | 0.16 | 0.53 | 0.94 / 0.94 |
| `netdeconv` | 0.69 | 0.66 [0.62, 0.69] | -0.22 [-0.29, -0.13] | 0.42 | -0.30 [-0.48, -0.13] | 13.1 | 0.12 | 0.57 | 0.91 / 0.91 |
| `arachne` (sign flipped) | 0.54 | 0.60 [0.51, 0.69] | -0.28 [-0.39, -0.16] | 0.43 | -0.29 [-0.44, -0.18] | 24.9 | 0.03 | 0.52 | 0.42 / 0.51 |
| `cpa_lite` | 0.65 | 0.60 [0.51, 0.68] | -0.28 [-0.36, -0.19] | 0.35 | -0.37 [-0.51, -0.27] | 18.3 | 0.05 | 0.52 | 0.87 / 0.87 |
| `genie3` | 0.61 | 0.59 [0.50, 0.68] | -0.29 [-0.40, -0.18] | 0.38 | -0.34 [-0.49, -0.19] | 14.2 | 0.11 | 0.62 | 0.90 / 0.90 |
| chance | 0.56 [0.47, 0.67] | - | - | 0.24 | - | 17.9 | 0.01 | 0.48 | - |
| `by_chance` | 0.46 | 0.54 [0.42, 0.65] | -0.34 [-0.48, -0.20] | 0.19 | -0.53 [-0.68, -0.38] | 16.8 | 0.06 | 0.49 | 0.00 / 0.40 |
| `fast` | 0.47 | 0.52 [0.45, 0.60] | -0.36 [-0.44, -0.27] | 0.37 | -0.35 [-0.48, -0.23] | 18.9 | 0.05 | 0.80 | 0.76 / 0.76 |
| `dmdgrn` (sign flipped) | 0.63 | 0.50 [0.42, 0.58] | -0.38 [-0.50, -0.25] | 0.25 | -0.47 [-0.60, -0.33] | 17.5 | 0.03 | 0.56 | 0.22 / 0.78 |
| `gene_features` | 0.37 | 0.46 [0.40, 0.54] | -0.41 [-0.51, -0.29] | 0.13 | -0.59 [-0.73, -0.45] | 21.8 | 0.10 | 0.66 | 0.81 / 0.76 |
| `grnboost` | 0.36 | 0.35 [0.28, 0.42] | -0.53 [-0.62, -0.44] | 0.10 | -0.62 [-0.75, -0.47] | 30.6 | 0.04 | 0.65 | 0.83 / 0.77 |

### car_t_signaling / extended: 10 seeds

Inducers per readout (true total effect >= +0.1, knockdowns other than the readout itself): GZMB 0.6 (range 0-4, 46 knockdowns); IFNG 3.3 (range 2-5, 46 knockdowns); IL2 10.2 (range 2-22, 46 knockdowns); PDCD1 0.5 (range 0-1, 46 knockdowns); TOX 1.6 (range 0-4, 46 knockdowns)

| ranking | AUROC direct | AUROC propagated (95% CI over seeds) | AUROC propagated minus measured (95% CI) | top-5 recall (prop.) | top-5 recall minus measured (95% CI) | rank of the strongest inducer (prop.) | Spearman (prop.) | movers AUROC (prop.) | sign right among recovered edges (raw / after the convention) |
|---|---|---|---|---|---|---|---|---|---|
| measured log-fold change (no network) | 0.88 [0.81, 0.94] | - | - | 0.75 | - | 6.7 | 0.34 | 0.73 | - |
| `s2g` (sign flipped) | 0.60 | 0.85 [0.79, 0.89] | -0.03 [-0.13, +0.05] | 0.74 | -0.01 [-0.23, +0.17] | 8.8 | 0.60 | 0.84 | 0.00 / 1.00 |
| `ridge_cv` | 0.63 | 0.81 [0.71, 0.89] | -0.07 [-0.21, +0.06] | 0.74 | -0.01 [-0.21, +0.15] | 5.4 | 0.58 | 0.86 | 1.00 / 1.00 |
| `atlasshift` | 0.86 | 0.79 [0.70, 0.86] | -0.08 [-0.15, +0.00] | 0.63 | -0.12 [-0.24, +0.01] | 10.8 | 0.33 | 0.74 | 0.94 / 0.94 |
| `cellbox` | 0.59 | 0.78 [0.71, 0.85] | -0.10 [-0.19, -0.01] | 0.71 | -0.05 [-0.16, +0.05] | 7.1 | 0.32 | 0.79 | 0.99 / 0.99 |
| `deeprig` (sign flipped) | 0.85 | 0.78 [0.68, 0.85] | -0.10 [-0.17, -0.03] | 0.65 | -0.10 [-0.17, -0.04] | 11.2 | 0.23 | 0.73 | 0.04 / 0.96 |
| `llc_mean` | 0.60 | 0.77 [0.68, 0.85] | -0.11 [-0.23, +0.01] | 0.66 | -0.09 [-0.26, +0.06] | 9.2 | 0.33 | 0.80 | 0.99 / 0.99 |
| oracle: the true signed network | 0.61 | 0.77 [0.66, 0.86] | -0.11 [-0.26, +0.04] | 0.81 | +0.06 [-0.13, +0.22] | 3.4 | 0.68 | 0.87 | - / - |
| `sfinn` (sign flipped) | 0.87 | 0.76 [0.64, 0.86] | -0.12 [-0.21, -0.02] | 0.60 | -0.15 [-0.25, -0.03] | 12.6 | 0.28 | 0.76 | 0.04 / 0.96 |
| `score_vote` (sign flipped) | 0.59 | 0.76 [0.68, 0.83] | -0.12 [-0.22, -0.02] | 0.54 | -0.21 [-0.41, -0.02] | 10.9 | 0.27 | 0.67 | 0.00 / 0.98 |
| `mean_difference` (sign flipped) | 0.88 | 0.74 [0.67, 0.81] | -0.13 [-0.20, -0.07] | 0.58 | -0.17 [-0.27, -0.08] | 13.4 | 0.23 | 0.75 | 0.05 / 0.95 |
| `causalgrn` (sign flipped) | 0.84 | 0.72 [0.60, 0.83] | -0.16 [-0.23, -0.10] | 0.61 | -0.15 [-0.23, -0.07] | 11.9 | 0.23 | 0.73 | 0.03 / 0.97 |
| `notears` | 0.68 | 0.70 [0.66, 0.75] | -0.17 [-0.24, -0.11] | 0.55 | -0.20 [-0.34, -0.08] | 16.1 | 0.25 | 0.67 | 0.98 / 0.98 |
| `inspre` | 0.61 | 0.70 [0.62, 0.79] | -0.17 [-0.27, -0.06] | 0.61 | -0.14 [-0.27, -0.00] | 13.6 | 0.19 | 0.75 | 1.00 / 0.90 |
| `genie3` | 0.69 | 0.69 [0.64, 0.74] | -0.18 [-0.26, -0.10] | 0.46 | -0.29 [-0.43, -0.16] | 12.7 | 0.19 | 0.63 | 0.95 / 0.95 |
| `pearson` | 0.71 | 0.68 [0.63, 0.74] | -0.19 [-0.23, -0.15] | 0.52 | -0.23 [-0.29, -0.17] | 11.8 | 0.17 | 0.58 | 0.93 / 0.93 |
| `netdeconv` | 0.72 | 0.68 [0.64, 0.73] | -0.19 [-0.26, -0.12] | 0.50 | -0.25 [-0.36, -0.14] | 11.5 | 0.14 | 0.59 | 0.93 / 0.93 |
| `nir` | 0.57 | 0.65 [0.58, 0.72] | -0.22 [-0.32, -0.12] | 0.57 | -0.18 [-0.34, -0.03] | 17.3 | 0.28 | 0.77 | 0.98 / 0.98 |
| `g2s` (sign flipped) | 0.56 | 0.62 [0.57, 0.68] | -0.25 [-0.33, -0.17] | 0.34 | -0.42 [-0.59, -0.24] | 18.0 | 0.22 | 0.58 | 0.00 / 0.78 |
| `by_chance` (sign flipped) | 0.51 | 0.62 [0.56, 0.68] | -0.26 [-0.36, -0.15] | 0.29 | -0.46 [-0.62, -0.32] | 20.9 | 0.05 | 0.50 | 0.56 / 0.49 |
| `cpa_lite` | 0.64 | 0.60 [0.51, 0.69] | -0.28 [-0.37, -0.18] | 0.39 | -0.36 [-0.48, -0.25] | 20.6 | 0.12 | 0.54 | 0.91 / 0.91 |
| `vote` (sign flipped) | 0.55 | 0.60 [0.56, 0.64] | -0.28 [-0.34, -0.22] | 0.27 | -0.48 [-0.63, -0.35] | 20.5 | 0.23 | 0.57 | 0.00 / 0.77 |
| `dmdgrn` (sign flipped) | 0.49 | 0.54 [0.49, 0.60] | -0.33 [-0.44, -0.22] | 0.28 | -0.47 [-0.61, -0.33] | 16.4 | 0.01 | 0.56 | 0.20 / 0.80 |
| `arachne` (sign flipped) | 0.54 | 0.52 [0.42, 0.62] | -0.35 [-0.43, -0.28] | 0.40 | -0.36 [-0.42, -0.29] | 22.7 | 0.01 | 0.57 | 0.41 / 0.55 |
| chance | 0.46 [0.35, 0.59] | - | - | 0.16 | - | 25.2 | 0.03 | 0.51 | - |
| `fast` | 0.46 | 0.46 [0.35, 0.58] | -0.41 [-0.55, -0.28] | 0.27 | -0.48 [-0.64, -0.34] | 22.8 | 0.09 | 0.78 | 0.72 / 0.72 |
| `gene_features` | 0.32 | 0.40 [0.32, 0.48] | -0.47 [-0.61, -0.34] | 0.13 | -0.62 [-0.77, -0.46] | 27.7 | 0.07 | 0.70 | 0.80 / 0.75 |
| `grnboost` | 0.41 | 0.33 [0.28, 0.38] | -0.54 [-0.62, -0.47] | 0.09 | -0.66 [-0.77, -0.57] | 34.1 | 0.05 | 0.61 | 0.83 / 0.83 |
