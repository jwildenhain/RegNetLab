# RegNetLab small: how long each algorithm takes at 30 genes

Measured 2026-12-07 in the `regnetlabsmall` image (no PyTorch, no numba) run with `--cpus=2 --memory=2g --memory-swap=2g` and a read-only root file system, through the studio's own API (`/api/simulate`, then `/api/infer` with one algorithm per call). Two networks of 30 genes (power-law seed 1 and random seed 2, k_av 1.8, noise 0.03), 25 algorithms each. The rule for the small edition is *finishes within 2 minutes*; **every algorithm finishes in under 2 s**, so all 25 are allowed (`grn_sim.edition.SMALL_ALGORITHMS`; an algorithm added later is excluded until it has been timed).

| algorithm | seconds (power-law / random) |
|---|---|
| `cellbox` (SciPy optimiser, no PyTorch) | 1.84 / 1.63 |
| `grnboost` | 1.32 / 1.33 |
| `genie3` | 1.17 / 1.08 |
| all 22 others | 0.2 to 0.5 each |

Memory: 172 MiB of 2 GiB after the 50 runs. Each call also includes the request, the scoring and the stored result, as in the studio.
The 2-minute limit is a design rule, not a timeout: the gene limit (30) is what keeps the runs short. The time of the algorithms at larger sizes is in `algorithm_runtimes.md`.
