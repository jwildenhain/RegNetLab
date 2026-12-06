# Virtual Cell Challenge benchmark: AtlasShift against the mechanistic models

> Moved from the project README on 2026-12-06. The text is as it was, except that links now point at the repository on GitHub.

#### 4.2 Systematic Testing & Empirical Benchmark Comparison with AtlasShift (VCC 2026)

We benchmarked the modernized `phpIoRN` mechanistic simulator against the contemporary competitive methodology from the **Arc Institute Virtual Cell Challenge 2026**:
[AtlasShift](https://github.com/kaipengm2/Virtual-Cell-Challenge-2026) by **Kaipeng Meng** (Leaderboard #82, Score: `0.15456`).

##### Algorithmic Paradigms
* **AtlasShift (Empirical Cross-Atlas Delta Transfer)**:
  Estimates target cell-line response $\mathbf{y}_t = \mathbf{y}_{t,\text{ctrl}} + \Delta \mathbf{y}$ by taking weighted combinations of observed perturbations across source atlases (in the studio: simulated source contexts A, B and C) and emitting discrete single-cell UMI counts via dual-moment Negative-Binomial matching.
* **phpIoRN (Mechanistic Causal ODE Inversion)**:
  Reconstructs the underlying directed, signed regulatory Jacobian topology $\mathbf{A} \in \mathbb{R}^{N \times N}$ using sparse regression ($L_0 / L_1$ with MDL/AIC criteria) and propagates perturbations through the causal gene network:
  $$\hat{\mathbf{X}} = \mathbf{A}_{\text{est}}^{-1} \mathbf{U}$$

##### Scoring with the challenge's own metrics
Tab 4 also scores its simulations the way the 2026 leaderboard does: a port of cell-eval2's `vcc2026` profile
([`src/grn_sim/evaluation/vcc2026.py`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/src/grn_sim/evaluation/vcc2026.py), documented in
[`docs/VCC2026_SCORING.md`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/docs/VCC2026_SCORING.md)) computes perturbation discrimination, the sampling-corrected
expression error, Jaccard, NMAE, direction fidelity and direction reach, each placed between the context-mean baseline (0)
and a replicate experiment (1) measured on the same cells. The cross-atlas comparison scores every held-out prediction of
Table 2 on virtual cells (Table 2b); "Simulate once" scores every network-inference algorithm as a predictor of held-out
knockdowns (structure + linear refit) next to oracle and prior rows. Tested in
[`tests/test_vcc2026_scorer.py`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/tests/test_vcc2026_scorer.py) (bit-identical Wilcoxon p-values to scanpy, BH to scipy, the
specification's fixed points) and [`tests/test_vcc2026_integration.py`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/tests/test_vcc2026_integration.py).

##### Automated Test Verification Matrix
Tested in [`tests/test_atlasshift_and_perturbseq.py`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/tests/test_atlasshift_and_perturbseq.py) and [`tests/test_web_and_visualization.py`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/tests/test_web_and_visualization.py):
- `test_atlas_shift_basic_fit`: Verifies AtlasShift model fitting and absence of spurious self-loops.
- `test_fuse_source_effects`: Verifies weighted multi-source effect tensor combination.
- `test_desired_mean_log2fc`: Validates log2 fold-change desired mean scaling and probability normalization.
- `test_dual_moment_counts`: Validates iterative dual-moment Negative-Binomial count emission matching exact cell sequencing depths.
- `test_simulate_perturb_seq_counts`: Verifies 400-cell/condition single-cell integer count simulation.
- `test_create_and_export_anndata`: Validates AnnData creation, layer preservation, and HDF5 `.h5ad` export.
- `test_profile_similarity`: Verifies metric computation (Pearson $r$, Cosine Sim, RMSE).
- `test_run_vcc_benchmark`: Validates end-to-end multi-context comparative benchmark pipeline.
- [`tests/test_cross_context.py`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/tests/test_cross_context.py), [`tests/test_hill_response.py`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/tests/test_hill_response.py), [`tests/test_knockdown_mode.py`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/tests/test_knockdown_mode.py), [`tests/test_holdout_study_script.py`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/tests/test_holdout_study_script.py): the Hill refit (held-out columns never used for fitting, oracle vs null), the CRISPRi knockdown generator, the off-target score and the reproducible paired study.
- [`tests/test_vcc_benchmark_fixes.py`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/tests/test_vcc_benchmark_fixes.py): per-algorithm response signs, unavailable models are reported instead of substituted, the held-out refit never sees the unseen experiments, rewired edges keep their kinetics, the epistasis screen matches an independent double-perturbation simulation, input validation and the bounded cache.

##### Benchmark Results: Multi-Context Scale-Free Network ($N=16$, $k_{\text{av}}=1.8$, 3 Source Atlases, 15% target rewiring, seed 2026)

Reproduce with `run_vcc_comparative_benchmark(num_genes=16, k_av=1.8, seed=2026)` (the web tab runs every registered algorithm; the rows below are the original comparison set).

###### 1. Causal Interaction Topology Recovery
Evaluates how well each algorithm recovers the physical, directed, signed regulatory graph edges ($\mathbf{A}_{ij} \in \{+1, -1\}$) of the rewired target network. Every algorithm is fit on the complete target experiment set:

| Algorithm | Paradigm | Coverage % | False Positives % | Power (Inferred Conn. %) | FDR % | Total Errors |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **VOTE (Ensemble)** | Mechanistic Dynamical GRN | **88.7%** | **3.1%** | 25.0% | **53.3%** | **29** |
| **NIR (Ridge)** | Mechanistic Dynamical GRN | 85.9% | 7.8% | 42.9% | 62.5% | 37 |
| **G2S (AIC)** | Mechanistic Dynamical GRN | 84.4% | 8.6% | 35.7% | 68.8% | 40 |
| **S2G (MDL)** | Mechanistic Dynamical GRN | 81.2% | 11.7% | 35.7% | 75.0% | 48 |
| **FAST (SVD)** | Mechanistic Dynamical GRN | 82.0% | 9.8% | 25.0% | 78.1% | 46 |
| **ATLASSHIFT** | Empirical Transfer (VCC 2026) | 86.3% | 11.3% | **78.6%** | 56.9% | 35 |
| **BY_CHANCE** | Null Baseline | 78.1% | 11.7% | 7.1% | 93.8% | 57 |

###### 2. Response Profile Prediction: Seen vs. Held-Out Perturbations
Of the 16 perturbation targets, 12 are *seen* and the last 4 are *held out*. Each mechanistic model predicts the response to perturbing gene $j$ as $\hat{\mathbf{X}}_{:,j} = \pm\,\mathbf{A}_{\text{est}}^{+}\mathbf{u}_j$ (the sign depends on each algorithm's convention, see `RESPONSE_MODELS` in `vcc_benchmark.py`). For the held-out targets the models are **refit with those experiments masked** ($\mathbf{X}_{:,j}=\mathbf{U}_{:,j}=\mathbf{0}$, which removes them from the least-squares problems while keeping the square shape S2G/G2S need), so they are scored on perturbations they never observed. AtlasShift has no atlas observations for a held-out target and predicts $\Delta\mathbf{y}=\mathbf{0}$.

| Setting | Metric | Mechanistic GRN (`VOTE`) | AtlasShift (Empirical Transfer) |
| :--- | :--- | :---: | :---: |
| **Seen** (training perturbations for the GRN; source-atlas mean for AtlasShift) | Pearson $r$<br>Cosine Sim<br>RMSE | $0.493$<br>$0.491$<br>$0.196$ | $0.493$<br>$0.490$<br>$0.272$ |
| **Held out** (never observed) | Pearson $r$<br>Cosine Sim<br>RMSE | $0.000$<br>$0.000$<br>$0.316$ | $0.000$<br>$0.000$<br>$0.316$ |

Mean Pearson $r$ per mechanistic model (`CPA-Lite` is not applicable: its $\mathbf{A}_{\text{est}}$ is a latent projection, not a Jacobian):

| Model | `VOTE` | `G2S` | `S2G` | `RidgeCV` | `NIR` | `DMD-GRN` | `CellBox`* |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Seen targets | 0.493 | 0.450 | 0.339 | 0.392 | 0.369 | 0.149 | 0.013 |
| Held-out targets | 0.000 | 0.000 | 0.000 | 0.143 | 0.024 | 0.160 | 0.103 |

\*CellBox uses PyTorch when installed and is not seeded, so its numbers vary from run to run.

*Key Takeaway*: with an honest hold-out, neither paradigm predicts a perturbation it has never observed from this sparse data. For the S2G/G2S/Vote family this is structural: in $\mathbf{A}\mathbf{X}=-\mathbf{U}$ the row of $\mathbf{A}$ belonging to a gene is identified only by the experiment that perturbs that gene, so a held-out gene has an all-zero row and its predicted response is exactly zero. Regularised models (`RidgeCV`, `DMD-GRN`) keep a small positive correlation. (An earlier version of this benchmark scored the mechanistic models on the perturbations they had been fit on and reported $r = 0.561$ for "unseen" targets; that figure is superseded.)

###### 2b. Why held-out is 0, and what helps (Hill refit, knockdown generator)
The exact zero is a property of the *linear Jacobian* predictor, not of held-out prediction in general. The tab therefore scores **two response methods for every algorithm**, both refit without the held-out experiments:

* **Linear Jacobian** — $\hat{\mathbf{X}}_{:,j} = \pm\mathbf{A}_{\text{est}}^{+}\mathbf{u}_j$ (above): exactly 0 for a held-out gene.
* **Hill refit** — keep the algorithm's top-2 regulators per target (orientation and signs chosen on the *training* data), refit Hill kinetics $x_k = c_k\prod_l h(x_l + u_l; K_l, m_l)$ on the seen experiments only, and solve for the steady state ([`hill_response.py`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/src/grn_sim/benchmarks/hill_response.py)). Reference rows: a **mean-profile null** (no structure), the **true structure** (oracle upper bound) and a **Hill forward search** that selects regulators with the same model class.

Because one simulated network with 4 held-out genes is very noisy (the null alone ranges from 0 to 0.4 between networks), the conclusions rest on a **paired study over 24 random networks** (`python scripts/holdout_study.py`, $N=16$, 4 held out, 1% noise; held-out Pearson $r$, difference to the null $\pm$ s.e.):

| Predictor | Activation data (all genes) | CRISPRi knockdown data (all genes) | CRISPRi knockdown, **off-target genes only** |
| :--- | :---: | :---: | :---: |
| Mean-profile null | +0.015 | +0.006 | +0.047 |
| Target-gene prior (design only, no model) | -- | **+0.790** | 0.000 |
| True structure + Hill (oracle) | **+0.475** (+0.459 $\pm$ 0.065) | +0.905 | **+0.330** (+0.283 $\pm$ 0.070) |
| Hill forward search | +0.167 (+0.151 $\pm$ 0.072, 17/24 wins) | +0.724 | +0.160 (+0.113 $\pm$ 0.069, 16/24 wins) |
| G2S / NIR / Vote structure + Hill | +0.054 / +0.047 / +0.041 | +0.682 / +0.680 / +0.679 | +0.039 / +0.073 / +0.035 (within 0.03 of the null) |

*Takeaways*: (1) with the **true** structure the response to an unseen perturbation *is* predictable ($r \approx 0.48$ at 1% noise, $0.89$ without noise); (2) the structures **inferred by the existing algorithms are the bottleneck** — across all 17 algorithms the Hill refit is not distinguishable from one that uses a *random* structure (`by_chance`, +0.074 $\pm$ 0.052 over the null); only NOTEARS is nominally above the null (+0.106 $\pm$ 0.044, one of 17 comparisons) (measured with the pre-1.0.3 NOTEARS, not re-measured since its penalty changed); (3) searching regulators with the same model class that is refit (Hill forward selection) is the only approach that beats the null clearly, but it recovers only about half of the true edges; (4) the simulator's default perturbation adds $+1$ to the regulator input, so the perturbed gene's *own* transcript barely changes, unlike CRISPRi. With the new **CRISPRi knockdown** generator (`perturbation=knockdown`: the gene's production is cut by 80%) the target's own drop is ~77% of every profile, so **all-gene $r$ is inflated**: a baseline that knows only *which* gene was hit scores $r = 0.79$, higher than every algorithm. Judge knockdown results on the **off-target** column. Details, negative results and caveats: [`docs/HOLDOUT_RESEARCH.md`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/docs/HOLDOUT_RESEARCH.md).

###### 2c. Cross-context transfer predictors (lightweight, leaderboard-inspired)
A third response method, **Cross-context transfer**, predicts the target context from the three source atlases and calibrates on the
seen target perturbations only (leave-one-out for the seen ones, held-out target columns never read). Three small predictors, written
from public descriptions and not from anyone's code, are compared with the plain source average: **AtlasShift, calibrated** (weighted
atlases + per-gene scale), **TransPert-style** (cross-source consensus gate + one global scale) and **pseudo-bulk regression** (ridge on
engineered features). Paired study over 24 networks (`python scripts/transfer_study.py`): the plain average already reaches held-out
$r \approx 0.49$ (activation) / $0.90$ (knockdown, all genes), **none of the three beats it** (every paired difference within $\pm 0.02$,
s.e. 0.01-0.03), and at 30% rewiring the true-structure oracle is ahead by $+0.17 \pm 0.05$. The AtlasShift row's 0 for held-out genes is a
convention of the benchmark (no atlas observation), not a result. Details: [`docs/CROSS_CONTEXT_TRANSFER.md`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/docs/CROSS_CONTEXT_TRANSFER.md).

###### 3. Destination Context Rewiring Sensitivity Sweep
Models fitted on the 15%-rewired target context are applied to contexts that diverge from the source atlases by $\rho = 0\% \to 50\%$ edge rewiring (new edges are moved together with their kinetic parameters):

| Target Rewiring $\rho$ | 0% (Identical) | 10% Rewired | 20% Rewired | 35% Rewired | 50% Rewired |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **AtlasShift Pearson $r$** | **0.662** | 0.654 | 0.467 | 0.256 | 0.322 |
| **Mechanistic GRN (`VOTE`) Pearson $r$** | -0.072 | -0.074 | -0.070 | 0.029 | -0.021 |
| **RidgeCV Pearson $r$** | 0.269 | 0.227 | 0.201 | 0.130 | 0.189 |
| **CellBox* Pearson $r$** | -0.052 | -0.039 | -0.080 | -0.113 | -0.021 |

*Key Takeaway*: when cell lines share the same wiring ($\rho = 0\%$) AtlasShift borrows empirical shifts very effectively ($r = 0.662$) but loses more than half of that once rewiring reaches $\rho \ge 35\%$. In this setup a mechanistic Jacobian fitted on one context does not transfer to other contexts either (only regularised `RidgeCV` keeps a modest correlation), so the benchmark supports "empirical transfer degrades with rewiring", not "mechanistic models are better".

###### 4. Double-Perturbation (Epistasis) Screen and Virtual Single-Cell Sequencer
Every pair $G_i + G_j$ is simulated on the ground-truth network and scored by its deviation from the multiplicative null model, $\varepsilon_{ij} = \lVert L_{ij} - (L_i + L_j) \rVert_2$ with $L = \log_2(x/x_{\text{basal}})$, without measurement noise (a noise floor of about 0.18 would otherwise swamp the thresholds: $\varepsilon > 0.25$ buffering / epistatic shift, $> 0.45$ synergistic). For this run the strongest pairs are `Gene_07 × Gene_15` ($\varepsilon = 2.55$), `Gene_07 × Gene_09` ($2.11$) and `Gene_02 × Gene_15` ($0.72$). The virtual sequencer draws Poisson counts for 20 control and 15 cells for each of the first 8 perturbation conditions (140 cells) and projects them with PCA (PC1 65.4%, PC2 13.4% of the variance).
