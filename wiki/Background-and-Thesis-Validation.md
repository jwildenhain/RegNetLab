# Algorithm background and the match to the thesis

> Moved from the project README on 2026-12-06. The text is as it was, except that links now point at the repository on GitHub.

### 2. Network Inference & Reverse Engineering Algorithms (25 registered algorithms)

> **How long does it take?** A table of every algorithm's run time from 16 to 1000 genes, with growth and memory, is in
> [`docs/results/algorithm_runtimes.md`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/docs/results/algorithm_runtimes.md).
>
> **Catalogue:** one short page per algorithm (idea, input/output orientation, partial-screen support, what was measured here) is in
> [`docs/algorithms/`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/docs/algorithms/README.md). Since the first version it has gained **inspre** (sparse inversion of the
> response matrix), **LLC** (mean-shift equations, 1.0.5), mean-difference / Pearson / GRNBoost-lite / gene-level baselines, and the
> experimental bicycle-lite, DOTEARS-lite, DCD-FG-lite and a rank consensus. How they compare, and what a method needs to beat, is in
> [`docs/INFERENCE_GAP_ANALYSIS.md`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/docs/INFERENCE_GAP_ANALYSIS.md). The list below describes the original 18.

* **S2G (Simple-to-General — `s2g.m` / `getvar.m`)**:
  * Column-normalized basis regression ($B = X / \|X_j\|_2$) with swap replacement loop (`getanother`), minimizing the MDL log-error penalty $C(k) = N \ln(\overline{E^2}) + k \ln(N)$.
* **G2S (General-to-Specific — `g2s.m` / `gen2spec.m`)**:
  * Systematic backward elimination starting from full connectivity with single-variable drop optimization (`dropanother`), minimizing AIC $C_{\text{AIC}}(k) = \sum E^2 + k$.
* **Voting Ensemble (`do_vote.m`)**:
  * Strict consensus operator combining S2G and G2S predictions where $\text{sign}(\text{S2G}) == \text{sign}(\text{G2S})$, cutting false discovery rates drastically.
* **CellBox Neural ODE (`src/grn_sim/inference/cellbox.py`)**:
  * Learns the continuous interaction matrix $W$ by simulating non-linear relaxation trajectories $\dot{x}_i = \tanh(\sum_j W_{ij} x_j + u_i) - \alpha_i x_i$ with $L_1$ Lasso sparsity regularisation (PyTorch / SciPy).
* **GENIE3 (`src/grn_sim/inference/genie3.py`)**:
  * State-of-the-art tree ensemble method (Huynh-Thu et al.) decomposing network inference into $N$ feature importance regressions using `ExtraTreesRegressor` / `RandomForestRegressor`, signed via perturbation correlation.
* **Network Deconvolution (`src/grn_sim/inference/network_deconv.py`)**:
  * Analytically separates direct causal regulatory links from transitive indirect correlations (Feizi et al., *Nat Biotechnol* 2013) via spectral deconvolution $G_{\text{dir}} = G_{\text{obs}} (I + G_{\text{obs}})^{-1}$.
* **Kaggle Multi-Output RidgeCV (`src/grn_sim/inference/ridge_cv.py`)**:
  * Multi-target cross-validated $L_2$ regularized regression across $\alpha \in [10^{-3}, 10^3]$, reproducing the top-ranking Kaggle Virtual Cell benchmark baseline.
* **CPA-Lite (`src/grn_sim/inference/cpa_lite.py`)**:
  * Compositional perturbation autoencoder (Lotfollahi et al., *Nat Biotechnol* 2023) modeling interventions as additive latent perturbation shifts $z_{\text{pert}} = z_{\text{ctrl}} + \Delta z$.
* **AtlasShift (`src/grn_sim/inference/atlasshift.py`)**:
  * Empirical cross-atlas covariate shift transfer algorithm (Meng et al. Arc Institute, VCC 2026 Leaderboard #82).
* **NIR (Network Identification by multiple Regression — `nir_v3.m`)**:
  * Gardner et al. (*Science* 2003) greedy forward top-$D$ search over sparse regulatory subsets with Tikhonov ridge regularization.
* **FAST (`fast.m` / `fast_modified.m`)**:
  * Singular Value Decomposition (SVD) pseudo-inverse reconstruction ($A_0 = (X - U) V_r S_r^{-1} U_r^T - I$) with self-regulation adjustment and degree-guided truncation (Farina et al.). The MATLAB ranking of the top-K entries per row includes the diagonal of $A_0 = I + A$ and so loses one regulator slot per row on data without self-regulation; the studio ranks without the identity (`rank_without_identity`, F1 0.35 to 0.45 at 50 genes, see [`docs/results/fast_diagnosis.md`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/docs/results/fast_diagnosis.md)).
* **By-Chance (`by_chance.m`)**:
  * Random null baseline maintaining expected network connectivity density and activator/inhibitor balance.
* **ARACNE (`src/grn_sim/inference/arachne.py`)**:
  * Algorithm for the Reconstruction of Accurate Cellular Networks (*Margolin et al., Nat Protoc 2006*): computes Gaussian copula mutual information and applies the Data Processing Inequality (DPI) to prune indirect cascades.
* **CausalGRN (`src/grn_sim/inference/causalgrn.py`)**:
  * Causal discovery combining 1st-order partial correlation skeleton estimation with Pearl's interventional do-calculus asymmetric response orientation.
* **DMD-GRN (`src/grn_sim/inference/dmdgrn.py`)**:
  * Dynamic Mode Decomposition & Koopman operator linear state transition inversion with truncated SVD modal analysis.
* **DeepRIG (`src/grn_sim/inference/deeprig.py`)**:
  * Deep Graph Convolutional Autoencoder (*Zhang et al., Bioinformatics 2024*) using 2-layer GCN encoder over correlation topology with inner-product link decoder and interventional modulation.
* **SFINN (`src/grn_sim/inference/sfinn.py`)**:
  * Shared Factor Interaction Neural Network: conditions gene representations on shared perturbation factors with dual-branch GCN and feedforward interaction scorer.
* **NOTEARS (`src/grn_sim/inference/notears.py`)**:
  * Continuous differentiable DAG optimization (*Zheng et al., NeurIPS 2018*) using Augmented Lagrangian formulation to enforce acyclicity constraint $h(W) = \text{Tr}(e^{W \circ W}) - d = 0$. Highest single-method specificity (95.4%). (Figure from the original 18-algorithm sweep.) Since 1.0.3 the L1 penalty is data-relative (fractions 0.01 ... 0.8 of the data's own lambda_max, smallest first; the first fit that is finite, non-empty and not dense is kept), so a fixed value no longer has to suit both mechanistic and statistical data.

#### Verified 100% Match to Thesis Table 4.1 (*E. coli* SOS Benchmark)
Tested in [`tests/test_inference.py::test_matlab_equivalence_sos_table_4_1`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/tests/test_inference.py):

| Algorithm | Coverage % | False Positives % | Inferred Conn. (Power %) | FDR (FP/Inferred %) | Inferred Sign % | Total Errors | $3 \times 3$ Confusion Matrix Match (Appendix A.4–A.7) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **S2G** | `56.79%` | `8.64%` | `42.86%` | `25.00%` | `12.35%` | **`46`** | `[[6, 8, 17], [3, 4, 11], [2, 5, 25]]` (100% Identical) |
| **G2S** | `38.27%` | `16.05%` | `24.49%` | `52.00%` | `6.17%` | **`57`** | `[[5, 4, 22], [3, 0, 15], [5, 8, 19]]` (100% Identical) |
| **FAST** | `55.56%` | `19.75%` | `59.18%` | `35.56%` | `23.46%` | **`46`** | `[[16, 4, 11], [6, 3, 9], [13, 3, 16]]` (100% Identical) |
| **NIR** | `62.96%` | `16.05%` | `65.31%` | `28.89%` | `25.93%` | **`41`** | `[[17, 7, 7], [4, 4, 10], [11, 2, 19]]` (100% Identical) |

#### Verified Bit-for-Bit Match to 60-Gene MATLAB Run (`random_nz60_run5_iot2_sig0.mat`)
Tested in [`tests/test_inference.py::test_matlab_equivalence_60_gene_archive`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/tests/test_inference.py):
- **S2G**: Inferred $3 \times 3$ confusion vector matches stored MATLAB vector `pred_matrix_sg[:, -1]` bit-for-bit: `[22, 0, 70, 0, 33, 59, 5, 0, 3411]`.
- **NIR**: Inferred $3 \times 3$ confusion vector matches stored MATLAB vector `pred_matrix_gardener[:, -1]` bit-for-bit: `[15, 2, 99, 2, 22, 40, 10, 9, 3401]`.
