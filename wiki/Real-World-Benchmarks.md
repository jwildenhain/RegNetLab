# Real-world and in silico benchmark datasets

> Moved from the project README on 2026-12-06. The text is as it was, except that links now point at the repository on GitHub.

### 3. Real-World & In Silico Benchmark Datasets Registry (`src/grn_sim/benchmarks/benchmark_datasets.py`)
`phpIoRN 2.0` integrates a comprehensive suite of experimentally validated and in silico gold standard GRN benchmark datasets accessible in Tab 2 and via the REST API.

> 📄 **Complete Provenance & Modeling Documentation**: See [`docs/REAL_WORLD_BENCHMARK_PROVENANCE_AND_USAGE.md`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/docs/REAL_WORLD_BENCHMARK_PROVENANCE_AND_USAGE.md) for full biological mechanisms, wrangling procedures, mathematical formulas, and REST API examples.

* **E. coli SOS DNA Repair (`ecoli_sos`)**:
  * 9 genes (`recA, lexA, ssb, recF, dinI, umuDC, rpoD, rpoH, rpoS`), 43 experimentally validated directed interactions (Gardner et al., *Science* 2003; Thesis Table 4.1). Dual-dye cDNA microarray expression under low-copy plasmid induction.
* **Norman et al. 2019 Real CRISPRa Perturb-seq (`norman_2019_real_16tf`)**:
  * 16 master human hematopoietic regulators (`KLF1, SPI1, CEBPA, CEBPE, ETS2, DUSP9, EGR1, FOSB, JUN, RUNX1T1, TBX2, TBX3, CDKN1A, CNN1, FEV, MAPK1`) with 33 verified causal edges. Profiles 7,353 unperturbed control cells + 5,680 single-target CRISPRa cells (mean 355 cells/perturbation) via 10x Chromium scRNA-seq.
* **DREAM4 In Silico Gold Standard (`dream4_10gene`)**:
  * 10 genes canonical gold standard regulatory network with 15 signed causal feedback loops from the DREAM4 In Silico Network Challenge (Marbach et al. 2009/2010), generated with stochastic differential equations and thermodynamic kinetics.
* **Replogle et al. 2022 Core p53 Circuit (`replogle_2022_p53`)**:
  * 12 core p53 / DNA damage / cell cycle checkpoint regulators (`TP53, CDKN1A, MDM2, ATM, CHEK1, CHEK2, BAX, BBC3, GADD45A, E2F1, RB1, CCNE1`) with 20 true edges, profiled across K562 and RPE1 cells using genome-scale CRISPRi.

#### Raw Dataset Downloads (`/api/benchmark/download_raw`)
Tab 2 features an interactive **"📥 Download Raw Data ▾"** dropdown supporting:
- **Expression Matrix $X$** (`.tsv`): Tab-delimited expression matrix ($N \times M$).
- **Perturbation Matrix $U$** (`.tsv`): Tab-delimited perturbation targets ($N \times M$).
- **Ground Truth Adjacency $A_{\text{true}}$** (`.tsv`): Signed directed adjacency matrix (+1 activation, -1 repression, 0 null).
- **Full JSON Bundle** (`.json`): Complete JSON document with matrices, gene annotations, and scientific citations.
- **Complete ZIP Package** (`.zip`): In-memory archive containing all 3 TSVs, JSON bundle, and `README_METADATA.txt`.

#### Dual Loading Modes into Simulation Studio (Tab 1)
When loading a real-world benchmark into Tab 1, users can choose between two distinct computational workflows:
1. **⚡ Direct Empirical Wrangled Mode (`btn-load-wrangled`)**:
   Consumes the empirical $(X, U)$ matrices directly to evaluate every registered reverse-engineering algorithm (**S2G**, **G2S**, **Voting Ensemble**, **NIR**, **FAST**, **CellBox Neural ODE**, **GENIE3**, **RidgeCV**, **inspre**, **LLC**, ... see [`docs/algorithms/`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/docs/algorithms/README.md)) without running numerical ODE integration ($\hat{\mathbf{A}} \mathbf{X} \approx -\mathbf{U}$).
2. **🔬 Biophysical Parameter Estimation Mode (`btn-load-biophysical`)**:
   Uses the real steady-state observations to estimate mechanistic parameters: basal production $v_i = B_i \cdot x_i^{\text{ctrl}}$, degradation $B_i = 1.0$, Hill affinities $K_{ij} = \text{median}(|X_j|) + 0.1$, and cooperativity $n=2.0$. The non-linear Hill ODE solver then integrates continuous relaxation trajectories $x_i(t)$ towards equilibrium ($\text{efnorm} \le 10^{-4}$).
