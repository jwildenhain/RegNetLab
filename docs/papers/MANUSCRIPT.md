# Simulating perturbation experiments to test how well regulatory networks can be reverse-engineered: the RegNetLab framework

> **Status: draft.** Assembled on 2026-12-06 from the documents in this repository (`docs/`, `SPECIFICATION.md`, `README.md`). Not peer reviewed. Authors, affiliations and the final title are left open.
> **Every number in the text is taken from a file of this repository; the file is named in square brackets** (paths relative to the repository root). Nothing was re-measured for this document.
> Statements that come from literature reports and were not checked against the papers are marked as such. The references at the end are those the repository's own documents cite; their bibliographic details were checked against the publishers' records on 2026-12-06 (see the note there).
> A shorter, non-technical version is [`WHITE_PAPER.md`](WHITE_PAPER.md).

**Software:** RegNetLab (until 2026-12-06 called IoRN, *Inference of Regulatory Networks*), repository `jwildenhain/gene-network-sim-inference` (Python package `grn-sim`, MIT licence).

## Abstract

**Background.** Methods that reverse-engineer gene regulatory networks from perturbation data are usually compared on a few published data sets in which the true network is only partly known, so a poor score cannot be traced to the method, the data or the reference.
**Methods.** RegNetLab simulates networks with known edges and Hill, neural-ODE, linear or single-cell count dynamics, builds perturbation experiments and pooled Perturb-seq screens (including partial screens) and four statistical data generators on the same graphs,
runs 25 registered inference algorithms through one interface, and scores each inferred network against the network that generated the data (AUPR read as a multiple of the share of true edges; a nine-state edge classification). The same algorithms are applied to measured data and to predicted knockdowns of a single-cell foundation model (CellGemma).
**Results.** The Python implementation reproduces the original MATLAB error counts on the *E. coli* SOS benchmark (46, 57, 46 and 41 errors for S2G, G2S, FAST and NIR). Scoring against a known truth exposed nine errors in how methods were applied or scored; fixing them moved, for example, inspre on 500-gene Hill data from AUPR 0.005 to 0.135.
On calibrated 100-gene screens the AUPR of inspre falls from 0.77 (noise-free input) to 0.24 when effects are estimated from 40 cells per perturbation. In 1,000 simulated screens all 20 evaluated algorithms beat a random ranking (AUPR 0.026) and a hubness-only control (0.054), but the best algorithm depends on the data generator
(CellBox on mechanistic data, SFINN on statistical data), and scores fall with noise, with fewer perturbed genes and with network size (best AUPR 0.22 at 500 genes, at most about 0.10 at 2000). On measured data the best algorithm is 1.2 times (*E. coli* SOS) and 2.5 times (Norman 2019, 16 factors) the random level, and on predicted pathway knockdowns the median algorithm is at 0.95 to 1.06 times chance.
**Conclusions.** Simulation shows what each method can recover under stated conditions and where mistakes in its use are likely; it does not by itself show how well a method works on a cell. The gap between simulated and measured performance is the open result of this work.

## 1. Introduction

Reverse-engineering a gene regulatory network (GRN) from perturbation data asks which gene regulates which other gene, and with what sign, given how the expression of all genes changes when one gene
is perturbed at a time. Methods for this problem come from regression, information theory, causal inference and, more recently, neural networks and single-cell perturbation models, and they are usually compared on a few published data
sets in which the true network is only partly known. Two limits follow. First, a benchmark without a known truth cannot say whether a method failed because of the method, the data or the reference. Second, a method's score on one data set says little about
how it behaves when noise, network size, kinetics, topology or the way the genes are perturbed change.

RegNetLab addresses both limits by *simulating* the experiment. A network with known edges and non-linear Hill kinetics is built, every gene is perturbed in turn (or a pooled single-cell CRISPR screen is simulated), and the resulting expression changes are the only thing
the algorithms see. Each inferred network is then scored against the network that generated the data. The same algorithms are run, unchanged, on published perturbation data where only a partial truth exists, so that simulated and measured performance can be set side by side.

The software descends from `phpIoRN`, a MATLAB and PHP system written for the Bachelor of Honours thesis of J. Wildenhain (2004/2005) and published as Wildenhain & Crampin (2006). The present Python implementation reproduces the thesis algorithms to the digit on the *E. coli* SOS benchmark, adds
further reverse-engineering methods (25 are registered now), single-cell Perturb-seq simulation, statistical data generators, partial screens and a web studio, and has been used to find and correct several errors in how methods are applied and scored (Section 3.2).

This document describes the framework (Section 2), what has been measured with it (Section 3), and what the measurements do and do not support (Section 4).

## 2. Methods

### 2.1 Networks, kinetics and perturbation experiments

**Kinetics.** The expression of gene *i* follows `dx_i/dt = s_i(x) − b_i x_i`, where the synthesis rate `s_i` is the basal rate `v_i` multiplied by a saturating (Hill) term for every inhibitor and one for every activator, plus the external
input `u_i` [`SPECIFICATION.md` §1; `docs/SIMULATION_OPTIONS.md` Part 1]. Hill coefficients, half-saturation constants, basal rates and degradation rates are drawn from the distributions of the specification (`SPECIFICATION.md` §1.3).
Three further engines are available: a CellBox-style neural ODE (`dx/dt = tanh(Σ_j W_ij x_j + b_i + u_i) − α_i x_i`), a linear dynamical system with closed-form steady state `x = (B − A)⁻¹ (v + u)`,
and a single-cell count engine that turns the Hill steady states into negative-binomial UMI counts [`docs/SIMULATION_OPTIONS.md` Part 2].

**Topologies.** Random (Erdős–Rényi), power-law (scale-free, preferential attachment), hierarchical (a scale-free block cloned and wired by preferential attachment) and modular (genes grouped in modules, 85 % of regulators drawn from the gene's own module) networks, with 6 to 2000 genes,
mean connectivity `k_av` of 0.1 to 10 (default 1.8) and an activator share of 0 to 1 (default 0.5) [`docs/SIMULATION_OPTIONS.md` Network]. The web studio adds signalling-cascade, feed-forward-loop, lineage-master-regulator and overlapping-regulon motifs [`docs/STUDIO_GUIDE.md`].

**Perturbation experiment.** The unperturbed steady state `x_ss` is found by integration until the squared displacement per step is below 1e-4. For every gene *j* in turn the perturbation is applied to gene *j* only, the system is integrated to its new steady state, and column *j* of the response matrix is
`X[:, j] = x_perturbed / x_ss − 1`. Indirect effects, feedback and attenuation along paths are therefore part of every column; nothing is drawn from a correlation model [`docs/SIMULATION_OPTIONS.md` Part 1].
Three perturbation modes exist: `input` (the default; the perturbation is added to the concentration of gene *j* *as seen by its regulators*, the thesis "tagged mRNA" device, so that gene *j*'s own dynamics are untouched), `knockdown` (production scaled by `1 − e`, default `e = 0.8`) and `knockout` (production set to 0).
A network that never settles is flagged *oscillating*. Each run is classified as *responsive*, *flat* (largest change under 5 %) or *oscillating* [`docs/SIMULATION_OPTIONS.md`]. Measurement noise is applied to every observed steady state
(`x · (1 + √δ · N(0,1) · (U(0,1) − 0.5))`, default `δ = 0.05`) [`SPECIFICATION.md` §4].

### 2.2 Single-cell Perturb-seq screens

A network can be turned into a pooled CRISPR screen with a single-cell readout in four stages [`docs/PERTURBSEQ.md`]: (1) steady states for every single knockdown or knockout, optionally double perturbations, with the ground truth (total log₂ effects, edge elasticities, a label per perturbation, epistasis against the log-additive null);
(2) cells, with guides of different efficiency, per-cell knockdown doses, escapers, knockout alleles and cell-to-cell noise propagated through the network by a linear-noise approximation (`lna`, default) or exact chemical-Langevin integration (`sde`);
(3) measurement, with doublets, ambient RNA, gene capture bias, batches, library size, Poisson or negative-binomial UMI sampling and guide calling, the truth being stored next to every observation; (4) a realism report comparing the screen with genome-scale targets.
`replogle_like` is a calibrated network preset (modular, `k_av` 2.5, 80 % activating edges, half-saturation constants anchored to the regulators' steady-state levels, guide efficiency 0.92); at 500 genes it meets six of seven realism targets and misses the mediated share (0.79 against ≥ 0.90) [`docs/PERTURBSEQ.md`].
*Partial screens* perturb m of n measured genes; they are scored per block (perturbed→perturbed, perturbed→unperturbed) [`docs/PERTURBSEQ.md`].

### 2.3 Statistical data generators

For the Virtual Cell Challenge tab the same graph can also generate data from four statistical models instead of ODEs: a linear structural equation model, a non-linear additive-noise structural causal model, a negative-binomial copula model and a probabilistic Boolean network, each at low, medium and high noise,
turned into a pooled single-cell CRISPR screen; the mechanistic generator is kept as a fifth, so that algorithms are compared on identical graphs [`docs/results/statgen_calibration.md`; `docs/results/vcc_screen_findings.md`].

### 2.4 Inference algorithms

Twenty-five algorithms are registered (and four more are experimental), all with the interface `fit(X, U)`, where X is genes × perturbations and U is zero except for each perturbed gene's own response [`docs/algorithms/README.md`]. They fall into six families:
*regression on perturbation data* (S2G, G2S, voting ensemble, score vote, NIR, FAST, RidgeCV), *response-matrix and transfer methods* (inspre, LLC, mean difference, network deconvolution, DMD-GRN, AtlasShift), *co-expression and statistical baselines* (Pearson, GENIE3, GRNBoost-lite, ARACNE, gene-level features),
*causal and DAG methods* (CausalGRN, NOTEARS), *neural and latent-space methods* (CellBox, DeepRIG, SFINN, CPA-Lite) and the null model *By-Chance*. Three of these (By-Chance, gene-level features, Pearson) are the registered *baselines that know nothing about direction*.
Output orientation differs between algorithms and is normalised for scoring by `grn_sim.inference.orientation`; a mistake in this normalisation was one of the errors found (Section 3.2). Algorithms either accept a partial screen as it is (`native`) or through an adapter that fits the perturbed block and extends it (`adapter`).
Each algorithm has a generated page describing the idea, orientation and what was measured [`docs/algorithms/`; wiki].

### 2.5 Scoring

Each inferred edge is classified against the truth into one of nine states (true-positive activator or inhibitor, missed, false positive, wrong sign, no edge); the studio reports eight metrics (power, specificity, PPV, signed PPV, FDR, false-positive rate, false-negative rate, total errors) and a 3×3 or 4×4 misclassification table [`SPECIFICATION.md` §6].
Threshold-free scoring uses the area under the precision–recall curve (AUPR) of the edge scores. Because the share of true edges is small (3 to 10 % in these networks), results are read as AUPR relative to that share ("lift over chance") [`docs/STUDIO_GUIDE.md`; `docs/results/CELLGEMMA_PATHWAYS_FINDINGS.md`].
Direct and total truths are distinguished: a method that returns total effects scores well against total effects and poorly against direct edges, and reporting only one rewards the wrong thing [`docs/INFERENCE_GAP_ANALYSIS.md` §2].
Held-out prediction is scored by the Pearson correlation of predicted and measured responses, and, on the Virtual Cell Challenge tab, with a port of the six leaderboard metrics of the 2026 challenge (perturbation discrimination, sampling-corrected expression error, Jaccard, NMAE, direction fidelity, direction reach), each placed between the context-mean baseline (0) and a replicate measured on the same cells (1) [`docs/VCC2026_SCORING.md`].

### 2.6 Benchmarks and data

*Measured data:* the 9-gene *E. coli* SOS DNA-repair pathway (Gardner et al. 2003), Norman et al. 2019 CRISPRa Perturb-seq (16 transcription factors), a DREAM4 in-silico network, and the Replogle et al. 2022 p53 circuit; the DREAM4, Replogle-p53 and one Norman set are generated by inverting a linear model of the truth and are *not* evidence about real data [`docs/INFERENCE_GAP_ANALYSIS.md` §6; `docs/REAL_WORLD_BENCHMARK_PROVENANCE_AND_USAGE.md`].
*Simulation archive:* every network and every algorithm's result are stored in a SQLite archive (516 networks, 12,900 algorithm rows at the time of writing [`docs/qualification/README.md`]).
*Pathway analysis with CellGemma:* expression responses to knockdowns of 229 genes in four signalling sets, predicted by the CellGemma model (Gemma-4-E4B with per-dataset decoders), were turned into matrices and given to the 25 algorithms [`docs/results/CELLGEMMA_PATHWAYS_FINDINGS.md`]. A second, regulon-style test fixed its design and decision rule before the generation: nine stress-response regulators were knocked down (3 cells each) and their OmniPath targets only read, with the knowledge-graph prompt, the bare gene symbol and shuffled partners as three conditions (81 generations) [`docs/results/cellgemma_stress_regulons.md`].

### 2.7 Software, testing and reproducibility

The package is MIT licensed, runs on Python 3.9 to 3.12 and is shipped as a wheel and a Docker image. Continuous integration runs ruff, mypy and the test suite on four Python versions, a browser-test job and a wheel build with a clean-install check [`.github/workflows/ci.yml`]. The test suite shipped in the container image (run at build time, again on the finished image) gave 1,202 passed, 19 skipped and 0 failed, including bit-for-bit equivalence with stored MATLAB results
[`docs/qualification/README.md`; `README.md` (moved to the wiki page Background-and-Thesis-Validation)]. Result pages derived from stored data are re-rendered and compared by `scripts/check_derived_docs.py`.
A 24-check installation, operation and performance qualification of the container (`scripts/qualify_container.py`) was run on 2026-12-06 [`docs/qualification/README.md`].

## 3. Results

### 3.1 The Python implementation reproduces the thesis software

On the nine-gene *E. coli* SOS benchmark (Thesis Table 4.1), the 3×3 confusion matrices of S2G, G2S, FAST and NIR are identical to those of the MATLAB implementation, with 46, 57, 46 and 41 total errors respectively
(coverage 56.8 %, 38.3 %, 55.6 % and 63.0 %). On a stored 60-gene MATLAB run (`random_nz60_run5_iot2_sig0.mat`) the confusion vectors of S2G and NIR agree bit for bit
[`README.md` §Core capabilities, now `wiki/Background-and-Thesis-Validation.md`; tests `tests/test_inference.py::test_matlab_equivalence_sos_table_4_1`, `::test_matlab_equivalence_60_gene_archive`].
A separate comparison of the fast leave-one-out version of G2S with MATLAB shows that the default fast path differs on rank-deficient X and the exact path matches (project notes, `grn-sim-g2s-matlab-equivalence`; not documented in `docs/`).

### 3.2 Benchmarking found errors in how methods were applied and scored

Because every algorithm is scored against a known truth, mistakes show up as implausible scores. The ones found and fixed are listed with their measured effect
[`docs/TODO.md`; `docs/INFERENCE_GAP_ANALYSIS.md`; `docs/results/notears_partial_diagnosis.md`; `docs/results/fast_diagnosis.md`]:

| algorithm / component | what was wrong | before → after |
|---|---|---|
| RidgeCV, additive mode | the perturbed gene's own term was excluded, so the spike in `−U` leaked into other regressors | AUPR 0.07 (random level) → 0.86 on noise-free linear data with the own term allowed |
| inspre on Hill data | each response was divided by the perturbed gene's own response, which is almost zero when the perturbation acts on the regulator input | F1 0.00, AUPR 0.005 at 500 genes → F1 0.255, AUPR 0.135; AUPR 0.264 at 200 genes |
| NOTEARS, GENIE3, DMD-GRN, GRNBoost-lite on screens | scored transposed by the partial-screen and paper-algorithm scripts; NOTEARS looked worse with more perturbed genes | NOTEARS balanced AUPR at 500 genes 0.06 / 0.01 → 0.28 / 0.36 (30 / 100 perturbed); flat at 0.33–0.42 at 100 and 250 genes |
| FAST | the identity in its first estimate (`A₀ = I + A`) cost a top-K slot per row on a self-edge | Hill data, 50 / 100 genes, F1 0.35 / 0.28 → 0.45 / 0.35 |
| CellBox | inputs of about 0.1 (log fold change) were fed to a `tanh` envelope; and at 100 genes the size-scaled penalty started too late | AUPR 0.03–0.06 → 0.45–0.60 on 100-gene screens after rescaling; 100-gene F1 0.03 → 0.20 after the penalty change |
| Top-K selection (RidgeCV, GENIE3, CPA-Lite, CellBox) | K was gated by a magnitude threshold or not wired | 200 genes, F1: RidgeCV 0.172 → 0.334, GENIE3 0.038 → 0.102 |
| GRNBoost-lite | looked at 10 % of the regulators per split (a thousands-of-genes setting) | F1 0.18 → 0.25 at 50 genes, 0.13 → 0.20 at 100 |
| CPA-Lite, 1000 genes | a dense graph was drawn three times (not the model) | 105 minutes and 24 GB → 7.3 s and 1.7 GB |
| BLAS threads after a screen simulation | a process pool forked beside OpenBLAS's thread pool deadlocked | 4 of 6 runs hung → 0 of 6 |

The ranking of methods depends on what the truth is. Scored against total effects, mean difference is perfect by definition and methods that keep indirect effects lead; against direct edges the order reverses. Gene-level features alone (hubness) score 0.05–0.07 against direct edges and 0.3–0.5 against total effects,
so much of the "total" signal is hubness [`docs/INFERENCE_GAP_ANALYSIS.md` §2]. Reporting one truth only rewards the wrong thing.

### 3.3 On calibrated single-cell screens of 100 genes, everything drops once cells are noisy

On 100-gene `replogle_like` networks (knockdown screens, 40 cells per perturbation, four seeds, sd 0.04–0.11) the direct-edge AUPR of inspre is 0.77 with the noise-free truth as input, 0.24 with effects estimated from cells and 0.31 after removing non-significant effects
(S2G 0.76 / 0.35 / 0.24; NIR 0.59 / 0.28 / 0.27). A rank consensus of four interventional-aware methods (inspre, mean difference, bicycle-lite, DOTEARS-lite) reached 0.51 on raw estimates against 0.40 for its best member, but not after denoising (0.35 against 0.31), so that gain is conditional
[`docs/INFERENCE_GAP_ANALYSIS.md` §2]. The number of cells and the knockdown efficiency matter more than the choice of method: from 20 to 100 cells every method roughly doubles (inspre 0.18 → 0.50 at efficiency 0.92) and from efficiency 0.92 to 0.5 every method roughly halves
(inspre 0.33 → 0.14 at 40 cells) [`docs/INFERENCE_GAP_ANALYSIS.md` §5]. A noisy prior of true edges adds at most +0.07 (inspre) or +0.09 (mean difference), and only through the prior's own edges; scored on pairs outside the prior the change is ≤ +0.02 [§4].

### 3.4 On measured data, no method is clearly better than the others

Edge AUPR on the two datasets that are measured (and not generated from the truth) [`docs/INFERENCE_GAP_ANALYSIS.md` §6]:

| dataset | random | best | range of the ten algorithms shown |
|---|---|---|---|
| *E. coli* SOS (9 genes) | 0.57 | 0.66 (NIR, GENIE3) | 0.57–0.66 |
| Norman 2019 (16 transcription factors) | 0.11 | 0.27 (GENIE3) | 0.14–0.27 |

On the three datasets generated by inverting a linear model of the truth (DREAM4 10 genes, Replogle p53 12 genes, Norman TF16), inspre, LLC and RidgeCV reach 1.00; this is a property of the generator and not evidence about real data. On the 105-gene Norman matrix, which has no ground truth, the matrix is ill-conditioned
(condition number 5e4) and inspre's solution has spectral radius 1.8, violating its stable-feedback assumption (flagged `unstable`).

### 3.5 Partial screens: perturbing few genes limits what can be found

At 500 genes with 30 or 100 perturbed genes (100 cells per perturbation, 3 seeds, random selection; random-level AUPR 0.003–0.006) the AUPR on edges among perturbed genes / from perturbed to unperturbed genes was, for example, 0.53 / 0.22 (inspre, 30 perturbed), 0.41 / 0.35 (mean difference), 0.27 / 0.29 (NIR) and
0.48 / 0.27 (consensus, 100 perturbed) [`docs/INFERENCE_GAP_ANALYSIS.md` §11]. With 30 effective perturbed genes at 500 genes only about 12 % of true edges have a perturbed regulator and can be identified from interventions [`docs/PERTURBSEQ.md`]. Predicting the missing perturbations from the partial screen alone is not possible (leave-one-out r = 0.03);
filling the missing columns with the mean of three source contexts lets every method score edges whose regulator was never perturbed (0.22–0.70 against a random level of 0.02) but did not improve the observed blocks, and hurt when the target network differed from the sources
(30 % rewired: inspre 0.22 → 0.09) [`docs/INFERENCE_GAP_ANALYSIS.md` §11; `docs/results/impute_partial_screen_same_noise_sources.md`].

### 3.6 Scores fall with network size, and some methods become impractical

One network per size (seed 7, calibrated kinetics, one single-gene perturbation per gene), AUPR [`docs/SCALE_BENCHMARK.md`]: the best algorithm reaches 0.22 at 500 genes (CellBox) and 0.17–0.18 at 1000 (AtlasShift, CausalGRN, SFINN), and at most about 0.10 at 2000 genes; CellBox and ARACNE reach 0.00 at 2000 genes.
In the 12–16 gene archive the mean AUPR of the same algorithms is 0.27–0.51. The fall is a property of the setting, not of one change: the networks, kinetics and perturbation design differ between the columns. With one condition per gene the system is saturated (as many unknown regulators per gene as experiments), and the effects are mostly indirect (mediated share 0.79 at 500 genes, 0.85 at 1000, against about 0.985 in genome-scale screens).
Run time grows steeply for some methods: at 2000 genes the voting ensemble needed 7,712 s and G2S 4,248 s, against 1 s for Pearson; at 500 genes CellBox took 3 s, NIR 18 s and RidgeCV 1 s [`docs/SCALE_BENCHMARK.md`; full table `docs/results/algorithm_runtimes.md`]. Only one network per size was run, so small differences between neighbouring algorithms are not evidence of a ranking.

### 3.7 Mechanistic and statistical data rank the algorithms differently

In a corpus of 1,000 simulated screens (100 settings × 10 seeds, 22 rows including two controls, five data generators on identical graphs), all 20 evaluated algorithms beat both a random ranking (AUPR 0.026) and a hubness-only control (0.054); the best, CellBox, reaches 0.341 (95 % CI 0.333–0.349) and cannot be separated from SFINN (0.340); DMD-GRN is lowest at 0.123
[`docs/results/vcc_screen_findings.md`]. CPA-Lite was dropped before the benchmark because it failed an admission test on noise-free data (no better than the hubness-only control). The top algorithm depends on the data: on mechanistic (Hill) data CellBox leads (AUPR 0.500, lift 19.7×) followed by S2G (0.486, 19.1×); on the four statistical generators pooled, SFINN leads (0.336, 13.0×),
followed by mean difference (0.305) and CellBox (0.302) [`docs/results/mechanistic_vs_statistical_top5.md`]. In the baseline setting, S2G drops from 0.611 on mechanistic data to 0.349–0.355 on three of the statistical generators (p = 0.002, ten paired seeds) and 0.277 on the Boolean generator, whereas SFINN is unchanged (0.380 against 0.316–0.403, not significant)
[`docs/results/vcc_screen_findings.md`]. Raising the noise from low to high lowers the AUPR of 19 of the 20 algorithms (CellBox 0.399 → 0.305, p = 7.6e-14); the exception is GRNBoost, the second-lowest, which rises from 0.116 to 0.143 (p = 0.0045) [same file, "Noise level"].

### 3.8 Unseen perturbations are not predictable from the inferred structure

When a perturbation is held out (about 25 % of the perturbations, never seen by any model), the linear-Jacobian predictor `R = ± A⁺ u` is exactly zero for the held-out gene (Pearson r 0.000 for the voting ensemble and AtlasShift, against 0.493 for seen targets of the voting ensemble on a 16-gene network); RidgeCV, DMD-GRN and CellBox reach 0.10–0.16.
With the true structure and Hill kinetics refitted, the held-out response is predictable (r ≈ 0.48 at 1 % noise, 0.46 ± 0.07 over 24 networks), but with the structure inferred by G2S, NIR or the voting ensemble it is within about 0.03 of a mean-profile null (+0.054 / +0.047 / +0.041); a Hill forward search reaches +0.15 ± 0.07 (17 of 24 wins).
For knockdown data a design-only prior (the targeted gene drops) already gives r = 0.79 over all genes and 0.00 on off-target genes, which is why scores must be computed on off-target genes [`README.md` §VCC (wiki: Virtual-Cell-Challenge-Benchmark); `docs/HOLDOUT_RESEARCH.md`].
Across cell contexts, the plain mean of three source atlases already reaches held-out r ≈ 0.49 (activation) and 0.90 (knockdown, all genes); none of three calibrated transfer predictors beats it (every paired difference within ± 0.02, s.e. 0.01–0.03), and at 30 % rewiring the true-structure oracle is ahead by +0.17 ± 0.05 [`docs/CROSS_CONTEXT_TRANSFER.md`].
AtlasShift's correlation falls from 0.662 with identical wiring to 0.322 at 50 % rewiring; the voting ensemble stays near 0 [wiki: Virtual-Cell-Challenge-Benchmark].

### 3.9 On the simulation archive of small networks

Over 471 archived networks of up to 16 genes, the best mean F1 at each algorithm's own edge count is 0.50 (AtlasShift), 0.48 (FAST), 0.46 (SFINN) and 0.45 (CellBox), against 0.20 for the by-chance null; G2S is lowest of the real methods at 0.30 [`docs/results/archive_leaderboard.md`]. The standard deviation of F1 within an algorithm (0.15–0.28) exceeds most differences between neighbouring ranks.

### 3.10 Curated CAR T and GPNMB networks and the CellGemma pathway analysis

*Simulated curated networks.* Two networks written from the CellGemma report's CAR T example (GPNMB regulation in thyroid carcinoma, 31–32 genes; signalling inside a 4-1BB/CD3ζ CAR T cell, 44–47 genes) were checked against OmniPath (40 of 47 GPNMB edges of the two top evidence tiers and 45 of 67 CAR T edges have a direct database edge; none has the opposite sign), revised, and given to all 25 algorithms
with generic anchored kinetics. RidgeCV and S2G are in the top three on all four networks (AUPR 0.74–0.79 for RidgeCV on three of them, 0.65 on the extended CAR T network, which is *below* a random network of the same size, 0.81 ± 0.05). The report's lead gene EPHA2 has no direct database edge to GPNMB in the direction of the table, so it cannot be recovered
[`docs/results/cellgemma_cases.md`]. These runs say how algorithms cope with these topologies, not what thyroid or T cells do.

*Predicted knockdowns of four signalling sets.* One predicted knockdown per gene (CellGemma, K562 decoder) for tRNA synthetases / integrated stress response (29 genes), NF-κB (59), DNA damage repair (117) and JAK-STAT (54), 391 generations, was turned into matrices and given to the 25 algorithms, scored against OmniPath edges and, where a measured reference existed, against the Replogle K562 essential-gene screen
(2,057 knockdowns) [`docs/results/CELLGEMMA_PATHWAYS_FINDINGS.md`]. The median of the 22 non-baseline algorithms scores 0.95–1.06× chance on the predicted knockdowns (best 1.14–1.51×) and 1.0–1.5× on the measured screen (best 1.4–2.2×); the 95th percentile of the best of 25 random rankings is 1.1–2.7×. In 6 of 15 set/source combinations at least one algorithm clears the random bar, by 0.01–0.3×.
The predicted profiles are mostly generic (within-set Spearman 0.60 against 0.54 for shuffled labels for tRNA, but after centring the gene-specific agreement is 0.08 (p 0.26) and 0.04 (p 0.09)); choosing other genes within a set does not improve agreement or edge recovery beyond random subsets of the same size. For 39 drugs with targets in the sets, the predicted response does not resemble the knockdown of the target
(normalised rank of the target 0.33–0.59 against 0.5 for chance), and graphs built from drug responses beat degree-matched shuffles of the target labels in 3 of 8 cases, by 0.02–0.19 in AUPR/chance, which is a weak hint and not a result. The same algorithms score 5.3–13.6× chance (median) on simulated networks of 100–250 genes. Simulating the pathways' own OmniPath topologies (28–117 genes, 100 cells per knockdown, three seeds) gives a median 5.7× (tRNA) and 4.1× (DNA damage repair), against about 1× on the predicted and the measured knockdowns, so for these two sets the gap lies in the data or the reference edges, not in the graph or the algorithms;
for NF-κB and JAK-STAT, whose graphs are dense (19 % and 24 % of all ordered pairs), the simulated median is 1.0× too, so those two sets cannot test edge recovery [`docs/results/cellgemma_pathways_matched_simulation.md`].

*Predicted knockdowns of nine stress-response regulators.* Because the four sets above score every gene against every other gene, a second test asked the question the other way round: can the targets of a regulator be recovered from the predicted knockdown of that regulator? Nine regulators (ATF4, DDIT3, ATF3, ATF6, XBP1, TP53, NFE2L2, FOXO3, CEBPB; HSF1 was dropped by the selection rule because it is not in the model's K562 panel) were knocked down in the K562 decoder (3 control cells each), 150 of their OmniPath targets were only read, and the algorithms ranked the 9 × 150 regulator–target pairs (327 true, 24 %; best possible lift 4.1). The median lift of the 22 non-baseline algorithms is 1.04× on the knowledge-graph prompt (AUROC 0.51), 1.03× on the bare symbol and 1.02× on shuffled partners, against 1.00× for chance; the best algorithm (1.13×) does no better than a random ranking can by luck (1.11×, p 0.03), and 2 of 22 algorithms have p < 0.05 on the knowledge-graph prompt, 0 on the symbol, 4 on shuffled partners. The prompt adds nothing measurable (paired over the algorithms, +0.012 lift units against the symbol, p 0.12; +0.006 against shuffled partners, p 0.30), and removing the shared response leaves the median at 1.04–1.07×. The same 327-edge graph simulated as a partial screen gives a median of 3.1× (best 3.7×), so by the rule fixed beforehand (success: median ≥ 3× and a paired p < 0.05 above both controls) the outcome is *no recovery*, and the failure lies in the predictions, not in the algorithms or the reference [`docs/results/cellgemma_stress_regulons.md`]. The model listed the regulator itself as lowered in only 1 of 27 knowledge-graph generations, 10 to 15 of 27 generations per condition hit the 8,192-token limit, and the own entries were replaced by the rule written beforehand; the test therefore cannot say that the model knows nothing about stress regulators, only that the edges recovered from three averaged cells are at chance.

### 3.11 The container passes a 24-check qualification

On 2026-12-06 image `1.0.5-33403b5p1` was qualified on a fresh container with an empty volume: 24 checks passed, 0 failed, 1 recorded (image identity) in 3,696 s. The checks include 40 networks of 50 genes from every simulator and topology with all 25 algorithms each, 19 malformed requests refused with a 4xx, exports, the job queue (accept, 409 while busy, cancel), determinism (same seed, same network and same best score), a 24-job soak and a restart (archive rows unchanged, healthy after 17 s). The later image `1.0.5-34cc82c`, built after the UI review and the citation fixes, was qualified the same day with the same script: 24 passed, 0 failed, 1 recorded, 3,749 s (restart healthy after 32 s, 1,221 tests passed in the image build).
In the sweep the best algorithm per run scored AUPR 0.04–0.85 against 0.03–0.15 for a random ranking, and eight different algorithms won at least one of the 40 runs; the flat dynamics category is the hard case (best AUPR 0.04 against 0.03). All 25 algorithms take 14–120 s on a 50-gene network (median about 30 s); the container used 1.7–1.8 GB [`docs/qualification/README.md`].

## 4. Discussion

### 4.1 What the results support

*Benchmarking against a known truth finds mistakes in the use of a method.* Nine errors were found because a score was implausible (a method below the random level, a method that got worse with more data, a run that took 105 minutes), not because the code failed (Section 3.2). Several of them changed a score by an order of magnitude
(RidgeCV 0.07 → 0.86, inspre 0.005 → 0.135 AUPR). One of them, scoring a transposed matrix, affected four algorithms at once. A comparison on measured data alone would not have shown any of these, because the truth is not known well enough.

*No algorithm is best.* Eight different algorithms won at least one of the 40 qualification runs; CellBox and SFINN cannot be separated in the 1,000-screen corpus; CellBox leads on mechanistic data and SFINN on statistical data (Sections 3.7, 3.11). Which algorithm is the right one depends on the data generator, the noise, the number of perturbed genes and the definition of the truth (direct or total).

*The experimental design matters at least as much as the method.* From 20 to 100 cells per perturbation every method roughly doubles, and from knockdown efficiency 0.92 to 0.5 every method roughly halves (Section 3.3); with 30 of 500 genes perturbed only about 12 % of true edges have a perturbed regulator (Section 3.5).

*Structure is not prediction.* Networks inferred by the structure-learning methods did not predict held-out perturbations beyond a mean-profile null, while the plain average of three source contexts was already hard to beat (Section 3.8). If the aim is to predict a new perturbation, the edges are the wrong thing to score.

### 4.2 The gap between simulated and measured performance

On simulated screens the best algorithm scores 0.24 to 0.50 AUPR, about ten to twenty times the random level (Sections 3.3, 3.7). On measured data the best algorithm is 1.2 times (SOS), 2.5 times (Norman 2019) and 1.4 to 2.2 times (the K562 essential-gene screen, Section 3.10) the random level, and the same 25 algorithms score 5.3 to 13.6 times chance on simulated 100 to 250-gene networks.
The data of this work do not say which of the following explains the gap, and they may all contribute: the reference edges (database edges, partly curated from the literature) are not the edges that produce a transcriptional response in one cell line; the measured responses are dominated by a shared stress and growth programme
(for the CellGemma predictions the gene-specific part was 0.04 to 0.08 after centring, Section 3.10); the generic kinetics and the Gaussian or negative-binomial noise of the generators are easier than a cell; and the simulated networks are sparse, random-wired or modular graphs with a share of true edges of 3 to 10 %, which real pathway graphs may not be.
A simulation of the pathway topologies (same graph, 100 cells per knockdown, the simulator's knockdown efficiency, not the measured screen's) separates the last two from the first two for the sets where it can: for tRNA (5.7×) and DNA damage repair (4.1×) the graph is recoverable from simulated data, so the explanation lies with the data and the reference edges; for NF-κB and JAK-STAT it is not recoverable even from simulated data (1.0×), so they say nothing (Section 3.10). The regulon-style test of nine stress regulators gives the same picture (1.04× on the predictions, 3.1× on the simulated counterpart). It does not separate the data from the reference edges.

### 4.3 Limitations and threats to validity

- **Simulator-bound.** Most numbers describe how the algorithms behave on data generated by the simulators of this package. The generators are assumptions: a linear structural equation model favours linear methods, a Hill model favours methods with a saturating form, and the Perturb-seq calibration presets reproduce selected statistics of a published screen, not the screen.
- **Generic kinetics.** The curated CAR T and GPNMB networks use anchored generic kinetics, not fitted parameters. They show how algorithms cope with these topologies, not what T cells or thyroid cells do (Section 3.10).
- **Small samples of networks.** The scale benchmark has one network per size, the qualification sweep one run per setting, and the archive (471 networks of up to 16 genes) has standard deviations of F1 (0.15 to 0.28) larger than most differences between neighbouring ranks. Differences between neighbouring algorithms in these tables are not evidence of a ranking.
- **Measured data are few and small.** Two data sets with a partly known truth were used (9 genes; 16 transcription factors); three further "real-world" sets are generated by inverting a linear model of the truth and say nothing about real data (Section 3.4). The 105-gene Norman matrix has no ground truth and is ill-conditioned.
- **Predicted, not measured.** The CellGemma pathway analysis scores *predicted* knockdowns of one cell line. The prompt of the model partly names the interaction it is later scored on (STRING partner sentences name 247 of the 812 tRNA gene pairs), the profiles are mostly generic, and a strongly-triggered subset of genes that looked better was one hit in 36 tests, where two are expected by chance (Section 3.10). In the stress-regulator test only three cells per regulator were averaged, the regulator's own knockdown was mostly absent from the predictions, many generations hit the token limit, the reference (OmniPath) is not cell-type specific, K562 was unstressed, and six paired comparisons were not corrected for multiplicity.
- **Tuning.** Several algorithms were changed after their first scores looked wrong (Section 3.2). A method that was not examined as closely as the ones in that table may carry an error of the same kind. The per-algorithm pages list what was measured and what was left alone.
- **Third-party numbers.** The Virtual Cell Challenge rank and score of the AtlasShift entry are those stated in the port's docstring and were not verified here.
- **Qualification is not validation.** The 24 checks are a software check of one image on one machine, with no change control, signatures or independent reviewer [`docs/qualification/README.md`].

### 4.4 Suggested use

For a new data set, run a few algorithms from different families, report each as a multiple of the random level and of a hubness-only control, say whether the score is against direct or total effects, and treat a score within about 1.5 times chance as no evidence. When the experiment can still be designed, spend the budget on cells per perturbation, knockdown efficiency and the number of perturbed genes before spending it on the choice of method.

## 5. Conclusions

RegNetLab provides a way to ask, for a stated network, kinetics, noise and experimental design, how much of a regulatory network 25 reverse-engineering algorithms can recover, and it applies the same algorithms unchanged to measured and predicted data. Under the simulated conditions every evaluated algorithm beats a random ranking and a hubness-only control, no algorithm is best across conditions,
and the scores depend as much on the number of cells, the knockdown efficiency and the number of perturbed genes as on the method. Using a known truth also exposed nine errors in how methods were applied and scored, which a comparison on measured data alone would not have shown. On measured data and on predicted knockdowns the same algorithms are only a little above the random level.
The reason for that gap is not yet known; separating the reference, the data and the simulator is the next experiment.

## Data and code availability

The code, the documents quoted here and the tests are in <https://github.com/jwildenhain/gene-network-sim-inference> (MIT licence, Python package `grn-sim`, wiki sources in `wiki/`). The container images `grn-sim-phpiorn:1.0.5-33403b5p1` and `grn-sim-phpiorn:1.0.5-34cc82c` were qualified on 2026-12-06; its qualification report is in `docs/qualification/`.
Result tables and their generating scripts are in `docs/results/` (derived pages are re-rendered and compared by `scripts/check_derived_docs.py`). The measured data sets are those of the cited publications (the Norman et al. 2019 matrix is on Harvard Dataverse, doi:10.7910/DVN/Q2ZV3E, in the GEARS copy, and is only needed for the 105-gene case). The CellGemma predictions are those of the CellGemma pilot
described in `docs/results/CELLGEMMA_PATHWAYS_FINDINGS.md`; the model weights are not part of this repository. The video of the studio walk-through is recorded by `scripts/record_studio_tour.py` and is not tracked in git.

## References

Entries are those named in this repository's documents (`docs/`, `README.md`, `src/grn_sim/inference/descriptions.py`). On 2026-12-06 each entry with a record was checked against the publisher's metadata (Crossref; Europe PMC for entry 1; the PMLR and NeurIPS proceedings pages and arXiv for entries 10 and 15): title, authors, venue, year, volume, pages and DOI. Entries 2, 16 and 17 have no such record and say so. The check corrected the DOI of entry 1 (the one in the repository's README pointed to nothing), the DOI of entry 7 (it pointed to a different paper, the DREAM3 assessment of Prill et al.), the year, authors and title of entry 11, and the venues of the two methods in entry 14.

1. Wildenhain J, Crampin EJ. Reconstructing gene regulatory networks: from random to scale-free connectivity. *IEE Proc Syst Biol* 2006; 153(4):247-256. doi:10.1049/ip-syb:20050092.
2. Wildenhain J. *In Silico Modelling of Gene Networks and Reverse Engineering of Transcriptional Networks.* Bachelor of Honours thesis, University of Edinburgh, 2004/2005 (Table 4.1: the *E. coli* SOS benchmark). Unpublished; no record to check.
3. Gardner TS, di Bernardo D, Lorenz D, Collins JJ. Inferring genetic networks and identifying compound mode of action via expression profiling. *Science* 2003; 301(5629):102-105. doi:10.1126/science.1081900. (NIR; SOS data.)
4. Norman TM, Horlbeck MA, Replogle JM, Ge AY, et al. Exploring genetic interaction manifolds constructed from rich single-cell phenotypes. *Science* 2019; 365(6455):786-793. doi:10.1126/science.aax4438.
5. Replogle JM, Saunders RA, Pogson AN, Hussmann JA, et al. Mapping information-rich genotype-phenotype landscapes with genome-scale Perturb-seq. *Cell* 2022; 185(14):2559-2575.e28. doi:10.1016/j.cell.2022.05.013.
6. Marbach D, Schaffter T, Mattiussi C, Floreano D. Generating realistic *in silico* gene networks for performance assessment of reverse engineering methods. *J Comput Biol* 2009; 16(2):229-239. doi:10.1089/cmb.2008.09TT. Marbach D, Prill RJ, Schaffter T, Mattiussi C, Floreano D, Stolovitzky G. Revealing strengths and weaknesses of methods for gene network inference. *Proc Natl Acad Sci USA* 2010; 107(14):6286-6291. doi:10.1073/pnas.0913357107. (The DREAM4 in-silico networks.)
7. Huynh-Thu VA, Irrthum A, Wehenkel L, Geurts P. Inferring regulatory networks from expression data using tree-based methods (GENIE3). *PLoS ONE* 2010; 5(9):e12776. doi:10.1371/journal.pone.0012776.
8. Moerman T, Aibar Santos S, Bravo González-Blas C, Simm J, et al. GRNBoost2 and Arboreto: efficient and scalable inference of gene regulatory networks. *Bioinformatics* 2019; 35(12):2159-2161. doi:10.1093/bioinformatics/bty916.
9. Margolin AA, Nemenman I, Basso K, Wiggins C, et al. ARACNE: an algorithm for the reconstruction of gene regulatory networks in a mammalian cellular context. *BMC Bioinformatics* 2006; 7(Suppl 1):S7. doi:10.1186/1471-2105-7-S1-S7. Margolin AA, Wang K, Lim WK, Kustagi M, et al. Reverse engineering cellular networks. *Nat Protoc* 2006; 1(2):662-671. doi:10.1038/nprot.2006.106. Basso K, Margolin AA, Stolovitzky G, Klein U, et al. Reverse engineering of regulatory networks in human B cells. *Nat Genet* 2005; 37(4):382-390. doi:10.1038/ng1532.
10. Zheng X, Aragam B, Ravikumar P, Xing EP. DAGs with NO TEARS: continuous optimization for structure learning. *Advances in Neural Information Processing Systems 31 (NeurIPS 2018)*. arXiv:1803.01422.
11. Brown BC, Tokolyi A, Morris JA, Lappalainen T, et al. Large-scale causal discovery using interventional data sheds light on gene network structure in K562 cells (inspre). *Nat Commun* 2025; 16(1). doi:10.1038/s41467-025-64353-7. Preprint: bioRxiv 2023, doi:10.1101/2023.10.13.562293.
12. Feizi S, Marbach D, Médard M, Kellis M. Network deconvolution as a general method to distinguish direct dependencies in networks. *Nat Biotechnol* 2013; 31(8):726-733. doi:10.1038/nbt.2635.
13. Yuan B, Shen C, Luna A, Korkut A, et al. CellBox: interpretable machine learning for perturbation biology with application to the design of cancer combination therapy. *Cell Syst* 2021; 12(2):128-140.e4. doi:10.1016/j.cels.2020.11.013.
14. DeepRIG: Wang J, Chen Y, Zou Q. Inferring gene regulatory network from single-cell transcriptomes with graph autoencoder model. *PLoS Genet* 2023; 19(9):e1010942. doi:10.1371/journal.pgen.1010942. SFINN: Wang Y, Zhou F, Guan J. SFINN: inferring gene regulatory network from single-cell and spatial transcriptomic data with shared factor neighborhood and integrated neural network. *Bioinformatics* 2024; 40(7):btae433. doi:10.1093/bioinformatics/btae433.
15. Lotfollahi M, Klimovskaia Susmelj A, De Donno C, Hetzel L, et al. Predicting cellular responses to complex perturbations in high-throughput screens (CPA). *Mol Syst Biol* 2023; 19(6):e11517. doi:10.15252/msb.202211517. Rohbeck M, Clarke B, Mikulik K, Pettet A, Stegle O, Ueltzhöffer K. Bicycle: intervention-based causal discovery with cycles. *Proc Mach Learn Res (CLeaR 2024)* 236:209-242. Lopez R, Hütter J-C, Pritchard JK, Regev A. Large-scale differentiable causal discovery of factor graphs (DCD-FG). *Advances in Neural Information Processing Systems 35 (NeurIPS 2022)*: 19290-19303.
16. Roohani YH, Hua TJ, Tung P, Bounds LR, et al. Virtual Cell Challenge: toward a Turing test for the virtual cell. *Cell* 2025; 188(13):3370-3374. doi:10.1016/j.cell.2025.06.008 (the Arc Institute challenge; this work uses a 2026 leaderboard entry). The AtlasShift port is of the public GitHub code `kaipengm2/Virtual-Cell-Challenge-2026` (no publication; its rank and score were not verified here).
17. CellGemma: Google DeepMind, open model built on Gemma 4 E4B (Hugging Face `google/cellgemma-e4b`, Apache 2.0; the model card names no paper). Used here with per-dataset expression decoders, as described in `docs/results/CELLGEMMA_PATHWAYS_FINDINGS.md`.
18. Türei D, Valdeolivas A, Gul L, Palacio-Escat N, et al. Integrated intra- and intercellular signaling knowledge for multicellular omics analysis (OmniPath). *Mol Syst Biol* 2021; 17(3):e9923. doi:10.15252/msb.20209923. Szklarczyk D, Kirsch R, Koutrouli M, Nastou K, et al. The STRING database in 2023: protein-protein association networks and functional enrichment analyses for any sequenced genome of interest. *Nucleic Acids Res* 2023; 51(D1):D638-D646. doi:10.1093/nar/gkac1000. Both are the reference interaction databases of Section 3.10; the versions used are recorded in `docs/results/CELLGEMMA_PATHWAYS_FINDINGS.md`.

## Supplement: where each section's numbers come from

| section | files |
|---|---|
| 2.1-2.3, simulation options | `docs/SIMULATION_OPTIONS.md`, `docs/PERTURBSEQ.md`, `docs/ARCHITECTURE.md`, `SPECIFICATION.md` |
| 2.4, algorithms | `docs/algorithms/` (generated), `src/grn_sim/inference/descriptions.py` |
| 2.5, scoring | `SPECIFICATION.md`, `docs/VCC2026_SCORING.md`, `docs/INFERENCE_GAP_ANALYSIS.md` |
| 3.1 | `tests/test_inference.py`, wiki page Background-and-Thesis-Validation |
| 3.2 | `docs/TODO.md`, `docs/INFERENCE_GAP_ANALYSIS.md`, `docs/results/notears_partial_diagnosis.md`, `docs/results/fast_diagnosis.md` |
| 3.3-3.5 | `docs/INFERENCE_GAP_ANALYSIS.md`, `docs/PERTURBSEQ.md`, `docs/results/impute_partial_screen_same_noise_sources.md` |
| 3.6 | `docs/SCALE_BENCHMARK.md`, `docs/results/algorithm_runtimes.md` |
| 3.7 | `docs/results/vcc_screen_findings.md`, `docs/results/mechanistic_vs_statistical_top5.md` |
| 3.8 | `docs/HOLDOUT_RESEARCH.md`, `docs/CROSS_CONTEXT_TRANSFER.md`, wiki page Virtual-Cell-Challenge-Benchmark |
| 3.9 | `docs/results/archive_leaderboard.md` |
| 3.10 | `docs/results/cellgemma_cases.md`, `docs/results/CELLGEMMA_PATHWAYS_FINDINGS.md` |
| 3.11 | `docs/qualification/README.md`, `docs/qualification/1.0.5-33403b5p1.md`, `docs/qualification/1.0.5-34cc82c.md` |
