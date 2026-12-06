# RegNetLab: simulate, infer, score

[![CI](https://github.com/jwildenhain/gene-network-sim-inference/actions/workflows/ci.yml/badge.svg)](https://github.com/jwildenhain/gene-network-sim-inference/actions/workflows/ci.yml)
[![Python](https://img.shields.io/badge/Python-3.9%2B-blue.svg)](https://www.python.org/)
[![Docker](https://img.shields.io/badge/Docker-Ready-2496ED.svg)](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/Dockerfile)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/LICENSE)
[![Wiki](https://img.shields.io/badge/docs-wiki-informational.svg)](https://github.com/jwildenhain/gene-network-sim-inference/wiki)

RegNetLab (a laboratory for regulatory networks) **simulates** a gene regulatory network and a perturbation experiment on it, **reverse-engineers** the network back from the measurements with 25 algorithms, and **scores** every algorithm against the network that generated the data.
Because the truth is known, you can ask what a method can recover under a stated noise level, network size, kinetics and experimental design, and compare that with what the same method does on measured data.

It is used through a web studio (six tabs), a Python library and a command line, and ships as a Docker image.

> **Name.** RegNetLab is the new name (2026-12-06) of the software that was called "GRN-Sim & phpIoRN 2.0" and, in between, IoRN (*Inference of Regulatory Networks*); it descends from the `phpIoRN` of the 2006 paper cited below.
> The Python package, the command line, the Docker image and the repository are **not renamed yet**: they are still `grn-sim` / `grn_sim` / `grn-sim-phpiorn` and `gene-network-sim-inference`. The steps and what each breaks are on the wiki page [Naming and rename plan](https://github.com/jwildenhain/gene-network-sim-inference/wiki/Naming-and-Rename-Plan).

![The simulation and inference studio, Tab 1 after one run (dark theme)](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/studio/tab1_studio_dark.png)

## Start

```bash
# Docker: build once (runs the test suite, about half an hour; add --build-arg RUN_TESTS=0 to skip it), then run
docker build -t grn-sim-phpiorn:latest .
docker run -d --name iorn -p 8085:8080 -e HOST=0.0.0.0 -e PORT=8080 -v "$PWD/data:/app/data" grn-sim-phpiorn:latest   # then open http://localhost:8085

# or without Docker
pip install "git+https://github.com/jwildenhain/gene-network-sim-inference.git"
grn-sim web --port 8085
```

```python
from grn_sim import GeneNetwork, PerturbationSimulator, SimpleToGeneral, TopologyType, evaluate_inference

net = GeneNetwork.create(n=12, k_av=1.8, net_type=TopologyType.POWER_LAW, seed=1)
experiment = PerturbationSimulator(perturbation_factor=2.0, measurement_noise=0.01).run(net, seed=1)
result = SimpleToGeneral().fit(experiment.X, experiment.U)
print(evaluate_inference(experiment.true_matrix, result.adjacency_pred))
```

The walk-through is the wiki page **[How to use RegNetLab](https://github.com/jwildenhain/gene-network-sim-inference/wiki/How-to-use-RegNetLab)**; the six tabs are described in the [studio guide](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/docs/STUDIO_GUIDE.md).

## Simulation options

Every option, with its range and default: [Simulation options](https://github.com/jwildenhain/gene-network-sim-inference/wiki/Simulation-Options). In short:

- **Network**: **topology** `random` (Poisson), `power_law` (scale-free), `hierarchical` (scale-free with clustering), `modular` (narrow in-degree, heavy-tailed out-degree) and the studio's signalling cascade, feed-forward loops, lineage master regulators and overlapping regulons; 6 to 2000 genes; average connectivity `k_av`; activator / inhibitor ratio; a seed, so the same seed gives the same network and data.
- **Dynamics engine** (`kinetics_engine`): `hill_nonlinear` (Hill ODE, the thesis model, default); `cellbox_neural_ode` (`dx/dt = tanh(Wx + b + u) - alpha x`); `linear_jacobian` (closed-form linear system, the model that `A X = -U` assumes); `perturb_seq_counts` (Hill ODE, then Gamma-Poisson counts of single cells).
- **Dynamics category** (`dynamics_preset`): `responsive` (clear steady-state shifts, default), `flat` (perturbations too small to see: the hard case), `oscillating` (a negative-feedback ring with no steady state; refused for screens).
- **Perturbation**: `input` (the thesis device: the perturbation is added to the gene's concentration as its regulators see it), `knockdown` (CRISPRi: production scaled by `1 - efficiency`), `knockout` (production set to zero); perturbation size and measurement noise; biological variability.
- **Single-cell Perturb-seq screens** (`grn-sim perturbseq`, tab 4): four stages: conditions (single, double and partial-screen designs), cells (linear-noise approximation `lna` or chemical-Langevin `sde`, guide efficiency, escapers), measurement (library depth, overdispersion, batches, ambient RNA, doublets, guide calling) and a realism report against published screen statistics. Calibration presets `thesis` and `replogle_like`; double perturbations with an epistasis score; **partial screens** in which only some genes are perturbed.
- **Statistical data generators** (tab 4): linear structural equation model, non-linear additive-noise causal model, negative-binomial count model with a Gaussian copula, probabilistic Boolean network, and the mechanistic generator above, each at low / medium / high noise **on the same graph**, so a change in an algorithm's score can be traced to the data.
- **Cross-context and held-out prediction** (tab 4): source and target contexts with a chosen fraction of rewired edges; held-out perturbations; transfer predictors; the six leaderboard metrics of the Virtual Cell Challenge 2026.
- **Scoring**: a nine-state edge classification (true activator / inhibitor, missed, false positive, wrong sign), eight rates, AUPR read as a multiple of the share of true edges, and direct against total truth. `By-Chance` (a random network) and `Gene-level features` (hubness only) are algorithms like the others, so every run can show the bar to beat.
- **Real data**: the 9-gene *E. coli* SOS pathway (Gardner 2003), Norman 2019 CRISPRa (16 transcription factors), a DREAM4 network, the Replogle 2022 p53 circuit; see [Real-World Benchmarks](https://github.com/jwildenhain/gene-network-sim-inference/wiki/Real-World-Benchmarks).

## Algorithms

25 algorithms are registered, all with the same interface `fit(X, U)` (X: genes × perturbations, U: the perturbed gene's own response). Each name below links to a wiki page with the idea, the output orientation, what was measured and where it fails; the overview is [Algorithms](https://github.com/jwildenhain/gene-network-sim-inference/wiki/Algorithms).
*Core* = the thesis methods, *baseline* = a control that must be beaten, *native* = accepts a partial screen as it is (the others go through an adapter).

**Regression on perturbation data**

- [S2G](https://github.com/jwildenhain/gene-network-sim-inference/wiki/Algorithm-s2g) (core): forward stepwise regression with a description-length penalty.
- [G2S](https://github.com/jwildenhain/gene-network-sim-inference/wiki/Algorithm-g2s) (core): backward elimination until AIC stops improving.
- [Voting ensemble](https://github.com/jwildenhain/gene-network-sim-inference/wiki/Algorithm-vote) (core): an edge is kept when S2G, G2S (and NIR on Hill data) agree on presence and sign.
- [Score vote](https://github.com/jwildenhain/gene-network-sim-inference/wiki/Algorithm-score_vote): the same methods combined by a signed evidence score.
- [NIR](https://github.com/jwildenhain/gene-network-sim-inference/wiki/Algorithm-nir) (core, native): exactly K regulators per gene by a greedy search (Gardner et al. 2003).
- [FAST](https://github.com/jwildenhain/gene-network-sim-inference/wiki/Algorithm-fast) (core): truncated-SVD inversion of the response matrix, top K per row.
- [RidgeCV](https://github.com/jwildenhain/gene-network-sim-inference/wiki/Algorithm-ridge_cv) (baseline): ridge regression with a cross-validated penalty.
- [By-Chance](https://github.com/jwildenhain/gene-network-sim-inference/wiki/Algorithm-by_chance) (null, native): a random network with the given connectivity; every other method must beat it.

**Response-matrix and transfer methods**

- [inspre](https://github.com/jwildenhain/gene-network-sim-inference/wiki/Algorithm-inspre) (native): sparse inversion of the matrix of total effects; handles feedback loops.
- [LLC](https://github.com/jwildenhain/gene-network-sim-inference/wiki/Algorithm-llc_mean) (native): per-target regression of one gene's response on the others' over the experiments that did not perturb it.
- [Mean difference](https://github.com/jwildenhain/gene-network-sim-inference/wiki/Algorithm-mean_difference) (baseline, native): scores a → j by the size of j's response when a is perturbed.
- [Network deconvolution](https://github.com/jwildenhain/gene-network-sim-inference/wiki/Algorithm-netdeconv): removes transitive indirect effects, `G_dir = G_obs (I + G_obs)^-1`.
- [DMD-GRN](https://github.com/jwildenhain/gene-network-sim-inference/wiki/Algorithm-dmdgrn) (native): controlled dynamic mode decomposition with a truncated SVD.
- [AtlasShift](https://github.com/jwildenhain/gene-network-sim-inference/wiki/Algorithm-atlasshift) (native): predicts a perturbation from the same perturbation in other cell contexts; a port of a Virtual Cell Challenge 2026 entry.

**Co-expression and statistical baselines**

- [Pearson](https://github.com/jwildenhain/gene-network-sim-inference/wiki/Algorithm-pearson) (baseline, native): absolute correlation across conditions.
- [GENIE3](https://github.com/jwildenhain/gene-network-sim-inference/wiki/Algorithm-genie3) (native): random-forest importance of every gene as a regulator of every other.
- [GRNBoost-lite](https://github.com/jwildenhain/gene-network-sim-inference/wiki/Algorithm-grnboost) (baseline, native): gradient-boosted trees per target (the GRNBoost2 recipe, with scikit-learn).
- [ARACNE](https://github.com/jwildenhain/gene-network-sim-inference/wiki/Algorithm-arachne) (native): mutual information with the data-processing inequality.
- [Gene-level features](https://github.com/jwildenhain/gene-network-sim-inference/wiki/Algorithm-gene_features) (baseline, native): hubness only, ignoring the specific pair.

**Causal and DAG methods**

- [CausalGRN](https://github.com/jwildenhain/gene-network-sim-inference/wiki/Algorithm-causalgrn) (native): partial-correlation skeleton, edges directed by the interventions.
- [NOTEARS](https://github.com/jwildenhain/gene-network-sim-inference/wiki/Algorithm-notears) (native): continuous optimisation of a directed acyclic graph (Zheng et al. 2018).

**Neural and latent-space methods**

- [CellBox](https://github.com/jwildenhain/gene-network-sim-inference/wiki/Algorithm-cellbox) (native): a neural ODE fitted to the steady states with an L1 penalty.
- [DeepRIG](https://github.com/jwildenhain/gene-network-sim-inference/wiki/Algorithm-deeprig) (native): a graph autoencoder on a co-expression prior graph.
- [SFINN-style scoring](https://github.com/jwildenhain/gene-network-sim-inference/wiki/Algorithm-sfinn) (native): perturbation sensitivity weighted by a shared-factor association.
- [CPA-Lite](https://github.com/jwildenhain/gene-network-sim-inference/wiki/Algorithm-cpa_lite) (native): a small autoencoder whose latent space adds perturbation vectors; influence read from its Jacobian.

**Experimental** (cell-level, not in the registry): [bicycle-lite](https://github.com/jwildenhain/gene-network-sim-inference/wiki/Algorithm-bicycle_lite), [DOTEARS-lite](https://github.com/jwildenhain/gene-network-sim-inference/wiki/Algorithm-dotears_lite), [DCD-FG-lite](https://github.com/jwildenhain/gene-network-sim-inference/wiki/Algorithm-dcdfg_lite) and a [rank consensus](https://github.com/jwildenhain/gene-network-sim-inference/wiki/Algorithm-interventional_consensus) of the interventional-aware methods.

## What has been found

The evidence is in two documents: the **[white paper](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/docs/papers/WHITE_PAPER.md)** (for deciding which method or experiment to use) and the **[manuscript](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/docs/papers/MANUSCRIPT.md)** (introduction, methods, results, discussion; every number tied to a file of this repository). In short:

- On simulated screens every evaluated algorithm beats a random ranking and a hubness-only control, but none is best across conditions; the best depends on the data generator, the noise, the number of cells and the number of perturbed genes.
- The experimental design moves every method: 20 to 100 cells per perturbation roughly doubles AUPR; a knockdown efficiency of 0.5 instead of 0.92 roughly halves it.
- On measured data the same algorithms are only a little above chance (best 1.2 times the random level on *E. coli* SOS, 2.5 times on 16 human transcription factors); on predicted knockdowns of four signalling sets (CellGemma) the median algorithm is at about chance. Why the gap to simulation is so large is not known.
- Scoring against a known truth exposed nine errors in how methods had been applied or scored, all fixed and recorded in the manuscript.

## Documentation

| | |
|---|---|
| [Wiki](https://github.com/jwildenhain/gene-network-sim-inference/wiki) | the home of the long documentation: how to use RegNetLab, algorithms, simulation options, visual tour, simulator model, benchmarks, Perturb-seq screens, Virtual Cell Challenge benchmark, installation, Python API and command line |
| [White paper](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/docs/papers/WHITE_PAPER.md), [manuscript](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/docs/papers/MANUSCRIPT.md) | the findings, for decision makers and in the structure of a paper |
| [Studio guide](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/docs/STUDIO_GUIDE.md) | the six tabs and a five-minute first run |
| [docs/](https://github.com/jwildenhain/gene-network-sim-inference/tree/main/docs) | the reference documents the wiki is built from, result tables (`docs/results/`), the container qualification (`docs/qualification/`), the to-do list |
| [SPECIFICATION.md](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/SPECIFICATION.md), [CHANGELOG.md](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/CHANGELOG.md) | the specification and the release notes |

The wiki sources are kept in `wiki/` of this repository, and the algorithm pages are generated from `src/grn_sim/inference/descriptions.py` (`python scripts/generate_algorithm_docs.py`; a test fails when they drift).

## Development

```bash
pip install -e ".[dev]"
ruff check . && pytest            # the browser tests need Playwright: pytest -m live_server, with GRN_SIM_URL set
```

Continuous integration runs ruff, mypy and pytest on Python 3.9 to 3.12, a browser job and a wheel build with a clean-install check. Details: [Testing and verification](https://github.com/jwildenhain/gene-network-sim-inference/wiki/Testing-and-Verification), [Repository structure](https://github.com/jwildenhain/gene-network-sim-inference/wiki/Repository-Structure).

## Citation

The method descends from `phpIoRN` of the Bachelor of Honours thesis of J. Wildenhain, *In Silico Modelling of Gene Networks and Reverse Engineering of Transcriptional Networks* (2004/2005). If you use the software or its methodology, please cite:

```bibtex
@article{WildenhainCrampin2006,
  author    = {Wildenhain, Jan and Crampin, Edmund J.},
  title     = {Reconstructing gene regulatory networks: from random to scale-free connectivity},
  journal   = {IEE Proceedings - Systems Biology},
  volume    = {153},
  number    = {4},
  pages     = {247--256},
  year      = {2006},
  publisher = {IET},
  doi       = {10.1049/ip-syb:20050073},
  url       = {https://doi.org/10.1049/ip-syb:20050073}
}
```

## Licence

MIT, see [LICENSE](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/LICENSE).
