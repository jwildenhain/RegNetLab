# Testing network-inference methods before trusting them: a white paper on RegNetLab: simulate, infer, score

> **Status: draft** of 2026-12-06, for readers who decide which method or experiment to use, not for those who implement it. The technical version, with every number tied to a file of this repository, is [`MANUSCRIPT.md`](MANUSCRIPT.md); the numbers below are the same numbers.
> Nothing here was re-measured for this document. Not peer reviewed.

## Executive summary

Many methods claim to recover which gene switches which other gene from perturbation experiments. They are mostly compared on a handful of published data sets in which the true network is only partly known, so a good or poor score is hard to interpret.

RegNetLab (formerly IoRN, *Inference of Regulatory Networks*; the software is still called `grn-sim` in code) inverts the problem. It **simulates** a network whose edges are known, runs a perturbation experiment on it, hands only the resulting measurements to **25 reverse-engineering algorithms**, and **scores** each against the network that produced the data.
The same algorithms are then run, unchanged, on measured data and on the predicted knockdowns of a single-cell foundation model.

Four findings matter for a decision:

1. **On simulated data the methods work, and none of them is best.** In 1,000 simulated screens all 20 evaluated algorithms beat a random ranking and a control that only knows which genes are highly connected; the best are tied (CellBox 0.341, SFINN 0.340, against 0.026 for random). Eight different algorithms won at least one of 40 runs of a qualification sweep.
2. **The experiment decides at least as much as the method.** Going from 20 to 100 cells per perturbation roughly doubles every method's score; a knockdown that works at 50 % instead of 92 % roughly halves it; perturbing 30 of 500 genes leaves only about 12 % of the true edges identifiable.
3. **On measured data, the same methods are only a little above chance.** The best algorithm is 1.2 times the random level on the 9-gene *E. coli* SOS data and 2.5 times on 16 human transcription factors (Norman 2019); on predicted knockdowns of four signalling sets the median algorithm is at 0.95 to 1.06 times chance.
4. **Scoring against a known truth found nine mistakes in how methods had been applied or scored**, some of which changed a score by an order of magnitude. A comparison on measured data alone would not have shown them.

## 1. The problem

A regulatory network is a list of "gene A raises (or lowers) gene B". Perturbation experiments, in which one gene is switched down or up at a time and all genes are measured, are the standard way to learn it, and dozens of algorithms turn the measurements into a network. Three questions are usually left open:

- *Was the method wrong, or was the data too poor, or the reference incomplete?* Without a known truth these cannot be separated.
- *Does the score hold when the network is larger, the noise higher, the experiment smaller, the kinetics different?*
- *Is a high score a property of the method or of the way it was scored?* (Total effects or direct edges? Edge present, or edge present with the right sign?)

## 2. The approach

| step | what RegNetLab does |
|---|---|
| Build | a network with a stated topology (random, scale-free, hierarchical, modular, signalling motifs), activators and inhibitors, and Hill, neural-ODE, linear or single-cell count dynamics; 6 to 2000 genes |
| Perturb | every gene in turn (time courses, steady state), or a pooled single-cell CRISPR screen with realistic cell noise, knockdown efficiency, guide dose, doublets and ambient RNA; also screens in which only a fraction of the genes is perturbed |
| Infer | 25 algorithms through one interface; six families: regression on perturbation data, response-matrix and transfer methods, co-expression baselines, causal and DAG methods, neural and latent-space methods, and a random null |
| Score | AUPR (area under the precision-recall curve) read as a multiple of the share of true edges, a nine-state edge classification (right, missed, false positive, wrong sign), and prediction of held-out perturbations |
| Compare | data from four statistical generators and from the mechanistic ODE on **the same graph**, so that an algorithm's score can be traced to the data it was given |

Everything is reproducible: the same seed gives the same network and data. It runs as a web studio (six tabs), a Python library and a command line, and ships as a Docker image.

## 3. What was found

### 3.1 It reproduces the original

The Python implementation gives the same error counts as the MATLAB software of the 2004/2005 thesis on the *E. coli* SOS benchmark (46, 57, 46 and 41 errors for S2G, G2S, FAST and NIR) and the same confusion vectors bit for bit on a stored 60-gene run.

### 3.2 Mistakes become visible

Examples of what a known truth exposed: RidgeCV scored at the random level (AUPR 0.07) until its own-gene term was allowed (0.86 on noise-free linear data); inspre scored 0.005 on 500-gene Hill data until the normalisation was corrected (0.135); four algorithms were scored transposed by the partial-screen scripts (NOTEARS looked worse the more genes were perturbed; balanced AUPR at 500 genes 0.06 / 0.01 before, 0.28 / 0.36 after);
one method needed 105 minutes and 24 GB at 1,000 genes for a graph drawn three times (7.3 s and 1.7 GB after the fix).

### 3.3 Simulation: size, noise, data type and design

| setting | result |
|---|---|
| 100-gene calibrated screens, 40 cells per perturbation | inspre AUPR 0.77 with noise-free input, 0.24 when the effects are estimated from cells |
| number of cells | 20 to 100 cells: every method roughly doubles |
| knockdown efficiency | 0.92 to 0.5: every method roughly halves |
| partial screens, 500 genes, 30 perturbed | about 12 % of true edges have a perturbed regulator; inspre AUPR 0.53 on edges among perturbed genes and 0.22 on edges from perturbed to unperturbed genes |
| network size | best AUPR 0.22 at 500 genes, 0.17 to 0.18 at 1,000, at most about 0.10 at 2,000; one network per size |
| run time | at 2,000 genes the voting ensemble needed 7,712 s and G2S 4,248 s, Pearson 1 s |
| noise | from low to high noise, 19 of the 20 evaluated algorithms lose AUPR (CellBox 0.399 to 0.305) |
| data type | on mechanistic data CellBox leads (AUPR 0.500, 19.7 times chance); on statistical data SFINN (0.336, 13.0 times) |

### 3.4 Measured data and predicted knockdowns

| data | random level | best algorithm |
|---|---|---|
| *E. coli* SOS, 9 genes | 0.57 | 0.66 (NIR, GENIE3) |
| Norman 2019, 16 transcription factors | 0.11 | 0.27 (GENIE3) |
| four signalling sets, predicted knockdowns (CellGemma), 25 algorithms | median 0.95 to 1.06 times chance | 1.14 to 1.51 times chance |
| nine stress regulators, predicted knockdowns, targets only read (CellGemma) | median 1.02 to 1.04 times chance (chance 1.00) | 1.13 times chance (a random ranking: 1.11) |
| K562 essential-gene screen, same sets | median 1.0 to 1.5 times chance | 1.4 to 2.2 times chance |

The same algorithms score 5.3 to 13.6 times chance (median) on simulated networks of 100 to 250 genes. The CellGemma profiles are mostly a shared stress response: after removing it, the gene-specific agreement with the measured profiles is 0.04 to 0.08.

A second test asked whether the targets of nine stress-response regulators (ATF4, DDIT3, ATF3, ATF6, XBP1, TP53, NFE2L2, FOXO3, CEBPB) can be recovered from the predicted knockdown of the regulator itself, with the design and the decision rule written down before the 81 generations. They cannot: the median over the 22 algorithms is 1.04 times chance with the knowledge-graph prompt, 1.03 with the bare gene symbol and 1.02 with shuffled partner genes, so the prompt adds nothing. The same graph simulated as a partial screen is recovered at a median of 3.1 times chance, so the failure lies in the predictions. The model rarely lowered the regulator it was told to knock down (1 of 27 generations), and many generations hit the length limit, so the test shows that three averaged cells recover nothing, not that the model knows nothing about these regulators (`docs/results/cellgemma_stress_regulons.md`).

### 3.5 Predicting what was not measured

A network inferred from perturbation data does not predict a perturbation that was held out: the linear predictor returns exactly zero for the held-out gene, and with the structure inferred by G2S, NIR or the voting ensemble the held-out response is within about 0.03 correlation of a mean-profile null.
The plain average of three source cell contexts reaches a held-out correlation of about 0.49 (activation) or 0.90 (knockdown, all genes), and none of three calibrated predictors beat it. If the aim is prediction, score prediction, not edges.

## 4. What this means for a decision

| question | what the evidence supports |
|---|---|
| Which algorithm should I run? | A few from different families; there is no best. RidgeCV, S2G, inspre, CellBox and SFINN appear near the top in the simulated results above; on measured data none is clearly ahead. |
| How many cells and which knockdown efficiency? | Spend here first: both move every method more than switching between the top algorithms. |
| Can I perturb only some genes? | Only edges with a perturbed regulator can be identified from interventions; at 30 of 500 genes that is about 12 % of the true edges. Filling in the missing perturbations from other contexts lets methods score edges whose regulator was never perturbed, but hurts when the target network differs from the sources (30 % rewired: inspre 0.22 to 0.09). |
| Is a score of 1.3 times chance meaningful? | Not by itself. Report every score as a multiple of a random ranking and of a hubness-only control, and say whether the truth is direct or total. |
| Can I trust a pathway network inferred from predicted knockdowns? | Not on current evidence: the median algorithm is at about chance, and choosing other genes within a set did not improve it beyond random subsets. |

## 5. Quality assurance

Continuous integration runs the linter, the type checker and the test suite on Python 3.9 to 3.12, a browser-test job and a wheel build with a clean-install check. The test suite shipped in the container image gave 1,202 passed, 19 skipped, 0 failed.
A 24-check installation, operation and performance qualification of the container image `1.0.5-33403b5p1` (2026-12-06) passed 24 of 24 checks, and the later image `1.0.5-34cc82c`, which carries the studio fixes of the UI review, passed the same 24 of 24 (3,749 s): 40 networks of 50 genes from every simulator and topology with all 25 algorithms each, 19 malformed requests refused, exports, the job queue, determinism, a 24-job soak and a restart. It is a software check of one image on one machine, not a validated-system qualification.

## 6. Limits

- Most numbers are simulator results; the generators are assumptions (a linear model favours linear methods, a Hill model favours methods that fit a saturating form).
- Kinetics of the curated CAR T and GPNMB networks are generic, not fitted. They show how algorithms cope with the topology, not what the cells do.
- Samples are small: one network per size in the scale benchmark, 471 archived networks of at most 16 genes with F1 standard deviations (0.15 to 0.28) larger than most differences between neighbouring algorithms.
- Two measured data sets with a partly known truth (9 genes; 16 transcription factors); three more "real-world" sets are generated by inverting a linear model of the truth and say nothing about real data.
- The CellGemma results are about predicted, not measured, knockdowns in one cell line, and its prompts partly name the interactions later scored. In the stress-regulator test the regulator's own knockdown was mostly missing from the predictions.
- Why measured performance is so much lower than simulated performance is **not known**. Simulating the pathways' own OmniPath topologies shows the graph is not the reason for two of the four sets (tRNA and DNA damage repair score 4 to 6 times chance in simulation and about 1 times on the measured and predicted data); the other two (NF-κB, JAK-STAT) have such dense graphs that even simulated data give about 1 times chance, so they cannot test anything. Whether the data or the reference edges are responsible is still not separated.

## 7. Where to go next

| need | go to |
|---|---|
| start the studio and run a first network | wiki page *How to use RegNetLab* (`wiki/How-to-use-RegNetLab.md`) and `docs/STUDIO_GUIDE.md` |
| every simulation option | `docs/SIMULATION_OPTIONS.md` (wiki: *Simulation-Options*) |
| what each algorithm does and where it fails | wiki page *Algorithms* and `docs/algorithms/` |
| the evidence in full | [`MANUSCRIPT.md`](MANUSCRIPT.md) and `docs/results/` |
| the code | <https://github.com/jwildenhain/gene-network-sim-inference> (MIT licence) |

## About the name

The software descends from `phpIoRN` (Wildenhain & Crampin, *IEE Proc Syst Biol* 2006; 153(4):247-256, doi:10.1049/ip-syb:20050092). It was called IoRN (*Inference of Regulatory Networks*) until 2026-12-06, when it was renamed RegNetLab. The Python package, the command line, the Docker image and the repository are not renamed yet and are still called `grn-sim` / `gene-network-sim-inference`.
