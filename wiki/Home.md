# RegNetLab: simulate, infer, score

RegNetLab is a simulator and a test bench for reverse-engineering gene regulatory networks. It **simulates** a network of genes with non-linear kinetics, **perturbs** its genes one at a time
(or in a pooled single-cell CRISPR screen), hands only the resulting expression changes to **25 inference algorithms**, and **scores** each algorithm against the network it was not shown.
It also runs the same algorithms on published perturbation data with known interactions. It is the modern successor of `phpIoRN` (Wildenhain & Crampin 2006, thesis 2004/2005).

> RegNetLab is the new name (2026-12-06) of what was called GRN-Sim, phpIoRN 2.0 and IoRN (*Inference of Regulatory Networks*). Code, Docker image and repository are still named `grn-sim` / `gene-network-sim-inference`; the rename steps are on [[Naming-and-Rename-Plan]].

## Start here

| I want to... | go to |
|---|---|
| **use the studio** (first run in five minutes, the six tabs, how to read the result) | [[How-to-use-RegNetLab]] |
| **install it** (Docker, pip, from a clone, optional components, troubleshooting) | [[Installation-and-Docker]] |
| **size a machine** (CPU, RAM, GPU, disk for three levels of use) | [[Hardware-Requirements]] |
| try it online or run the **limited edition** (30 genes, 2 cores, 2 GB) | [[RegNetLab-small]] |
| see **every simulation option** with range and default | [[Simulation-Options]] |
| see **what each algorithm does** | [[Algorithms]] (one page per algorithm) |
| understand **how the simulator works** | [[Simulator-Model]] |
| look at **screenshots** | [[Visual-Tour]] |

## What it is tested on

| page | content |
|---|---|
| [[Real-World-Benchmarks]] | E. coli SOS, Norman 2019, DREAM4 and Replogle 2022 p53: provenance, downloads, loading modes |
| [[Perturb-seq-Screens]] | single-cell screens with a ground truth, partial screens, realism targets |
| [[Virtual-Cell-Challenge-Benchmark]] | statistical generators, held-out and cross-context prediction, VCC 2026 scoring |
| [[Archive-and-Figures-Gallery]] | the SQLite archive of runs and the thesis figures |
| [[Background-and-Thesis-Validation]] | the original algorithms and the match to the thesis (Table 4.1, the 60-gene MATLAB run) |

## Results and papers

| document | what it is |
|---|---|
| [White paper](https://github.com/jwildenhain/RegNetLab/blob/main/docs/papers/WHITE_PAPER.md) | what RegNetLab is, what it does, what has been measured, and where it is limited, for a reader who decides whether to use it |
| [Manuscript](https://github.com/jwildenhain/RegNetLab/blob/main/docs/papers/MANUSCRIPT.md) | the same material as a paper: introduction, methods, results, discussion, with every number traced to a file in the repository |
| [Documentation index](Documentation-Index) | every result table, benchmark and analysis in `docs/`, with what it shows |

## For developers

[[Repository-Structure]] · [[Python-API-and-CLI]] · [[Testing-and-Verification]] · [[Workflow-and-Audit]] ·
[Architecture](https://github.com/jwildenhain/RegNetLab/blob/main/docs/ARCHITECTURE.md) ·
[Specification (equations)](https://github.com/jwildenhain/RegNetLab/blob/main/SPECIFICATION.md) ·
[Container qualification](https://github.com/jwildenhain/RegNetLab/blob/main/docs/qualification/README.md) ·
[Changelog](https://github.com/jwildenhain/RegNetLab/blob/main/CHANGELOG.md)

## Cite

Wildenhain J, Crampin EJ (2006). Reconstructing gene regulatory networks: from random to scale-free connectivity. *IEE Proceedings - Systems Biology* 153(4): 247-256.
[doi:10.1049/ip-syb:20050092](https://doi.org/10.1049/ip-syb:20050092)
