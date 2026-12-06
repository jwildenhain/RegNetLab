# RegNetLab studio guide: the six tabs and how to use them

The studio is the web page of RegNetLab (earlier called IoRN and GRN-Sim; the modern phpIoRN of Wildenhain & Crampin, 2006; the code, the command line and the Docker image still say `grn-sim`; only the title and the header badge of the page were renamed). It does three things: **simulates** a gene regulatory network
and a perturbation experiment on it, **reverse-engineers** the network back from the perturbation data with 25 algorithms, and **scores** each
algorithm against the true network (or against measured data when the data are real). A captioned video of the walk-through below is recorded with
`scripts/record_studio_tour.py` (see the end of this page).

## Start it

```bash
docker run -d --name grn-sim-phpiorn -p 8085:8080 -e HOST=0.0.0.0 -e PORT=8080 -v "$PWD/data:/app/data" grn-sim-phpiorn:latest
```

then open <http://localhost:8085>. Without Docker: `pip install .` and `grn-sim web --port 8085`. Everything the studio writes (the SQLite archive of runs,
exports, downloads) goes to the folder mounted on `/app/data` (`$GRN_SIM_HOME`), so networks and results survive a restart. On a new, empty data folder
the studio first builds seven small start-up example networks in the background: a simulate request can answer *409 busy* until they are done
(one to two minutes on a laptop-class CPU); the Job Queue tab shows them.

## The six tabs

### 1. Simulation & Inference Studio
The main workspace, laid out as a six-step wizard (the pills at the top, `Prev` / `Next`, and `Step Focus` to dim the other panels).

| step | what it is | what to do |
|---|---|---|
| 1 Mode & Source | *In Silico ODE Network Generation*, or a real data set: E. coli SOS (Gardner 2003), Norman 2019 CRISPRa (16 TFs, K562), DREAM4 gold standard (10 genes), Replogle 2022 p53 circuit (12 genes), Norman 2019 Perturb-seq (in silico) | pick *In Silico* to design your own network; the real-data modes lock the gene count |
| 2 Topology & Noise | **topology** (scale-free, random, hierarchical, modular, signalling cascade, feed-forward loops, lineage master regulators, overlapping regulons), **dynamics engine** (non-linear Hill ODE, CellBox neural ODE, linear dynamical system, single-cell Perturb-seq counts), **dynamics category** (responsive, flat, oscillating), network size (6 to 2000 genes), average connectivity `k_av`, activator / inhibitor ratio, measurement noise, biological variability, random seed | the same seed always gives the same network and data. Start with 50 genes, modular, Hill ODE, noise 0.05 |
| 3 Network & ODE Kinetics | the generated ground-truth network (green arrow activates, red tee inhibits) as a force canvas, hierarchical or spring graph | click a gene or an edge to open the kinetic inspector (steady state, basal rate, breakdown, Hill parameters) |
| 4 Perturbation Time-Courses | every gene is knocked down in turn: time-courses of all genes and the steady-state response matrix **X** (rows: perturbation, columns: gene), as lines or bars | this matrix is all a reverse-engineering algorithm gets to see |
| 5 Reverse-Engineering | the 25 algorithms with a checklist (`All`, `Clear`, `Thesis Core`) and the AIC cost curve of the stepwise methods | tick the algorithms to run |
| 6 9-State Graph & Confusion Matrix | the inferred network drawn against the truth, the 8-metric ribbon and the 4x4 misclassification matrix | pick an algorithm; compare it with the others |

Buttons: **Simulate & Re-Engineer Network** (steps 1 to 6), **Step 3-4: Simulate Only**, **Step 5-6: Resolve Only** (run the checked algorithms on the open
network), **Queue: Generate + Infer** and **Queue: Generate only** (run in the background, tab 6; the count box queues several networks). **Download**
.msmt (the measurement matrix), .pert (the perturbation list), .dot and .svg (the graph) and .h5ad (a single-cell Perturb-seq screen of the network).

**Reading step 6.** Each inferred edge gets one of eight classes against the truth (the ninth is "no edge"): `+1` / `-1` true-positive activator / inhibitor,
`+2` / `-2` missed (false negative), `+3` / `-3` false positive, `+4` / `-4` right edge with the wrong sign. The ribbon gives power (recall), specificity,
PPV, signed PPV, FDR, false-positive rate, false-negative rate and total errors; the metrics table also has precision, recall, F1 and **AUPR**.
AUPR of 1 is perfect; a random ranking scores about the share of true edges (3 to 10 % for these networks), so read AUPR as a multiple of that.
The `By-Chance Null` row is the reference every other algorithm should beat.

### 2. Real-World Benchmarks
Published perturbation data sets with known interactions: the 9-gene *E. coli* SOS DNA-repair pathway (41 true edges), Norman 2019 (real CRISPRa, 16 TFs),
DREAM4 and the Replogle 2022 p53 circuit. **Load Wrangled (Direct Inference)** runs the algorithms on the measured matrix as it is; **Fit ODE Parameters &
Simulate** first fits Hill parameters to the data and simulates from them. **Download Raw Data** gives the original matrices. The leaderboard lists, per
algorithm, how many of the known interactions it recovers; *Inspect Algorithm* shows its network on the data.

### 3. Previous Simulations Archive
Every network and its algorithm results are stored in the SQLite archive. Choose a curated view (best 15 per dynamics category or topology, the overall
top 15) or *All runs, newest first*; search by run id; click a row to reload its network, perturbation matrix and per-algorithm scores into the inspector below
(layered, force, spring and grid views, time-courses and matrix). `+ Simulate Responsive / Flat / Oscillating` add a run of that category. *Show
Algorithmic Comparison* ranks the algorithms over the runs shown.

### 4. Virtual Cell Challenge
The same kind of graph, but the data are generated from **statistical** models instead of ODEs: a linear structural equation model, a non-linear
additive-noise causal model, a negative-binomial count model with a Gaussian copula, and a probabilistic Boolean network, each turned into a pooled single-cell
CRISPR screen (guide doses, escapers, doublets, ambient RNA, guide calling). The mechanistic generator of tab 1 is kept as one more generator, so every algorithm
is compared on both kinds of data on identical graphs. **Simulate a new screen**: choose the generator (or *all five on the same graph*), noise (low, medium,
high), the graph (a preset pathway or the network open in tab 1), 12 to 200 genes, perturbation (CRISPRi, knockout, activation, double KOs), which genes are
perturbed and the number of cells, then **Simulate once** (a 30-gene linear-SEM screen takes about half a minute; *all five on the same graph* 1 to 4 minutes). The table compares algorithms by direct-edge AUPR with lift over chance, wins against random and a
verdict. The lower panels score cross-context transfer (seen and unseen perturbations) and re-simulate the current network as a Perturb-seq screen (**Export
.h5ad**, cell-noise model LNA or SDE, realism report). Networks that oscillate have no steady state and are refused for screens.

### 5. Overall Statistics
A systematic sweep over network size, topology, regulator density and noise (69 networks, hundreds of algorithm evaluations) with a leaderboard of all
algorithms (F1, power, specificity, precision), and the **Historical Figures Gallery** with the figures of the thesis and the 2006 paper.
*Re-Fetch Stats* reloads the table.

### 6. Job Queue
Long work runs here, one job at a time, while you keep working: network generation and algorithm runs queued from tab 1, or *Queue inference* on any
archived network. Each job shows progress and a log; queued jobs can be cancelled; the last ten finished jobs stay as links to their runs. While a job holds
the engine a direct simulate request is refused with *409 busy*; queue it instead.

## A five-minute first run

1. Tab 1, step 1: *In Silico ODE Network Generation*. Step 2: topology *Modular*, engine *Non-linear Hill ODE*, network size 50, noise 0.05, seed 7.
2. **Step 3-4: Simulate Only** (a few seconds). Look at steps 3 and 4: the network and what the experiment sees.
3. Step 5: *All (25)* (or `Thesis Core`), then **Step 5-6: Resolve Only**.
4. Step 6: pick `inspre`, `CellBox` or `S2G`; read the 9-state graph and the metrics ribbon; compare AUPR with `By-Chance Null`.
5. Tab 3 shows the run in the archive; tab 4, **Simulate once** with *all five on the same graph* compares algorithms on statistical data of the same graph.

## What to expect (50 genes, noise 0.05)

In the qualification sweep (50 genes, noise 0.05; 4 simulators x 8 topologies and 8 further dynamics / calibration settings, 40 runs, all 25 algorithms each) the best algorithm scored an
AUPR of 0.04 to 0.85 (median over the 8 topologies: 0.58 Hill ODE, 0.57 Perturb-seq counts, 0.54 linear system, 0.23 CellBox neural ODE) against 0.03 to 0.15 for a random ranking
(the share of true edges; it is high for the lineage and regulon topologies). Eight different algorithms won at least one run, so there is no best algorithm. The *flat* dynamics
category barely moves the genes by design and is the hard case (best AUPR 0.04 against 0.03). On a 50-gene network all 25 algorithms take 14 to 120 s (median about 30 s) and the whole studio
needs about 1.8 GB of memory. On measured data (tab 2, the CellGemma pathway analyses in `docs/results/cellgemma_pathways.md`) the same algorithms are only a little above chance.
`docs/qualification/` lists the measured values per run.

## The video

`python scripts/record_studio_tour.py --url http://localhost:8085 --out-dir docs/tour` records the tour above (all six tabs, a 50-gene run with all algorithms)
with captions and writes an .mp4 (needs Playwright with Chromium and ffmpeg). Run it against a scratch studio: it adds runs to the archive. The file is not
tracked in git (see `.gitignore`); attach it to a release instead.
