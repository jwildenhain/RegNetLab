# How to use RegNetLab

RegNetLab does three things. It **simulates** a gene regulatory network and a perturbation experiment on it, it **reverse-engineers** the network back from
the perturbation data with 25 algorithms, and it **scores** every algorithm against the true network (or, for measured data, against known interactions).
You use it through a web studio, through a Python library, or through a command line. This page is the walk-through; the details of each part are on the pages it links to.

> The software is still called `grn-sim` in code, in the Docker image (`grn-sim-phpiorn`) and in the repository name. RegNetLab is the new name of the studio (earlier: IoRN, GRN-Sim) and of the 2006 `phpIoRN` method it descends from.

## 1. Start it

**Docker (recommended).** One command; everything the studio writes stays in the folder you mount:

```bash
docker run -d --name iorn -p 8085:8080 -e HOST=0.0.0.0 -e PORT=8080 -v "$PWD/data:/app/data" grn-sim-phpiorn:latest
```

Then open <http://localhost:8085>. Build the image first with `docker build -t grn-sim-phpiorn:latest .` in a clone (the build runs the whole test suite, about half an hour; add `--build-arg RUN_TESTS=0` to skip it).

**Without Docker.**

```bash
pip install "git+https://github.com/jwildenhain/gene-network-sim-inference.git"
grn-sim web --port 8085
```

On a new, empty data folder the studio first builds seven small example networks in the background. A simulate request can answer *409 busy* until they are done
(one to two minutes on a laptop-class CPU); the Job Queue tab shows them. More options, optional components (Graphviz, PyTorch) and troubleshooting: [[Installation-and-Docker]].

## 2. The six tabs

| tab | what it is for |
|---|---|
| **1. Simulation & Inference Studio** | The main workspace: build a network, perturb it, reverse-engineer it, read the score. Six steps (below). |
| **2. Real-World Benchmarks** | Published perturbation data with known interactions (E. coli SOS, Norman 2019, DREAM4, Replogle 2022 p53), scored the same way. |
| **3. Previous Simulations Archive** | Every network and every algorithm's result, stored in a SQLite archive. Reload any run. |
| **4. Virtual Cell Challenge** | The same kind of graph, but the data come from *statistical* generators and a pooled single-cell CRISPR screen. Compares algorithms and cross-context transfer. |
| **5. Overall Statistics** | A systematic sweep over network size, topology, density and noise, a leaderboard of all algorithms and the thesis figures. |
| **6. Job Queue** | Long work (generate many networks, run all algorithms) runs here, one job at a time, while you keep working. |

### Tab 1 in six steps

| step | what you do |
|---|---|
| 1 Mode & Source | Pick *In Silico ODE Network Generation*, or a real data set. |
| 2 Topology & Noise | Topology, dynamics engine, dynamics category, network size (6 to 2000 genes), connectivity, activator share, noise, seed. The same seed always gives the same network and data. |
| 3 Network & ODE Kinetics | The ground-truth network (green arrow activates, red tee inhibits). Click a gene or an edge to open its kinetics. |
| 4 Perturbation Time-Courses | Every gene is perturbed in turn: time-courses and the steady-state response matrix **X**. This matrix is all an algorithm gets to see. |
| 5 Reverse-Engineering | Tick the algorithms (`All`, `Clear`, `Thesis Core`). |
| 6 9-State Graph & Confusion Matrix | The inferred network drawn against the truth, an 8-metric ribbon, a 4x4 misclassification matrix. |

Buttons: **Simulate & Re-Engineer Network** runs steps 1 to 6; **Step 3-4: Simulate Only** and **Step 5-6: Resolve Only** run the halves; **Queue: Generate + Infer** and
**Queue: Generate only** send the work to tab 6. Downloads: `.msmt` (the measurement matrix), `.pert` (the perturbation list), `.dot` and `.svg` (the graph) and `.h5ad` (a single-cell Perturb-seq screen of the network, as a zip).

Every network graph has the same view bar (force canvas, hierarchical, spring); see [[Workflow-and-Audit]].

## 3. A five-minute first run

1. Tab 1, step 1: *In Silico ODE Network Generation*. Step 2: topology *Modular*, engine *Non-linear Hill ODE*, network size 50, noise 0.05, seed 7.
2. **Step 3-4: Simulate Only** (a few seconds). Look at steps 3 and 4: the network, and what the experiment sees.
3. Step 5: *All (25)* (or `Thesis Core`), then **Step 5-6: Resolve Only** (about half a minute for 50 genes).
4. Step 6: pick `inspre`, `CellBox` or `S2G`; read the 9-state graph and the metrics ribbon; compare its AUPR with the `By-Chance Null` row.
5. Tab 3 now shows the run. In tab 4, **Simulate once** with *all five on the same graph* compares the algorithms on statistical data of the same graph.

## 4. Reading the result

Each inferred edge gets one of eight classes against the truth (the ninth is "no edge"): `+1` / `-1` true-positive activator / inhibitor, `+2` / `-2` missed,
`+3` / `-3` false positive, `+4` / `-4` right edge with the wrong sign. The ribbon gives power (recall), specificity, PPV, signed PPV, FDR, false-positive rate,
false-negative rate and total errors; the metrics table adds precision, recall, F1 and **AUPR**.

AUPR of 1 is perfect. A random ranking scores about the share of true edges (3 to 10 % for these networks), so **read AUPR as a multiple of that share**.
The `By-Chance Null` row is the reference every other algorithm should beat; on tab 4, grey cells are not clearly above a random ranking.

## 5. Which option for which question

| you want to... | use |
|---|---|
| test whether an algorithm can recover a known network | tab 1, `responsive`, `hill_nonlinear`, a modest noise |
| test robustness to measurement noise | raise the noise (try 0.01, 0.05, 0.10) |
| check an algorithm that assumes linearity | the `linear_jacobian` engine (A X = -U is exact there) |
| see what failure looks like | the `flat` or `oscillating` dynamics categories |
| compare methods on unseen perturbations or a rewired context | tab 4 |
| get CRISPRi-like single-cell data with a ground truth | the Perturb-seq panel, preset `replogle_like`, `knockdown` |
| study double perturbations (epistasis) | `pairs` in the Perturb-seq panel, or the epistasis view of tab 4 |
| run many networks without waiting | the job queue (tab 6) |

Every option, with its range and default, is in [[Simulation-Options]].

## 6. What to expect (50 genes, noise 0.05)

In the qualification sweep (4 simulators x 8 topologies and 8 further dynamics or calibration settings, 40 runs, all 25 algorithms each) the best algorithm scored an AUPR of
**0.04 to 0.85** (median over the 8 topologies: 0.58 Hill ODE, 0.57 Perturb-seq counts, 0.54 linear system, 0.23 CellBox neural ODE) against **0.03 to 0.15** for a random ranking.
Eight different algorithms won at least one run, so there is no best algorithm. The *flat* dynamics category barely moves the genes by design and is the hard case. On a 50-gene network
all 25 algorithms take 14 to 120 s (median about 30 s), and the studio needs about 1.8 GB of memory. On measured data the same algorithms are only a little above chance
(see [[Virtual-Cell-Challenge-Benchmark]] and the [CellGemma pathway findings](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/docs/results/CELLGEMMA_PATHWAYS_FINDINGS.md)).

## 7. From Python and from the command line

```python
from grn_sim import GeneNetwork, PerturbationSimulator, SimpleToGeneral, TopologyType, evaluate_inference

net = GeneNetwork.create(n=12, k_av=1.8, net_type=TopologyType.POWER_LAW, seed=1)
experiment = PerturbationSimulator(perturbation_factor=2.0, measurement_noise=0.01).run(net, seed=1)
result = SimpleToGeneral().fit(experiment.X, experiment.U)
print(evaluate_inference(experiment.true_matrix, result.adjacency_pred))
```

Every algorithm has the same interface, `fit(X, U)`; see [[Algorithms]] and [[Python-API-and-CLI]]. `grn-sim sos-benchmark` replicates the 9-gene E. coli SOS benchmark of the thesis;
`grn-sim perturbseq` writes a simulated single-cell screen; `grn-sim web` starts the studio.

## 8. Where things are written

Everything the studio writes (the SQLite archive, exports, downloads) goes to the folder mounted on `/app/data` (`$GRN_SIM_HOME`), so networks and results survive a restart.
Tests never touch your archive. Details: [[Installation-and-Docker]].

## 9. The video

A captioned video of this walk-through (all six tabs and a 50-gene run, about 3.5 minutes) is recorded with `scripts/record_studio_tour.py` (needs Playwright, Chromium and ffmpeg).
Run it against a scratch studio: it adds runs to the archive. The video file is not tracked in git; it is attached to releases.

## Next

- [[Simulation-Options]]: every knob.
- [[Algorithms]]: what each of the 25 algorithms does.
- [[Real-World-Benchmarks]], [[Perturb-seq-Screens]], [[Virtual-Cell-Challenge-Benchmark]]: the data the algorithms are tested on.
