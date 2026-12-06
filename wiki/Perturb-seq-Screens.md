# Single-cell Perturb-seq screens and partial screens

> Moved from the project README on 2026-12-06. The text is as it was, except that links now point at the repository on GitHub.

### 4b. Partial Perturb-seq screens

A genome-scale screen perturbs a few hundred genes and measures thousands. `run_screen(net, n_perturbed=30)` (CLI
`--perturbed 30`, studio *Perturbed genes*) perturbs 30 genes chosen among those whose knockdown moves other genes in the simulated
network (or at random) and measures all of them; the screen has its own statistics categories (identifiability, coverage, blocks)
and is scored per block (perturbed → perturbed, perturbed → unperturbed). Details: [`docs/PERTURBSEQ.md`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/docs/PERTURBSEQ.md).

Every simulation option (Studio, Virtual Cell Challenge, Perturb-seq) is listed in [`docs/SIMULATION_OPTIONS.md`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/docs/SIMULATION_OPTIONS.md); an illustrated slide deck on the tool, the simulators and each algorithm is in [`docs/slides/index.html`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/docs/slides/index.html) (open it in a browser).

### 5. Single-Cell Perturb-seq Generation & Arc Institute Virtual Cell Challenge (VCC 2026)

#### 4.1 Single-Cell Perturb-seq Generation Mode Using the phpIoRN ODE Simulator
In addition to bulk steady-state ratios, `phpIoRN 2.0` provides an integrated **Single-Cell Perturb-seq Simulation Mode** (`src/grn_sim/simulator/perturb_seq.py`). Rather than generating generic synthetic count distributions, this module bridges the **exact dynamical steady states computed by the non-linear Hill ODE solver** into discrete single-cell UMI counts matching 10x Genomics Chromium Perturb-seq and Arc Institute VCC 2026 specifications (400 single cells per condition).

```text
[ GeneNetwork (Random / Scale-Free / Hierarchical) ]
                         │
                         ▼
[ Non-Linear Hill ODE Integration (ODESolver) ]
   ├── Unperturbed Baseline: x^ss  (efnorm <= 1e-4 convergence)
   └── Sequential Perturbations: x^{p, j} (for each gene j in 1..N)
                         │
                         ▼
[ Mean Expression Matrix M = [x^ss, x^{p,1}, ..., x^{p,N}] in R^{N x (N+1)} ]
                         │
                         ▼
[ Single-Cell Count Simulator (simulate_perturb_seq_counts) ]
   ├── 400 single cells per condition (1 control + N perturbation targets)
   ├── Sequencing Depth: s_c ~ LogNormal(μ_depth, σ_depth)  [default 20,000 UMIs]
   ├── Biological Gamma Overdispersion: λ_c ~ Gamma(α, p / α),  α = 1 / φ
   └── Discrete Integer UMI Counts: Y_c ~ Poisson(λ_c * s_c)
                         │
                         ▼
[ Standard Production AnnData (.h5ad) Object ]
   ├── X: Raw integer UMI counts (CSR sparse matrix, [400*(N+1) x N])
   ├── layers['cpm']: Library-size normalized Counts Per Million
   ├── obs: Single-cell metadata (cell_barcode, perturbation, condition, library_size)
   ├── var: Gene metadata (gene_name, is_perturbed_target, mean_control_cpm)
   └── uns: Ground-truth Jacobian A, perturbation matrix U, simulation parameters
```

##### Python API Example:
```python
import numpy as np
from grn_sim.core.network import GeneNetwork
from grn_sim.simulator.experiment import PerturbationSimulator
from grn_sim.simulator.perturb_seq import create_perturb_seq_anndata, export_perturb_seq_h5ad

# 1. Simulate non-linear Hill ODE network perturbation dynamics
net = GeneNetwork.generate_scale_free(num_genes=10, k_average=2.0)
sim = PerturbationSimulator(perturbation_factor=2.0)
exp = sim.run(net)  # Solves ODEs to baseline x^ss and perturbed steady states x^{p, j}

# 2. Bridge ODE steady states into single-cell Perturb-seq AnnData (400 cells/condition)
mean_expr = np.column_stack([exp.reference_steady_state, exp.perturbed_states])
adata = create_perturb_seq_anndata(
    gene_names=net.gene_names,
    mean_expression_matrix=mean_expr,
    ground_truth_network=exp.true_matrix,
    perturbation_matrix=exp.U,
    cells_per_condition=400,
    mean_library_depth=20000,
    seed=42,
)

# 3. Export to standard .h5ad for Scanpy, scvi-tools, or GEARS
export_perturb_seq_h5ad(adata, "perturb_seq_simulation.h5ad")
print(adata)
# AnnData object with n_obs × n_vars = 4400 × 10
#   obs: 'cell_barcode', 'perturbation', 'condition', 'is_control', 'total_counts', 'detected_genes'
#   var: 'gene_name', 'is_perturbed_target', 'mean_control_cpm'
#   uns: 'ground_truth_network', 'perturbation_matrix', 'cells_per_condition'
#   layers: 'raw_counts', 'cpm'
```

##### Accessing via Web Studio & REST API:
- **Web UI (Tab 1 & Tab 5)**: Click **"Download .h5ad"** in the Studio header or **"Export Perturb-seq .h5ad"** in Tab 5.
- **Archive (Tab 4)**: Click **".h5ad"** on any past simulation run in the SQLite archive.
- **REST API**:
  ```bash
  curl -OJ "http://localhost:8085/api/export/perturb_seq_h5ad?run_id=iorn-811648&cells_per_condition=400"
  curl -OJ "http://localhost:8085/api/download?format=h5ad"
  ```
