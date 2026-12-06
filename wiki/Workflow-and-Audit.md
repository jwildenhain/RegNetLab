# The six-step workflow, the interface audit and the graph views

> Moved from the project README on 2026-12-06. The text is as it was, except that links now point at the repository on GitHub, and algorithm counts of earlier releases are marked as such.

## 🔄 6-Step Reverse-Engineering Workflow Pipeline & Data Modes

The Simulation & Inference Studio (Tab 1) organizes the complete reverse-engineering investigation into a structured 6-step sequential pipeline based on the `phpIoRN` architecture (*Wildenhain 2004*; *Wildenhain & Crampin 2006*).

> 📄 **Full Technical & Mathematical Specification**: See [`docs/WORKFLOW_STEPS_PIPELINE.md`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/docs/WORKFLOW_STEPS_PIPELINE.md) for detailed equation derivations, algorithms, and 9-state classification matrix formulas.

```mermaid
flowchart LR
    S1["Step 1: Mode &amp; Source"] --> S2["Step 2: Topology &amp; Noise"]
    S2 --> S3["Step 3: Network &amp; ODE Kinetics"]
    S3 --> S4["Step 4: Perturbation Dynamics &amp; Matrix X"]
    S4 --> S5["Step 5: Reverse-Engineering"]
    S5 --> S6["Step 6: 9-State Graph &amp; Metrics"]
```

| Step | Phase Name | Primary Functionality | Corresponding Code / Algorithm |
| :---: | :--- | :--- | :--- |
| **1** | **Mode & Source** | Selects between synthetic ODE generation or real biological benchmark datasets (*E. coli* SOS, Norman 2019 CRISPRa). | [`sim-mode`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/src/grn_sim/web/static/index.html) / [`_execute_simulation`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/src/grn_sim/web/server.py) |
| **2** | **Topology & Noise** | Configures network graph architecture (Scale-Free, Random, Hierarchical), noise levels ($\sigma_m, \sigma_b$), and dynamics presets. | [`NetworkTopology`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/src/grn_sim/core/topology.py) (`netsim.m`) |
| **3** | **Network & ODE Kinetics** | Solves non-linear Hill ODEs to equilibrium and displays ground-truth or validated physical network structure. | [`GeneNetwork`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/src/grn_sim/core/network.py) (`create_network.m` / `draw_dot.m`) |
| **4** | **Perturbation Dynamics & Profiles** | Renders continuous dynamic trajectories $x_i(t)$ or discrete steady-state expression shift profiles ($\Delta X$) with an interactive segmented toggle (`📈 Line Plot` vs `📊 Bar Plot`), plus the full $N \times N$ ratio matrix $X$. | [`PerturbationSimulator`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/src/grn_sim/simulator/experiment.py) (`do_perturbation.m`) |
| **5** | **Reverse-Engineering** | Runs the algorithms ticked in step 5 (25 are registered: S2G, G2S, Voting, CellBox, NIR, ARACNE, CausalGRN, DMD-GRN, DeepRIG, SFINN, NOTEARS, inspre, LLC, etc.) and computes AIC profiles. | [`grn_sim.inference`](https://github.com/jwildenhain/gene-network-sim-inference/tree/main/src/grn_sim/inference) (`getvar.m` / `gen2spec.m`) |
| **6** | **9-State Graph & Metrics** | Compares inferred edges against ground truth using the 9-state classification matrix and $TMP\_STATMAT$ ribbon. | [`compute_new_stats_9state`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/src/grn_sim/visualization/graph_export.py) (`statsgraph_to_dot.m`) |

---

## 🔍 Comprehensive Application & Interface Audit

An exhaustive audit of the complete platform was conducted across all 5 user interface tabs of that release, its 18 inference engines (25 are registered now), 4 simulation dynamics engines, interactive Graphviz visualizations, and data export endpoints.

> 📄 **Complete Audit Report**: For full methodology, per-algorithm confusion matrices, and benchmark tables, read the [Comprehensive Audit Report](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/docs/COMPREHENSIVE_AUDIT_REPORT.md).

### Audit Summary: 100% Verified Functionality
- **Authentic Biological Datasets**: Verified that *E. coli* SOS (9 genes, 43 edges, Gardner et al. 2003), Norman et al. 2019 CRISPRa (16 master TFs), DREAM4, and Replogle 2022 p53 load real experimental matrices and compute causal Jacobians.
- **Interactive Node Dynamics**: Clicking any node in Graphviz SVG displays its real-time basal relaxation trajectory $x_i(t)$, multi-condition expression bar states, and upstream/downstream regulator navigation pills.
- **Universal Multi-Column Sorting**: All summary and benchmark tables sort ascending/descending across IDs, numbers, percentages, timestamps, and status badges.
- **Persistence & Export**: Validated SQLite simulation archive categorization (⚡ Responsive, ⚪ Flat, 〰 Oscillating) and streaming exports for `.msmt`, `.pert`, `.dot`, `.svg`, and `.h5ad` AnnData.
- **Automated Test Coverage**: 100% pass rate across the full Playwright browser audit ([`tests/test_playwright_full_audit.py`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/tests/test_playwright_full_audit.py)), step spotlight tests ([`tests/test_playwright_wizard_steps.py`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/tests/test_playwright_wizard_steps.py)), clickable node trajectories ([`tests/test_playwright_node_click_trajectories.py`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/tests/test_playwright_node_click_trajectories.py)), and table sorting tests ([`tests/test_playwright_table_sorting.py`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/tests/test_playwright_table_sorting.py)).

### Network graph views
Every network graph in the studio (Step 3 ground truth, Step 6 9-state graph, the Real-World Benchmarks known network and
9-state reconstruction, and the Previous Simulations archive) has the same **Choose your view** bar:
**Force Canvas**, **Hierarchical** and **Spring**; Step 3 also has **Graph file** (the Graphviz DOT text).
**Hierarchical** has a **Layout: Layered | Grid** switch: *Layered* puts regulators above their targets (Graphviz when
`dot` is installed, otherwise a built-in layered layout), *Grid* is a compact grid. The choice is shared by all graphs and
remembered in the browser. Runs archived by older versions get the Grid version (and arrow heads) when they are loaded.
