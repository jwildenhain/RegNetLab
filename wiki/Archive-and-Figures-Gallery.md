# The simulation archive and the thesis figures gallery

> Moved from the project README on 2026-12-06. The text is as it was, except that links now point at the repository on GitHub.

### 4. Persistent SQLite Archive & Thesis Figures Gallery
* **Persistent SQLite Archive (`dumpdb.sql` / `database.py`)**:
  Stores every simulation run and per-algorithm evaluation into `data/rgn_db.sqlite` using the original `phpIoRN` relational schema (`nw` table for network parameters + `alg` table for per-algorithm metrics), plus full JSON state recovery for instant inspection in Tab 3 (`showpre.php`).
* **Step 4 Inspection Panel: Side-by-Side Dual Graphs & 3×3 Multi-Perturbation Bar Grid (Tab 3)**:
  Historical runs can be inspected in depth with a redesigned Step 4 view panel featuring:
  - **Side-by-Side Dual Graphs (Default View)**: Splits Step 4 into two concurrent graphs:
    - **Left Graph**: Continuous ODE time-course relaxation trajectories $x_i(t)$ with target condition selector.
    - **Right Graph**: Full $N \times N$ steady-state expression ratio matrix heatmap ($X$).
  - **3×3 Multi-Perturbation Shift Bar Grid (Toggle View)**: Toggling to **`[ 📊 3×3 Shift Bar Grid ]`** renders 9 perturbation responses simultaneously in a 3×3 matrix of subplots, displaying relative expression shifts ($\Delta X$) across genes for each condition with pagination controls for $N > 9$.
  - **View Focus Modes**: Dedicated focus toggles **`[ 📈 Time-Course Focus ]`** and **`[ ▦ Matrix Focus ]`** maximize individual visualizers to full panel width.
  - **Condition Selector**: Inspect continuous relaxation trajectories $x_i(t)$ and relative expression shift profiles ($\Delta X$) for any individual perturbed target gene condition.
  - **Dynamical Trajectory Diagnosis Banner**: Analyzes whether the archived perturbation trajectory exhibits **Clear Level Changes**, is **Flat (Damped/Insensitive)**, or displays **Persistent Oscillations**:
    - **⚡ Clear Level Changes (`responsive`)**: Perturbation causes significant multi-gene shifts ($\max |\Delta X| \ge 5.0\%$, observed up to $107.7\%$) and settles cleanly to a new stable perturbed steady state.
    - **⚪ Flat Levels (`flat`)**: Insensitive/buffered networks with negligible response ($\max |\Delta X| < 5.0\%$, e.g., $0.2\%\text{--}3.5\%$), remaining virtually flat across time.
    - **〰 Persistent Oscillations (`oscillating`)**: Limit cycles or non-steady dynamics where the simulation **does NOT reach steady state after perturbation** ($\max |\Delta X| > 25.0\%$, with cyclic amplitude ranges up to $335.8\%$).
  - **Simulation Engine Audit & 100-Parameter Settings Sweep**:
    A systematic sweep across 100 parameter settings ($N \in [5..16]$, Random/Power-Law/Hierarchical topologies, Hill $n \in [1.5..6.0]$, $B \in [0.3..2.5]$, $u \in [0.005..3.5]$) revealed:
    - **Responsive (Clear Level Changes)**: **54%** of tested configurations.
    - **Flat (Damped / Insensitive)**: **33%** of tested configurations.
    - **Persistent Oscillations (Limit Cycles)**: **13%** of tested configurations.
  - **Database Breakdown by dynamics type (512 runs in `rgn_db.sqlite`, 2026-11-13)**:
    Following correction of the steady-state detection logic (eliminating false-positive oscillation flags caused by transient zero-concentration dips or monotonic slow tails), all runs were reclassified according to genuine dynamical convergence:
    - **Responsive / Clear Level Changes**: **391 runs** (76.4%)
    - **Flat / Insensitive**: **49 runs** (9.6%)
    - **Persistent Oscillations / Limit Cycles**: **72 runs** (14.1%)
* **Thesis & Paper Figures Gallery (Dual Engine, Tab 5)**:
  Tab 5 allows toggling between **"📂 Stored MATLAB `.mat` Archives"** (loaded directly from 31 authentic 2004 MATLAB `.mat` files in `src/grn_sim/data/matlab_benchmarks/`) and **"⚡ Compute Live Python Sweep"** (executing dynamic multi-network ODE simulation and inference across Random, Scale-Free, and Hierarchical topologies). Includes an interactive inspector across all 25 `overallstats/DIAG_nz70_iot*_std*_mean.mat` files ($N \in [10..70]$, $k_{\text{av}} \in [1.0..5.0]$, $\sigma \in [0..0.01]$).
