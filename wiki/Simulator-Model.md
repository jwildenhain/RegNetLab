# The simulator: networks, kinetics, steady state and noise

> Moved from the project README on 2026-12-06. The text is as it was, except that links now point at the repository on GitHub.

### 1. In Silico Non-Linear GRN Perturbation Simulator
* **Network Topologies**:
  * **Random (Erdős–Rényi)**: Constant attachment probability (`netsim.m` Type 1).
  * **Scale-Free (Barabási–Albert)**: Preferential attachment yielding power-law degree distributions $P(k) \sim k^{-\gamma}$ (`netsim.m` Type 2).
  * **Hierarchical Modular**: Recursive scale-invariant motif duplication with peripheral rewiring (`netsim.m` Type 3).
* **Multi-Paradigm Simulation Dynamics Engines (`src/grn_sim/simulator/model_engine.py`)**:
  * **Non-linear Hill ODE (`hill_nonlinear`)**: Classical thesis kinetics with cooperative activation/inhibition, enzymatic degradation, and basal production.
  * **CellBox Neural ODE (`cellbox_neural_ode`)**: Continuous neural ODE relaxation $\dot{x}_i = \phi(\sum_j W_{ij} x_j + u_i) - \alpha_i x_i$ integrated via Runge-Kutta 4/5.
  * **Linear Dynamical System (`linear_jacobian`)**: Linear dynamical Jacobian matrix inversion solving $\mathbf{x} = (B - A)^{-1} (v + u)$.
  * **Single-Cell Perturb-seq Counts (`perturb_seq_counts`)**: Bridges ODE steady states into discrete integer UMI counts with Gamma-Poisson overdispersion (400 cells/condition) matching 10x Genomics Chromium scRNA-seq and VCC 2026.
* **Non-linear Hill Kinetics (`create_network.m` / `do_perturbation.m`)**:
  $$\frac{dx_i}{dt} = v_i \prod_{j \in \text{Inh}} \left(\frac{K_{ij}^{m_j}}{I_j^{m_j} + K_{ij}^{m_j}}\right) \prod_{k \in \text{Act}} \left(1 + \frac{A_k^{m_k}}{A_k^{m_k} + Ka_k^{m_k}}\right) - b_i x_i + u_i$$
* **Oscillation & Steady-State Diagnostics (`create_network.m` & `do_perturbation.m`)**:
  * Integrates over horizon $e = s^2 + 100$ steps and checks exact squared-state Euclidean norm convergence:
    $$\text{efnorm}(t) = \left\| \mathbf{x}(t+1)^2 - \mathbf{x}(t)^2 \right\|_2 \le 10^{-4}$$
  * Evaluates Jacobian eigenvalues $\lambda_i = \alpha_i \pm i\omega_i$ at the terminal state to detect limit-cycle oscillations ($\max \text{Re}(\lambda) \ge 0, |\text{Im}(\lambda)| > 0$, zero-crossings in $dx_i/dt$) and damped oscillations (`abs(efnorm - efnorm_update) < 1e-4` convergence check).
* **Noise & Biological Variability Models (`do_biovariability.m`, `error_model.m`)**:
  * Biological variability across $M$ replicates ($\zeta \sim \mathcal{N}(0, \sigma_b^2)$) and Gaussian measurement noise ($\epsilon \sim \mathcal{N}(0, \sigma_m^2)$).
