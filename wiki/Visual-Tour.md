# Visual tour of the web studio

## The studio as of 2026-12-06 (RegNetLab)

One picture per tab and theme, taken by `scripts/capture_doc_screenshots.py` from a scratch studio after one real run (a 16-gene scale-free network, seed 2004, all 25 algorithms ticked), each after the page had finished loading and redrawing. Every picture was looked at for defects (clipped text, empty plots, wrapped labels) before it was kept; the review that found and fixed such defects is described in [`docs/qualification/README.md`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/docs/qualification/README.md) ("UI review").
The numbers on the pictures belong to that one network, they are not results of the software. The names in the header are the old ones: "RegNetLab" is the display name, the page text below the header still says phpIoRN in places (step 1 of the [rename plan](Naming-and-Rename-Plan)).

### Tab 1: simulation and inference studio

The wizard with its six steps (mode and source, topology and noise, network and ODE kinetics, perturbation time courses, reverse-engineering, 9-state graph and confusion matrix), the generated ground-truth network (Step 3) next to the network inferred by S2G with the 9-state edge classes (Step 6).

| light | dark |
| :---: | :---: |
| ![Tab 1: studio after one run, light](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/studio/tab1_studio_light.png) | ![Tab 1: studio after one run, dark](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/studio/tab1_studio_dark.png) |

The whole page below the fold (Step 6 metric ribbon, the Step 4 time course and steady-state matrix, the AIC cost profile of S2G / G2S, the comparison of all 25 algorithms, the 4 x 4 misclassification matrix, the ODE parameter inspector):

| light | dark |
| :---: | :---: |
| ![Tab 1 full page, light](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/studio/tab1_studio_full_page_light.png) | ![Tab 1 full page, dark](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/studio/tab1_studio_full_page_dark.png) |

### Tab 2: real-world benchmarks

The selected data set is the 9-gene *E. coli* SOS network (Gardner et al. 2003) with its provenance, citations, quick downloads, the genes and the known regulatory network below; the other four data sets are the pills above it.

| light | dark |
| :---: | :---: |
| ![Tab 2: real-world benchmarks, light](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/studio/tab2_real_world_benchmarks_light.png) | ![Tab 2: real-world benchmarks, dark](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/studio/tab2_real_world_benchmarks_dark.png) |

### Tab 3: previous simulations archive

The runs stored in the archive (a fresh scratch studio holds only a few curated runs, the production archive lists 45 on two pages), one line each, with the actions in a column that stays in view when the table is scrolled sideways, and the pager under it. "View Details" opened the first run in the inspector, which is below the table and out of the picture.

| light | dark |
| :---: | :---: |
| ![Tab 3: archive, light](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/studio/tab3_archive_light.png) | ![Tab 3: archive, dark](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/studio/tab3_archive_dark.png) |

### Tab 4: Virtual Cell Challenge

Experiments simulated from statistical models (linear SEM and others), the settings of the simulated screen, and the algorithm table over 1,000 stored simulations in 100 settings with its verdict against a random ranking and against the hubness-only control.

| light | dark |
| :---: | :---: |
| ![Tab 4: Virtual Cell Challenge, light](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/studio/tab4_virtual_cell_challenge_light.png) | ![Tab 4: Virtual Cell Challenge, dark](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/studio/tab4_virtual_cell_challenge_dark.png) |

### Tab 5: overall statistics

The systematic parameter sweep (69 networks, 25 algorithms, 1,725 evaluations): the five summary tiles and the leaderboard with the method type and the standing of every algorithm.

| light | dark |
| :---: | :---: |
| ![Tab 5: overall statistics, light](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/studio/tab5_overall_statistics_light.png) | ![Tab 5: overall statistics, dark](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/studio/tab5_overall_statistics_dark.png) |

### Tab 6: job queue

Background jobs, one at a time: queue inference on a stored network with a chosen set of algorithms, and the list of queued, running and finished jobs.

| light | dark |
| :---: | :---: |
| ![Tab 6: job queue, light](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/studio/tab6_job_queue_light.png) | ![Tab 6: job queue, dark](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/studio/tab6_job_queue_dark.png) |

## Earlier pictures (before the rename and the UI review)

Everything below is the old visual tour as it was in the README. Its pictures were added to the repository between 2026-10-19 and 2026-10-24 and show earlier versions of the page (some show the old header, 18 algorithms, text that has since been fixed). They are kept as a record of how the studio developed, not as a picture of the current one. Known problems with them:
`12_tab1_multiparadigm_studio_dark.png` and `13_tab1_multiparadigm_studio_light.png` are the same file (byte for byte), as are `26_tab1_step4_empirical_measurements_profile.png` and `29_tab1_step4_toggle_line_vs_bar.png`, and `30_tab4_step4_timecourse_responsive.png` and `31_tab4_step4_expression_matrix.png`; the captions that call one of each pair "light" or "line vs bar" or "expression matrix" are therefore wrong for one of the two. Tab numbers in the captions of sections 8 and 9 ("Tab 4") are the old numbers of the archive tab, which is Tab 3 now.

> Moved from the project README on 2026-12-06. The text is as it was, except that links now point at the repository on GitHub.

## 📸 Visual Tour (`phpIoRN 2.0` Web Application)

### 1. Simulation & Inference Wizard Studio (Dark & Light Themes)
Full 3-step `phpIoRN` simulation workflow (`get_network.php` → `run_sim.php` → `show_sim.php`) featuring force-directed / circular / hierarchical graph layouts, steady-state vs. oscillation diagnostics, $3 \times 3 + \text{marginals}$ Observed vs. Predicted misclassification matrices (`$TMP_CMAT`), 8-metric performance bars (`$TMP_STATMAT`), and `.msmt` / `.pert` / `.dot` / `.json` exports:

| Dark Theme (`Simulation Studio`) | Light Theme (`Simulation Studio`) |
| :---: | :---: |
| ![Simulation Studio Dark](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/01_simulation_studio_dark.png) | ![Simulation Studio Light](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/02_simulation_studio_light.png) |

### 2. Native Graphviz `dot`/`neato` 9-State Classification SVG & Interactive ODE/Hill Popups
Exact reproduction of `statsgraph_to_dot.m` 9-state edge styling (`TP+`, `TP-`, `FP+`, `FP-`, `FN+`, `FN-`, `SignErr +-`, `SignErr -+`) and interactive `popups.php` modals when clicking any gene node or regulatory edge:

| Graphviz 9-State SVG (`statsgraph_to_dot.m`) | Node ODE Trajectory Inspector (`popups.php?type=node`) | Edge Hill Kinetics Curve (`popups.php?type=edge`) |
| :---: | :---: | :---: |
| ![Graphviz 9-State SVG](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/03_graphviz_dot_9state.png) | ![ODE Trajectory Inspector](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/04_ode_kinetic_inspector.png) | ![Edge Hill Kinetics Curve](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/05_edge_hill_inspector.png) |

### 3. *E. coli* SOS DNA Repair Benchmark, Thesis Figures Gallery & Persistent SQLite Archive
Replication of the 9-gene *E. coli* SOS DNA Repair Pathway (Gardner et al., *Science* 2003; Thesis Table 4.1), Thesis & Paper Figures Gallery, and persistent SQLite database archive (`nw` + `alg` tables from `dumpdb.sql`) with interactive run inspection (`showpre.php`):

| *E. coli* SOS Pathway (Table 4.1) | Thesis & Paper Figures Gallery | SQLite Simulation Archive (`showpre.php`) |
| :---: | :---: | :---: |
| ![E. coli SOS Pathway](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/06_ecoli_sos_pathway.png) | ![Thesis and Paper Figures Gallery](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/07_thesis_paper_figures_gallery.png) | ![SQLite Simulation Archive Inspector](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/08_sqlite_archive_detail.png) |

### 4. Virtual Cell Challenge 2026 & AtlasShift Studio (Tabs 1 & 4)
Direct comparative benchmarking between Mechanistic Causal GRN modeling (`phpIoRN`) and Cross-Atlas Empirical Transfer (`AtlasShift`, Kaipeng Meng, Arc Institute VCC 2026 Leaderboard #82). Features seen vs. genuinely held-out perturbation analysis (the response models are refit without the held-out experiments), cell line edge rewiring sensitivity curves ($\rho \in [0\%, 50\%]$), a true double-perturbation epistasis screen, a virtual single-cell sequencer (2D PCA), and single-cell `.h5ad` AnnData export (400 cells/condition):

| Tab 1: Studio with AtlasShift | Tab 4: VCC Benchmark (Dark Theme) | Tab 4: VCC Benchmark (Light Theme) |
| :---: | :---: | :---: |
| ![AtlasShift in Studio](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/09_tab1_atlasshift_inference_studio.png) | ![VCC Benchmark Dark](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/10_tab5_vcc_atlasshift_benchmark_dark.png) | ![VCC Benchmark Light](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/11_tab5_vcc_atlasshift_benchmark_light.png) |

### 5. Multi-Paradigm Simulation Engines & Real-World Benchmarks Studio (Tabs 1 & 2)
Complete integration of 4 simulation dynamics engines (`hill_nonlinear`, `cellbox_neural_ode`, `linear_jacobian`, `perturb_seq_counts`), 25 reverse-engineering inference algorithms (`S2G`, `G2S`, `Voting`, `Score Vote`, `NIR`, `FAST`, `By-Chance`, `AtlasShift`, `CellBox`, `GENIE3`, `NetDeconv`, `RidgeCV`, `CPALite`, `ARACNE`, `CausalGRN`, `DMD-GRN`, `DeepRIG`, `SFINN`, `NOTEARS`, `inspre`, `LLC`, `Mean Difference`, `Pearson`, `GRNBoost-lite`, `Gene features`; one page each in [`docs/algorithms/`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/docs/algorithms/README.md)), and real-world benchmark datasets (`ecoli_sos`, `dream4_10gene`, `norman_2019_tf16`, `replogle_2022_p53`):

| Tab 1: Multi-Paradigm Studio (Dark) | Tab 1: Multi-Paradigm Studio (Light) | Tab 2: Real-World Benchmarks Studio |
| :---: | :---: | :---: |
| ![Multi-Paradigm Studio Dark](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/12_tab1_multiparadigm_studio_dark.png) | ![Multi-Paradigm Studio Light](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/13_tab1_multiparadigm_studio_light.png) | ![Real-World Benchmarks Studio](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/14_tab2_benchmarks_studio_sos.png) |

| Tab 2: Norman 2019 16-TF Perturb-seq Benchmark | Tab 1: Loaded Real-World Norman Circuit in Studio |
| :---: | :---: |
| ![Norman 2019 Perturb-seq Benchmark](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/15_tab2_benchmarks_norman_tf16.png) | ![Norman 2019 Loaded in Studio](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/16_tab1_loaded_norman_tf16_studio.png) |

### 6. Comprehensive Application Audit & Verified Real Biological Dynamics (Tabs 1–5)
Rigorous end-to-end verification across real biological datasets (*E. coli* SOS, Norman 2019 CRISPRa 16-TF screen, DREAM4, Replogle 2022 p53), interactive clickable node dynamics, universal table sorting, and persistent SQLite dynamics archive:

| Tab 1: Studio Verified (6-Step Pipeline) | Tab 2: Real Benchmarks Studio | Tab 3: Previous Simulations Archive |
| :---: | :---: | :---: |
| ![Tab 1 Studio Verified](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/audit_01_tab1_studio_verified.png) | ![Tab 2 Real Benchmarks](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/audit_02_tab2_benchmarks_verified.png) | ![Tab 3 Previous Simulations Archive](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/audit_04_tab4_archive_verified.png) |

| Tab 4: Virtual Cell Challenge Studio | Tab 5: Overall Statistics & Historical Gallery | Reordered Top Navigation Header |
| :---: | :---: | :---: |
| ![Tab 4 VCC Studio](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/audit_05_tab5_vcc_verified.png) | ![Tab 5 Overall Statistics](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/47_tab5_overall_statistics_sweep.png) | ![Reordered Top Navigation](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/42_top_navigation_bar_crop.png) |

| Interactive Node Click Dynamics (*E. coli* SOS) | Single-Cell CRISPRa Trajectory (Norman 2019) |
| :---: | :---: |
| ![E. coli SOS Node Click Trajectory](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/playwright_real_dataset_node_click_trajectory.png) | ![Norman 2019 Real Node Trajectory](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/playwright_norman_real_node_trajectory.png) |

### 7. Real-World Benchmarks Studio: Provenance Cards, Raw Downloads & Dual Loading Modes (Tab 2)
Tab 2 integrates comprehensive real-world experimental benchmarks (*E. coli* SOS, Norman et al. 2019 CRISPRa 16-TF, DREAM4, Replogle et al. 2022 p53), multi-format raw dataset downloads, detailed experimental provenance cards, and dual-mode transfer into Tab 1 with strict UX distinctions:

| Tab 2: Raw Data Download Menu | Tab 2: Norman 2019 Provenance Card | Tab 2: Replogle p53 Provenance Card |
| :---: | :---: | :---: |
| ![Raw Download Menu](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/17_tab2_raw_download_menu_open.png) | ![Norman 2019 Provenance Card](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/18_tab2_norman_real_provenance_card.png) | ![Replogle p53 Provenance Card](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/19_tab2_replogle_p53_provenance_card.png) |

| Tab 1: Locked Simulation Wizard (Greyed Out) | Tab 1: Step 3 Validated Circuit Label |
| :---: | :---: |
| ![Simulation Wizard Locked](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/24_tab1_simulation_controls_greyed_out.png) | ![Step 3 Validated Circuit](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/25_tab1_step3_validated_circuit_label.png) |

| Tab 1: Step 4 Empirical Response Profile (No ODE) | Tab 1: Restored Synthetic Simulation Mode |
| :---: | :---: |
| ![Step 4 Empirical Profile](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/26_tab1_step4_empirical_measurements_profile.png) | ![Restored Synthetic Mode](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/27_tab1_restored_synthetic_ode_simulation.png) |

| Tab 1: Biophysical Parameter Estimation Labels | Tab 1: Step 4 Toggle Line Plot vs Bar Plot |
| :---: | :---: |
| ![Biophysical Mode](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/28_tab1_biophysical_mode_calibrated_labels.png) | ![Step 4 Toggle Line vs Bar](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/29_tab1_step4_toggle_line_vs_bar.png) |

### 8. Historical Simulations Archive: Step 4 Perturbation Dynamics, Expression Matrix & Trajectory Review (Tab 4)
The Historical Archive (Tab 4) incorporates a full **Step 4: Perturbation ODE Time-Course & Expression Matrix** inspection panel with interactive multi-mode toggles, condition switching, and dynamical trajectory analysis:

| Tab 4: Step 4 Perturbation Time-Course (Responsive) | Tab 4: Step 4 Expression Matrix Heatmap ($X$) |
| :---: | :---: |
| ![Archive Responsive Timecourse](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/30_tab4_step4_timecourse_responsive.png) | ![Archive Expression Matrix](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/31_tab4_step4_expression_matrix.png) |

| Tab 4: Step 4 Flat Dynamics (Insensitive Trajectory) | Tab 4: Step 4 Limit Cycle Oscillations |
| :---: | :---: |
| ![Archive Flat Trajectory](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/32_tab4_step4_timecourse_flat.png) | ![Archive Oscillating Trajectory](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/33_tab4_step4_timecourse_oscillating.png) |

### 9. Representative Dynamical Regimes: Responsive vs Flat vs Oscillating
Following a rigorous audit of the ODE simulation engine and a 100-parameter dynamical sweep, three distinct representative regimes were generated, verified, and catalogued:

| Representative 1: Responsive (`iorn-rep-responsive`) | Representative 2: Flat (`iorn-rep-flat`) | Representative 3: Oscillating (`iorn-rep-oscillating`) |
| :---: | :---: | :---: |
| ![Representative Responsive](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/34_representative_responsive_timecourse.png) | ![Representative Flat](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/35_representative_flat_timecourse.png) | ![Representative Oscillating](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/36_representative_oscillating_timecourse.png) |
| **⚡ Clear Level Changes**: Target gene transitions smoothly to new stable steady state ($\max \|\Delta X\| = 107.7\% \ge 5\%$). Tail fluctuation $< 0.0001$. | **⚪ Flat / Insensitive**: Perturbations produce negligible response ($\max \|\Delta X\| = 0.2\% < 5\%$). Trajectory settles horizontally. | **〰 Persistent Oscillations**: Limit cycle dynamics where the simulation **does NOT reach steady state** after perturbation (amplitude $= 335.8\%$). |

### 10. Side-by-Side Dual Graphs & 3×3 Multi-Perturbation Shift Bar Grid (Tab 3)
In Tab 3 (Previous Simulations Archive), Step 4 is split into **two side-by-side graphs** showing continuous ODE time-course relaxation trajectories alongside the full steady-state expression ratio matrix heatmap ($X$). Toggling to the **Shift Bar Profile** renders several perturbation responses simultaneously in an interactive **3×3 multi-perturbation grid** with soft transparent pastel background zoning:
- **▲ Up-regulation Zone ($y > 0$, $+\Delta X$)**: Soft transparent pastel green background (`rgba(16, 185, 129, 0.08)` in light, `0.12` in dark) indicating genes whose steady-state expression increases above baseline.
- **▼ Down-regulation Zone ($y < 0$, $-\Delta X$)**: Soft transparent pastel red background (`rgba(239, 68, 68, 0.08)` in light, `0.12` in dark) indicating genes whose steady-state expression decreases below baseline.
- **Subplot Card Framing & Condition Badges**: Adapts border and badge tints dynamically to the perturbation type: pastel green for induction/over-expression ($\Delta X \ge 0$), pastel red for inhibition/knockdown ($\Delta X < 0$).
- **Integrated Color Legend**: Built-in toolbar badges define Up-regulation (Pastel Green), Down-regulation (Pastel Red), and Target Gene (Cyan/Blue).

| Tab 3: 3×3 Pastel Grid (Dark Mode) | Tab 3: 3×3 Pastel Grid (Light Mode) |
| :---: | :---: |
| ![3x3 Pastel Grid Dark](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/43_tab3_step4_3x3_pastel_grid_dark.png) | ![3x3 Pastel Grid Light](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/44_tab3_step4_3x3_pastel_grid_light.png) |

| Tab 3: 3×3 Pastel Grid Detail (Dark) | Tab 3: 3×3 Pastel Grid Detail (Light) |
| :---: | :---: |
| ![3x3 Pastel Crop Dark](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/45_tab3_step4_3x3_pastel_grid_crop.png) | ![3x3 Pastel Crop Light](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/46_tab3_step4_3x3_pastel_grid_crop_light.png) |

| Tab 3: Side-by-Side Dual Graph (Time-Course & Matrix) | Tab 3: Side-by-Side Dual View (Limit Cycle Oscillations) |
| :---: | :---: |
| ![Side by Side Dual Graph](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/37_tab4_step4_dual_side_by_side_responsive.png) | ![Dual Oscillating](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/40_tab4_step4_dual_side_by_side_oscillating.png) |

### 11. Algorithm Benchmark, Overall Statistics & Cross-Architecture Evaluation (Tabs 3 & 5)

> **Historical figures.** The numbers in this section are from the original release: 69 networks of 12-60 genes and the first 18 algorithms.
> The registry now has 25, and the current statistics (516 archived runs, 25 algorithms) are in Tab 5 and
> [`docs/results/archive_leaderboard.md`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/docs/results/archive_leaderboard.md). NOTEARS in particular changed: its penalty is now relative to the data (1.0.4).

> 📊 **Full Technical & Benchmark Specification**: See [`docs/BENCHMARK_18_ALGORITHMS_AND_ARCHITECTURES.md`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/docs/BENCHMARK_18_ALGORITHMS_AND_ARCHITECTURES.md) for complete mathematical formulations, per-architecture leaderboards, and parameter sweeps across Random, Scale-Free, and Hierarchical Modular topologies.

A comprehensive systematic parameter sweep benchmark extended to match **Jan Wildenhain's 2004 BHons Thesis & 2006 IEE Systems Biology paper** experimental ranges across 4 continuous and structural axes:
- **Network Size**: $N \in [12, 20, 30, 40, 50, 60]$ genes (preserving $N \ge 12$).
- **Topologies (3)**: Random Erdős-Rényi, Scale-Free / Power-Law (Barabási-Albert), and Hierarchical Modular (Ravasz-Barabási).
- **Average Connectivity**: $k_{\text{av}} \in [1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0]$ edges/gene (matching thesis $k \in \{1, 1.5, 2, 3, 5\}$).
- **Measurement Noise Sensitivity**: $\sigma_m \in [0.00, 0.02, 0.05, 0.10, 0.15, 0.20, 0.25]$ Gaussian noise on steady-state ratios.
- **Computational Runtime Scaling**: Empirically measured algorithm execution time (seconds) scaling across network dimensions ($N \in [12, 60]$), matching Thesis Figure 4.10.
- **Total Systematic Evaluated Runs**: 69 systematic network runs $\times 18$ algorithms = **1,242 algorithmic evaluations**.

1. **Tab 5 Renamed to "5. Overall Statistics"**:
   - **Complete Leaderboard**: Real-time multi-metric cross-evaluation of every registered inference method (in the original release, the first 18: `AtlasShift`, `Simple-to-General (S2G)`, `Voting Ensemble`, `General-to-Specific (G2S)`, `NIR`, `Multi-Output RidgeCV`, `CellBox Neural ODE`, `Network Deconvolution`, `FAST SVD Inversion`, `GENIE3`, `CPA-Lite Autoencoder`, `DeepRIG`, `CausalGRN`, `By-Chance Null Model`, `DMD-GRN`, `ARACNE`, `SFINN`, `NOTEARS`).
   - **Leaderboard Performance Summary**:
     - **#1 AtlasShift (Empirical Latent Transfer)**: Top overall re-engineering accuracy with Mean $F_1 = 0.547$, Power / Recall $= 72.7\%$, Specificity $= 86.1\%$, FDR $= 52.2\%$, Mean Runtime $= 0.0001\text{s}$.
     - **#2 Voting Ensemble**: Strict consensus ($S2G \cap G2S$) achieving top specificity ($96.7\%$), low FDR ($44.5\%$), lowest total errors ($32.6$), and Mean $F_1 = 0.420$.
     - **#3 Simple-to-General (S2G Forward AIC)**: Top single mechanistic method with Mean $F_1 = 0.403$, Power $= 53.9\%$, Specificity $= 86.0\%$, FDR $= 66.0\%$, Mean Runtime $= 0.0155\text{s}$.
     - **#4 General-to-Specific (G2S Backward AIC)**: Mean $F_1 = 0.393$, Power $= 42.9\%$, Specificity $= 91.5\%$, Mean Runtime $= 0.6135\text{s}$ (scaling up to $6.04\text{s}$ at $N=60$).
     - **#5 NIR (Multiple Regression)**: Mean $F_1 = 0.348$, Power $= 38.1\%$, Specificity $= 89.8\%$, Mean Runtime $= 0.2092\text{s}$.
     - **#6 DMD-GRN (Controlled DMDc)**: Mean $F_1 = 0.325$, Power $= 35.2\%$, Specificity $= 89.6\%$, Mean Runtime $= 0.0047\text{s}$.
     - **#7 NOTEARS (Interventional DAG)**: Mean $F_1 = 0.301$, Power $= 27.3\%$, Specificity $= 93.6\%$, FDR $= 57.8\%$, Mean Runtime $= 0.0946\text{s}$.
     - **#8 Multi-Output RidgeCV**: Mean $F_1 = 0.271$, Power $= 62.6\%$, Specificity $= 56.9\%$, Mean Runtime $= 1.0126\text{s}$.
     - **#9 FAST (SVD Inversion)**: Mean $F_1 = 0.249$, Power $= 27.4\%$, Specificity $= 88.4\%$, Mean Runtime $= 0.0033\text{s}$.
     - **#10 GENIE3 (Random Forest)**: Mean $F_1 = 0.225$, Power $= 76.8\%$, Specificity $= 38.1\%$, Mean Runtime $= 0.2829\text{s}$.
     - **#11 Network Deconvolution**: Mean $F_1 = 0.225$, Power $= 73.6\%$, Specificity $= 42.5\%$, Mean Runtime $= 0.0037\text{s}$.
     - **#12 CellBox Neural ODE**: Mean $F_1 = 0.203$, Power $= 41.4\%$, Specificity $= 67.9\%$, Mean Runtime $= 0.0462\text{s}$.
     - **#13 CPA-Lite Autoencoder**: Mean $F_1 = 0.192$, Power $= 82.2\%$, Specificity $= 19.3\%$, Mean Runtime $= 0.0260\text{s}$.
     - **#14 CausalGRN (Do-Calculus)**: Mean $F_1 = 0.170$, Power $= 18.8\%$, Specificity $= 87.6\%$, Mean Runtime $= 0.0363\text{s}$.
     - **#15 ARACNE (Mutual Info + DPI)**: Mean $F_1 = 0.147$, Power $= 12.5\%$, Specificity $= 93.6\%$, Mean Runtime $= 0.0046\text{s}$.
     - **#16 DeepRIG (Graph AE)**: Mean $F_1 = 0.147$, Power $= 16.2\%$, Specificity $= 87.4\%$, Mean Runtime $= 0.0055\text{s}$.
     - **#17 By-Chance (Random Baseline)**: Mean $F_1 = 0.136$, Power $= 15.0\%$, Specificity $= 87.2\%$, Mean Runtime $= 0.0004\text{s}$.
     - **#18 SFINN (Neighborhood GCN)**: Mean $F_1 = 0.089$, Power $= 9.1\%$, Specificity $= 90.1\%$, Mean Runtime $= 0.0265\text{s}$.
   - **Graph Architecture Cross-Comparison Cards (`#overall-arch-cards-grid`)**:
     - **🎲 Random Graph (Erdős-Rényi)** (23 runs): Poisson degree distribution. Mean $F_1 = 0.278$, Power $= 42.1\%$, Specificity $= 77.0\%$. Top performers: AtlasShift ($F_1 = 0.538$), NIR ($F_1 = 0.411$), Voting ($F_1 = 0.410$), G2S ($0.399$), S2G ($0.368$).
     - **⭐ Scale-Free (Barabási-Albert)** (23 runs): Heavy-tailed hubs. Mean $F_1 = 0.268$, Power $= 40.7\%$, Specificity $= 77.6\%$. Top performers: AtlasShift ($F_1 = 0.559$), Voting ($F_1 = 0.426$), S2G ($F_1 = 0.406$), G2S ($0.399$), NIR ($0.358$).
     - **🏛️ Hierarchical Modular (Ravasz-Barabási)** (23 runs): Dense clusters with sparse inter-module links. Mean $F_1 = 0.253$, Power $= 40.6\%$, Specificity $= 77.4\%$. Top performers: AtlasShift ($F_1 = 0.544$), S2G ($F_1 = 0.436$), Voting ($F_1 = 0.425$), G2S ($0.381$), DMD-GRN ($0.288$).
   - **Figures 1A & 1B: Network Size Scaling ($N \in [12, 60]$)**: Power recovery and FDR suppression curves across algorithms.
   - **Figure 2: Topology Impact**: Grouped 4-metric comparison (Power, Specificity, $F_1 \times 100$, FDR) across Random, Scale-Free, and Hierarchical Modular architectures.
   - **Figure 3: Average Connectivity Sweep ($k_{\text{av}} \in [1.0, 5.0]$)**: Performance degradation as regulator density escalates up to $k_{\text{av}} = 5.0$.
   - **Figure 4: Measurement Noise Sensitivity ($\sigma_m \in [0.0, 0.25]$)**: Robustness evaluation across increasing experimental noise up to $\sigma_m = 0.25$.
   - **Figure 5: Computational Runtime Scaling vs Network Size ($N \in [12, 60]$)**: Live interactive profiling of CPU execution seconds vs network dimension, matching Thesis Figure 4.10.
   - **Interactive Algorithm Line & Point Hover Tooltips**:
     - Hovering over any graph curve or point in Figures 1A, 1B, 3, 4, and 5 instantly highlights that specific algorithm with a bold line ($3.6\text{px}$ width), vibrant color glow, and halo ring on the nearest data point.
     - Automatically dims all other algorithm curves ($0.22$ opacity), isolating the selected method across complex multi-series sweeps.
     - Displays a floating tooltip card showing the **Algorithm Name**, **Data Point Coordinate**, and **Exact Metric Value** (e.g. `S2G (Forward) • N=40 ➔ 57.3% (Power)` or `G2S (Backward AIC) • N=60 ➔ 6.0398s`).
     - Supports legend item hover: hovering any algorithm in the chart header highlights its curve and legend badge.
     - Fully responsive with dark mode and light mode theme integration.
   - **Dual Mode View Toggle**: One-click switcher between **"📊 Overall Statistics (New Parameter Sweep)"** and **"📜 Historical Figures Gallery (Thesis & 2006 Paper)"** (preserved from 2004 MATLAB `.mat` archives).

2. **Tab 3 Previous Simulations Archive: Restricted View to Best 15 for Each Set ($N \ge 12$)**:
   - **Minimum Network Size Rule ($N \ge 12$)**: In accordance with benchmark rigor, all curated sets in the Top 15 archive view strictly enforce a minimum network size of $N \ge 12$ genes, filtering out smaller sub-critical toy models ($N < 12$).
   - **Curated Top Performers**: Restricts the display in `tbl-history` strictly to the top 15 highest-performing runs ($N \ge 12$) within each set (Responsive, Flat Levels, Oscillating, Random Topo, Scale-Free Topo, Hierarchical Topo, and Overall Best), ranked by $F_1$ score and minimal total errors.
   - **Balanced Database Benchmark Corpus**: The SQLite `rgn_db.sqlite` archive was augmented with $N \ge 12$ oscillating and flat simulations, ensuring that all 7 sets have at least 15 qualifying runs ($N \in [12, 60]$) for complete, robust representation.
   - **Dynamic Rank Badges & F1 Column**: Each row is badged with its exact ranking within its set (`#1 in Responsive` .. `#15 in Responsive`), its calculated $F_1$ score, Power %, Specificity %, and Total Errors.
   - **Detailed Inspector**: Supports inspecting re-engineering performance across **every registered algorithm** dynamically via `#hist-detail-alg`, updating confusion matrices and Graphviz 9-state differential SVG networks on the fly.
   - **Curated Benchmark Corpus**: In the default "All Dynamics Sets" filter, exactly 45 curated benchmark runs (15 responsive + 15 flat + 15 oscillating, all $N \ge 12$) are displayed out of the 516 persisted runs in SQLite `rgn_db` (each with all 25 algorithms; per-algorithm tables by network size in [`docs/results/archive_leaderboard.md`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/docs/results/archive_leaderboard.md)).

| Tab 5: Complete Leaderboard (original release) | Tab 5: Architecture Cross-Comparison (Random, Scale-Free, Hierarchical) |
| :---: | :---: |
| ![Tab 5 Overall Statistics](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/47_tab5_overall_statistics_sweep.png) | ![Tab 5 Architecture Cards & Figures](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/51_tab5_architecture_cards_and_figures.png) |

| Tab 5: Figures 2, 3 & 4 (Topology, Connectivity, Noise) | Tab 5: Historical 2004 Figures Gallery Toggle |
| :---: | :---: |
| ![Tab 5 Figures 2, 3, 4](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/52_tab5_figures_2_3_4.png) | ![Tab 5 Historical Gallery](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/48_tab5_historical_gallery_toggle.png) |

| Tab 5: Figure 1A Interactive Algorithm Line Hover | Tab 5: Figure 5 Runtime Scaling Line Hover |
| :---: | :---: |
| ![Figure 1A Hover](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/54_tab5_hover_algorithm_line.png) | ![Figure 5 Hover](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/55_tab5_hover_runtime_line.png) |

| Tab 3: Restricted View (Best 15 in Set & F1 Badges) | Tab 3: Detailed Inspector with Algorithm Selector |
| :---: | :---: |
| ![Tab 3 Best 15 Restricted View](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/49_tab3_best15_restricted_view.png) | ![Tab 3 Detailed Inspector](https://raw.githubusercontent.com/jwildenhain/gene-network-sim-inference/main/docs/screenshots/53_tab3_detail_inspector_algorithm_view.png) |
