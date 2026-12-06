# Repository structure

> Moved from the project README on 2026-12-06. The text is as it was, except that links now point at the repository on GitHub.

## 📁 Repository Structure

```text
gene-network-sim-inference/
├── pyproject.toml            # package metadata, extras, pytest / ruff / mypy configuration
├── Dockerfile, docker-compose.yml, .dockerignore
├── .github/workflows/ci.yml  # lint, types, tests on Python 3.9-3.12, browser tests, wheel build + clean-install check
├── README.md, SPECIFICATION.md, CONTRIBUTING.md, CHANGELOG.md, LICENSE
├── examples/demo.py          # thesis experiments end to end (SOS benchmark, scale-free network, multi-agent loop)
├── scripts/                  # download_data.py, holdout_study.py, corpus / screenshot / before-after tools
├── docs/                     # ARCHITECTURE.md, HOLDOUT_RESEARCH.md, audit report, workflow and provenance notes, screenshots/
├── data/                     # created at run time (clone mode): rgn_db.sqlite, downloads/, benchmarks/raw/ exports
├── src/grn_sim/
│   ├── paths.py              # bundled data vs. user data, archive location (GRN_SIM_HOME, RGN_DB_PATH)
│   ├── core/                 # GeneNetwork and topology generators (random, scale-free, hierarchical)
│   ├── simulator/            # Hill kinetics, ODE solver, perturbation experiments, Perturb-seq .h5ad generator
│   ├── inference/            # 25 algorithms: S2G, G2S, NIR, FAST, Vote, CellBox, GENIE3, NOTEARS, AtlasShift, inspre, LLC, ...
│   ├── evaluation/           # confusion matrices, coverage / FDR / power, signed PPV (thesis Table 4.1)
│   ├── benchmarks/           # SOS replication, dataset registry + provenance, VCC benchmark, held-out prediction, sweeps
│   ├── visualization/        # DOT / SVG / JSON export and the built-in layered layout
│   ├── agents/               # multi-agent simulate -> infer -> evaluate loop
│   ├── web/                  # HTTP server, SQLite archive, static/index.html (the whole studio)
│   ├── data/                 # read-only datasets shipped in the wheel (about 2.5 MB)
│   └── cli.py                # `grn-sim` command: sos-benchmark, multi-agent, web
└── tests/                    # unit / simulation / inference / server tests, in-process browser tests (test_playwright_*),
                              # and `live_server` tests that drive a running studio
```

---
