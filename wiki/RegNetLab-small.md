# RegNetLab small

A limited edition of the studio for a shared host, as its own service. **Public instance: https://regnetlab.chemgrid.org** (since 2026-12-07). It is the same code as the full edition with the limits switched on (`REGNETLAB_EDITION=small`); the full edition stays the default.

## What it does and does not do

| | RegNetLab small | full edition |
|---|---|---|
| network size | **6 to 30 genes** | 6 to 2,000 genes |
| algorithms | all 25 (the ones that finish in seconds at 30 genes: slowest 1.8 s, measured on 2 cores) | 25 |
| real data | only the 9-gene *E. coli* SOS benchmark | Norman, Replogle, OmniPath downloads |
| single-cell screens, Virtual Cell tab, h5ad export | not available (HTTP 403; the two tabs are hidden) | yes |
| resources | **2 CPU cores, 2 GB memory** (Docker limits) | none set |
| image | 0.66 GB (no PyTorch, numba or tests; CellBox uses its SciPy optimiser) | 2 GB |

Use it to try the simulator and the algorithms, to teach, or to run small networks. For larger networks, screens and real data, use the full edition ([[Installation-and-Docker]], [[Hardware-Requirements]]).

## Things to know

- **No login.** Anyone who can reach the host can run simulations.
- **Visitors share one state.** The studio keeps one current simulation; two people working at the same moment overwrite each other's current run. Fine for a demonstration, not for a class working simultaneously.
- **No request rate limit** on the current host; only the CPU and memory limits protect it.
- The data of a run (the archive) lives in a volume of the container and is small (a run store of at most 0.3 GB).

## Run your own

```bash
docker build -f Dockerfile.small -t regnetlabsmall:1.0.5 .
docker compose -f docker-compose.small.yml up -d      # http://127.0.0.1:8090
```

The compose file sets the limits (2 cores, 2 GB, no swap, read-only root file system). Behind a web server give it its own host name (the studio expects the root of its host). Setup, the Apache and nginx notes, updates and what was measured are in `docs/DEPLOY_SMALL.md` and `docs/results/regnetlab_small_timings.md` in the repository.
