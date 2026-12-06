# Installation, Docker, data files and troubleshooting

> Moved from the project README on 2026-12-06. The text is as it was, except that links now point at the repository on GitHub.

## 🐳 Running with Docker (Recommended)

Build and launch the full `phpIoRN 2.0` web application (including Graphviz `dot`/`neato` and SQLite persistence):

```bash
docker build -t grn-sim-phpiorn:latest .
docker run -d --name grn-sim-phpiorn -p 8085:8080 -v $(pwd)/data:/app/data grn-sim-phpiorn:latest
```

Then open **http://localhost:8085** in your browser.

> **File ownership:** the container runs as root, so files it writes into the mounted `data/` folder (the SQLite archive and
> `data/benchmarks/raw/*`) are owned by root on the host. A server started from a normal shell can still read them and
> replace the benchmark exports, but to keep everything owned by you, start the container as your own user:
> `docker run -d --user "$(id -u):$(id -g)" ...` (the image only needs write access to `/app/data`).

## 🚀 Installation, Python API & CLI

**Requirements:** Python 3.9 or newer. The wheel is about 2 MB and carries the web studio and the bundled datasets.

```bash
# as a library + command line + web studio, no clone needed
pip install "git+https://github.com/jwildenhain/gene-network-sim-inference.git"
grn-sim web --port 8085            # the studio at http://127.0.0.1:8085   (also: python -m grn_sim.web.server 8085)
grn-sim sos-benchmark              # replicate the 9-gene E. coli SOS benchmark (thesis Table 4.1)
```
Extras: `pip install "grn-sim[torch]"` adds the PyTorch backend of CellBox / CPA-Lite, `"grn-sim[browser]"` Playwright for the
browser tests, `"grn-sim[dev]"` pytest, ruff, mypy, build and twine.

**From a clone** (to work on the code or the tests):
```bash
git clone https://github.com/jwildenhain/gene-network-sim-inference.git
cd gene-network-sim-inference
python3 -m venv .venv && source .venv/bin/activate     # Windows: .venv\Scripts\activate
pip install -e ".[dev]"
```
(With [uv](https://docs.astral.sh/uv/): `uv sync --extra dev` installs exactly what `uv.lock` pins.) Contributor guide:
[`CONTRIBUTING.md`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/CONTRIBUTING.md); code map: [`docs/ARCHITECTURE.md`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/docs/ARCHITECTURE.md).

### Optional components
None of these is required; the web studio works without them.

| Component | What it adds | Install |
|---|---|---|
| **Graphviz** (`dot`, `neato`) | Graphviz-drawn graphs in the Hierarchical / Spring views. Without it the app draws the same views with its built-in layered layout, so there is nothing to configure. | `sudo apt install graphviz` · `brew install graphviz` · `choco install graphviz` |
| **PyTorch** (CPU build is enough) | The neural versions of CellBox and CPA-Lite. Without it they fall back to NumPy/SciPy implementations (results differ slightly). | `pip install torch --index-url https://download.pytorch.org/whl/cpu` |
| **Playwright + Chromium** | The browser UI tests (`tests/test_playwright_*.py`). | `pip install playwright && playwright install chromium` |

### Data files and where things are written
The read-only datasets are **inside the package** (`src/grn_sim/data/`, about 2.5 MB): the benchmark datasets, the MATLAB
thesis archives, the E. coli SOS microarray data and the precomputed overall statistics. Everything the studio *writes*
goes to a user data folder:

| What | Location (first that applies) |
|---|---|
| user data folder | `$GRN_SIM_HOME` · `<clone>/data` when running from a clone · `~/.local/share/grn-sim` (macOS `~/Library/Application Support/grn-sim`, Windows `%LOCALAPPDATA%\grn-sim`) |
| simulation archive (SQLite) | `$RGN_DB_PATH` · `<user data>/rgn_db.sqlite`, created on first use |
| raw benchmark exports, downloads | `<user data>/benchmarks/raw/`, `<user data>/downloads/` |

`scripts/download_data.py` (standard library only, in a clone) checks the bundled data and can fetch the one optional large file:

```bash
python3 scripts/download_data.py                     # is the bundled data complete?
python3 scripts/download_data.py --norman            # + raw Norman et al. 2019 Perturb-seq (160 MB download, 2.2 GB unpacked)
python3 scripts/download_data.py --norman --build    # + rebuild the Norman benchmark JSONs from it
python3 scripts/download_data.py --all --dry-run     # show what would happen without changing anything
```
The raw Norman matrix comes from Harvard Dataverse (doi:10.7910/DVN/Q2ZV3E, the GEARS copy) and is only needed if you want to
regenerate the two Norman benchmark files, which are already included. The script checks its SHA-256, refuses unsafe
archives, never leaves partial downloads behind, and needs about 2.6 GB of free disk space.

### Check your installation
```bash
python3 scripts/download_data.py                     # bundled data present (clone)
pytest                                               # everything that needs no external service (minutes); browser tests skip without Chromium
ruff check . && mypy                                 # lint and types
```

### Troubleshooting
- **Port already in use:** pick another with `--port 8090`.
- **"Permission denied" on files in `data/`:** they were created by the Docker container as root. The server now copes with
  this, but `sudo chown -R "$USER" data` makes them yours again (or run the container with `--user "$(id -u):$(id -g)"`).
- **Graph arrows or layout differ from older screenshots:** older screenshots were drawn by Graphviz; install it (see above) to get those.

### Launch the Web Server Directly
```bash
python3 -m grn_sim.web.server --port 8085                    # http://127.0.0.1:8085 (this machine only)
python3 -m grn_sim.web.server --host 0.0.0.0 --port 8085     # reachable from the network (the API has no authentication)
```
The server binds `127.0.0.1` by default (override with `--host` or `$HOST`; the Docker image sets `HOST=0.0.0.0`).
Browser requests from other origins are rejected with HTTP 403; set `GRN_CORS_ORIGIN=https://your.app` to allow one.
