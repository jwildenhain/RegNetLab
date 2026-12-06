# Running the test suite

> Moved from the project README on 2026-12-06. The text is as it was, except that links now point at the repository on GitHub.

### Run Verification Test Suite
```bash
pytest                                  # unit, ODE, topology, MATLAB-equivalence, AtlasShift / Perturb-seq, server and in-process browser tests
pytest tests/test_playwright_full_app.py      # the whole studio in a headless browser (pip install -e ".[browser]" && playwright install chromium)
pytest -m live_server                   # tests that drive an already running studio (GRN_SIM_URL, default http://localhost:8085)
```
Tests never touch your own simulation archive: they use a temporary one (see `tests/conftest.py`).

---
