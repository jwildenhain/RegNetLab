# Qualification of the GRN-Sim (IoRN) container

`scripts/qualify_container.py` checks a running container in three stages, each check with an acceptance criterion, the measured value and PASS / FAIL:

| stage | question | what is checked |
|---|---|---|
| **IQ** installation | is the right thing installed? | image identity, installed package = the source of the commit (file hashes), Python / library versions, algorithm registry (25), port, volume, environment, health check, archive in the volume, the six tabs are served |
| **OQ** operation | does it do what it says? | all 15 page and API endpoints, 19 malformed requests are refused with 4xx (never a traceback), a 50-gene network from every simulator (4 kinetics engines x 8 topologies, the dynamics presets, the six Perturb-seq calibration presets) with all 25 algorithms each, the best algorithm beats the random ranking on every engine, downloads and exports (.msmt, .pert, .dot, .svg, the .h5ad zip, realism score), the five Tab 4 generators, the job queue (accept, 409 while busy, cancel, clear) |
| **PQ** performance | does it keep doing it, in reasonable time? | same seed gives the same network and the same best score, run time and memory at 50 genes, a soak of 24 generate+infer jobs, restart (archive rows unchanged, healthy again), an archived run loads after the restart |

The request was written "IQ, PQ and RQ"; I read RQ as OQ (operational qualification). This is a software check of one image on one machine, not a validated-system qualification (no change control,
no signatures, no independent reviewer).

## Result

Image `grn-sim-phpiorn:1.0.5-33403b5p1` (`sha256:ba67487c6cf9...`): the code of commit 33403b5 plus one text fix in `src/grn_sim/web/static/index.html` (Tab 2 said "12 algorithms", it runs the 25 selected ones),
run on 2026-12-06 in a new container with an empty data volume. **24 checks passed, 0 failed, 1 recorded (image identity)**, 3,696 s. The full table is [`1.0.5-33403b5p1.md`](1.0.5-33403b5p1.md) (JSON: `1.0.5-33403b5p1.json`);
per-run evidence (40 runs of the 50-gene sweep with every algorithm's run time and score, the Tab 4 requests) is in `1.0.5-33403b5p1_evidence/`.

Measured values worth keeping: best AUPR per run 0.04 to 0.85 against 0.03 to 0.15 for a random ranking, eight different algorithms win at least one of the 40 runs, all 25 algorithms on a 50-gene network in 14 to 120 s,
1.7 to 1.8 GB of memory including a 24-job soak, restart healthy after 17 s with all 76 networks and 1,327 algorithm rows still there.

The test suite shipped in the image (run by `docker build` unless `--build-arg RUN_TESTS=0`, and run again on the finished image pinned to 8 cores): **1,202 passed, 19 skipped, 0 failed** in 20 min 39 s. Skip reasons seen in the files I re-ran with `-rs` (9 of the 19): no CUDA GPU (2), `docs/*.md` not shipped in the image (6), `scanpy` not installed (1); the other 10 were not listed (the `scripts/`-dependent tests skip the same way). The Playwright browser tests are excluded from the image run (`--ignore-glob="*playwright*"`).

The 12 browser tests of the repository (`pytest -m live_server`, Playwright, `GRN_SIM_URL=<studio>`) were run against a second scratch container from the same image that held a **copy** of the 516-network archive:
**12 passed** in 3 min 4 s. Against a fresh empty studio, 10 of 12 passed and 2 failed for reasons of the test set-up, not the studio: `test_playwright_e2e` finishes by reading the archive file from disk (`DB_PATH`, or `docker cp` from a container named
`grn-sim-phpiorn` on port 8085) and `test_overall_stats_and_best15` expects the 45 curated runs of the production archive (15 per dynamics set; a new studio has 16). Set `DB_PATH` to the volume's archive and use a studio with a full archive.

## What the qualification found

- **Product:** one wrong text (Tab 2 header "Comparing 12 causal reverse-engineering algorithms"; the tab runs the selected algorithms, 25 are registered). Fixed in the image above; the source change is in `src/grn_sim/web/static/index.html` and is not committed yet.
  Seen and not changed: on the fresh, empty qualification studio Tab 5 said "24 inference algorithms, 1,656 evaluations" in its introduction and "25 Algorithms Evaluated" over its leaderboard. The text is not in the source; the page builds it from `/api/benchmark/overall_stats`. On the production archive (see Deployment) the same page reads "25 inference algorithms, 1,725 evaluated algorithmic runs" (69 networks x 25), so no text defect was found there; why the empty studio counted 24 was not investigated.
- **Test script (fixed):** four wrong expectations of my own, none a defect of the studio: the realism score of the start-up network answers 400 because the network oscillates (correct; the check now uses one oscillating and one responsive run), the .h5ad export is a zip that contains the HDF5 file (the button says so),
  the health check was read before the container had finished starting, and the report file name lost a dot (`with_suffix`).
- **After the run (2026-12-06, before shipping):** `ruff check .` flagged dead code in `scripts/qualify_container.py` (three unused variables, one f-string without placeholder, and a second, unused read of the same archived run in PQ-01); it was removed. No check, criterion or request that decides a PASS / FAIL was changed, but the script was compile-checked and linted, not re-run (a full run takes an hour), and `docs/qualification/1.0.5-33403b5p1.*` is the report of the script as it was before that cleanup. Scratch-directory paths in that report were replaced by `<scratch>`.
- Not seen in 40 runs x 25 algorithms: an algorithm that raised, returned NaN or an out-of-range score, or a request that answered 5xx.

## Not covered

- Networks above 50 genes (see `docs/results/` for the scale benchmarks), the real-data modes of Tab 1 beyond loading, the browser itself (the video shows the page, it does not assert on it), concurrent users, other CPU architectures, a GPU.
- Whether an algorithm is *right* on real data: this is what the CellGemma and benchmark pages are for. OQ-05 only requires the best algorithm to beat a random ranking on simulated data.
- The container runs as root (observation IQ-06); the production container does too.

## Deployment (2026-12-06)

The production container `grn-sim-phpiorn` (port 8085, bind mount `./data` -> `/app/data`, `--restart unless-stopped`) was replaced on 2026-12-06 by image `grn-sim-phpiorn:1.0.5-33403b5p1`, on the owner's instruction. Before the swap the queue was idle (0 queued, 0 running);
the container was stopped (it does not handle SIGTERM, so Docker killed it after the 60 s grace period, exit 137; the archive file had not changed since 2026-11-21), and the archive was copied to `data/backups/rgn_db.before-1.0.5-33403b5p1-swap-2026-12-06.sqlite` (SHA-256 identical to the live file).
After the swap: healthy within a few seconds, 516 networks and 12,900 algorithm rows as before (`/api/status`), 14 read-only endpoints answer 200 (an unknown route 404), an archived run loads, Tab 2 shows the corrected header, Tab 3 lists 45 curated rows, Tab 5 reads 25 algorithms / 1,725 evaluations, the queue shows 0 running / 0 queued.
The live browser tests were not run against production because they add runs to the archive. The container was started with:

```bash
docker run -d --name grn-sim-phpiorn --restart unless-stopped -p 8085:8080 -e HOST=0.0.0.0 -e PORT=8080 -v "$PWD/data:/app/data" grn-sim-phpiorn:1.0.5-33403b5p1
```

**Roll back:** `docker rm -f grn-sim-phpiorn && docker rename grn-sim-phpiorn-old-1.0.5 grn-sim-phpiorn && docker update --restart unless-stopped grn-sim-phpiorn && docker start grn-sim-phpiorn`. The stopped old container (image `grn-sim-phpiorn:1.0.5`, commit b96de0a, restart policy set to `no`) is kept for this. The tag `grn-sim-phpiorn:latest` was moved to the qualified image (same ID `ba67487c6cf9`) on the owner's instruction, so `docker compose up` and the `:latest` commands in the guides now give this version; to go back, `docker tag grn-sim-phpiorn:1.0.5 grn-sim-phpiorn:latest` as well.

## Run it again

```bash
docker run -d --name iorn-qual -p 8098:8080 -e HOST=0.0.0.0 -e PORT=8080 -v "$PWD/qual_data:/app/data" grn-sim-phpiorn:latest      # EMPTY volume
python scripts/qualify_container.py --container iorn-qual --url http://localhost:8098 --data-dir "$PWD/qual_data" \
    --source-dir <checkout of the commit the image should contain> --out docs/qualification/<tag> --stages iq,oq,pq --genes 50
```

Use a scratch container: the run adds about 70 networks to the archive and restarts the container (PQ-05). The script needs only the Python standard library and the docker CLI; the full run takes about an hour (OQ sweep 40 min).
