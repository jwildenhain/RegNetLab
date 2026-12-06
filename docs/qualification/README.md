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

### Image 1.0.5-34cc82c (the one to ship; run 2026-12-06 21:09)

Image `grn-sim-phpiorn:1.0.5-34cc82c` (`sha256:6473efeca239...`, 1.9 GB), built from commit 34cc82c with the UI-review fixes (Tab 5, leaderboard, archive, AIC chart, Step 6, downloads), the RegNetLab name and the corrected citations. Run in a new container with an empty data volume.
**24 checks passed, 0 failed, 1 recorded (image identity)**, 3,749 s. The full table is [`1.0.5-34cc82c.md`](1.0.5-34cc82c.md) (JSON: `1.0.5-34cc82c.json`); per-run evidence (the 40 runs of the 50-gene sweep, the Tab 4 requests) is in `1.0.5-34cc82c_evidence/`.

Measured values: best AUPR per run 0.042 to 0.852 against 0.032 to 0.147 for a random ranking, eight different algorithms win at least one of the 40 runs (atlasshift, causalgrn, cellbox, genie3, inspre, notears, sfinn, vote), the inference call for all 25 algorithms on a 50-gene network took 18 to 124 s over the 40 runs
(12.8 s of that is the algorithms' own time in the PQ-03 run), 1.66 to 1.72 GiB of memory including the 24-job soak, restart healthy after 32 s with all 76 networks and 1,327 algorithm rows still there. IQ-07: all 147 files of `src/grn_sim` of the commit are installed unchanged.

The test suite in the image build: **1,221 passed, 29 skipped, 0 failed**. The skips grew from 19 (previous image) because new tests read generated documents (`docs/results/*`, wiki, papers) that the image does not ship. The 21 browser tests of the repository
(`pytest -m live_server`, Playwright) were run against a scratch container of this image: **20 passed, 1 skipped** in 3 min. The `docs/` files that came in later commits (CellGemma CAR T / GPNMB analysis, matched simulation, TODO plan) do not change `src/`, so the image's code is that of the repository HEAD of this branch (IQ-07 compares against it).

The script `scripts/qualify_container.py` is the version cleaned of dead code after the first qualification (see below), so this run also covers that cleanup: no check, criterion or request was changed by it and the 24 checks gave the same verdicts.

### Image 1.0.5-33403b5p1 (the previous production image; run 2026-12-06 earlier)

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
  Seen then, changed later (see the UI review): on the fresh, empty qualification studio Tab 5 said "24 inference algorithms, 1,656 evaluations" in its introduction and "25 Algorithms Evaluated" over its leaderboard. The text is not in the source; the page builds it from `/api/benchmark/overall_stats`. On the production archive (see Deployment) the same page reads "25 inference algorithms, 1,725 evaluated algorithmic runs" (69 networks x 25), so no text defect was found there; the cause was found in the UI review below: a studio with an empty archive shows the bundled snapshot, which dated from before `llc_mean` (24 algorithms, 1,656 evaluations).
- **Test script (fixed):** four wrong expectations of my own, none a defect of the studio: the realism score of the start-up network answers 400 because the network oscillates (correct; the check now uses one oscillating and one responsive run), the .h5ad export is a zip that contains the HDF5 file (the button says so),
  the health check was read before the container had finished starting, and the report file name lost a dot (`with_suffix`).
- **After the run (2026-12-06, before shipping):** `ruff check .` flagged dead code in `scripts/qualify_container.py` (three unused variables, one f-string without placeholder, and a second, unused read of the same archived run in PQ-01); it was removed. No check, criterion or request that decides a PASS / FAIL was changed, but the script was compile-checked and linted, not re-run (a full run takes an hour), and `docs/qualification/1.0.5-33403b5p1.*` is the report of the script as it was before that cleanup. Scratch-directory paths in that report were replaced by `<scratch>`.
- Not seen in 40 runs x 25 algorithms: an algorithm that raised, returned NaN or an out-of-range score, or a request that answered 5xx.

## UI review (2026-12-06)

**Why.** IQ / OQ / PQ above check the server: files, endpoints, exports, jobs, determinism. The page was covered by the repository's browser tests and by a recorded video, which shows the page and asserts nothing. Nobody had operated every control of the six tabs or looked at every screenshot, so the claim "everything works and the pictures have no artefacts" had no evidence behind it. This review supplies it, with the limits stated below.

**Method.** `scripts/review_studio_ui.py` drives the studio in Chromium (1500 x 1000, light theme, fresh profile) and operates every button, tab, step pill, toggle, checkbox (all 25 algorithms singly), slider (minimum, maximum, one mid value), seed field, the options of the selectors (of long lists such as genes only the first few and the last), the archive search, filters, page sizes and pager, the detail views, the downloads (the first eight links of the archive are requested and must answer 200 with more than 10 bytes), the job queue, the five real-data sets of Tab 2 (loaded and inferred) and the 25 per-algorithm views. After each action it records console errors, failed requests, dialogs and a scan for visible artefacts; the scan list and the meaning of ok / CHECK / FAIL are in [`ui_review_2026-12-06.md`](ui_review_2026-12-06.md), which also lists all 430 actions with their result. It ran on a scratch container from the qualified image with the working tree's `index.html`, `server.py` and bundled sweep file mounted over it (production on port 8085 was not touched).
Eight passes were run; after each one I fixed what it, or my looking at its pictures, showed and started again from the beginning (the 8th pass is the one reported below).

**Result of the last pass (run 8): 430 actions, 430 ok, 0 CHECK, 0 FAIL** (Tab 1: 140, Tab 2: 55, Tab 3: 58, Tab 4: 139, Tab 5: 29, Tab 6: 9). Earlier passes: the 4th flagged 134 rows (all in Tab 4), the 5th 26 (a blank canvas and one intended refusal) plus 2 failures of the script, the 6th had 4 failures that were mistakes of the script (see below), the 7th (Tabs 3 and 4 again) and the 8th none.

**What it found in the studio** (the fixes are in `src/grn_sim/web/static/index.html`, `server.py` and `overall_statistics_sweep.json`, uncommitted; the defects are in the image of the Deployment section below, so production still has them until a new image ships, except the row marked otherwise):

| where | defect | fix | test |
|---|---|---|---|
| Tab 5 | the standing labels of the leaderboard were chosen by rank for an earlier, shorter sweep: AtlasShift was called "Consensus Ensemble", RidgeCV "Null Baseline" | the label of each row comes from the sweep file | `test_the_leaderboard_shows_all_columns_and_each_standing_label_belongs_to_its_row` |
| Tab 5 | the 13-column leaderboard was 1,672 px wide in a 1,418 px panel: the standing column and the runtime header were cut off | headers wrap, the table fits | same |
| Tab 5 | tiles and banner quoted fixed numbers of an older sweep; the bundled snapshot (what a studio with an empty archive shows) had 24 algorithms and 1,656 evaluations, the cause of the "24 algorithms" seen on the empty qualification studio | tiles are read from the leaderboard, snapshot regenerated: 69 networks x 25 algorithms = 1,725 evaluations | `tests/test_bundled_sweep_snapshot.py`, `test_playwright_overall_stats_and_best15.py` |
| Tab 1, Step 6 | the S2G / G2S AIC cost profile was drawn as one vertical stroke at the left edge: the chart's axis started at 0 and the cost of a good fit is negative | the axis keeps negative ranges (expression plots, which start at 0, are unchanged) | `test_the_aic_profile_is_drawn_across_the_whole_plot_although_its_values_are_negative` |
| Tab 1, Step 6 | the comparison table (8 columns) was 866 px wide in 620 px, F1 and Total errors out of sight | headers wrap, cells are tighter (it fits at 1,500 px; at 1,280 px it still scrolls sideways) | `test_the_step6_comparison_table_fits_its_panel` |
| Tab 1 | after Simulate Only, Fit ODE or opening an archived run, Step 6 still showed the previous network's algorithms and metrics | the views are emptied, say "not run on this network yet" (also the two canvases) | `test_step6_is_emptied_when_a_new_network_replaces_the_inferred_one` |
| Tab 1 | the Step 3 badge showed "0 Edges" during a mode switch | no longer passes through 0 | `test_a_mode_switch_never_says_zero_edges_for_a_network_that_has_edges` |
| Tab 1 and others | headings made of text and a `<span>` inside a flex label fell apart into separate lines ("(", "25", "Algorithms)"): the Step 5 heading, the Tab 5 leaderboard title and several panel titles | one flex item per sentence | `test_step5_heading_is_one_sentence_and_every_button_is_inside_its_panel` |
| Tab 1 | the busy indicator covered the header; a chart's x label was clipped; the VCC paradigm badge and several badges wrapped | repositioned, clamped, no-wrap | scan of the review script |
| Tab 3 | the action buttons of the wide table were scrolled out of sight; the last cell had `display: flex` (it broke the row's borders); every row was 113 px high because run ids, dates and links wrapped; "Rows per page" was squeezed into three lines | sticky Actions column, a real table cell, one line per run (41 px), label on one line | `test_the_archive_actions_stay_in_view_beside_the_wide_table` |
| Tab 3 | the algorithm selector of the detail view silently did nothing for algorithms the run has no result for (a sweep run stores 18 of 25) | those options are disabled with a note | `test_playwright_overall_stats_and_best15.py` (assertion updated) |
| Tab 3 / downloads | `.msmt` and `.pert` of an archived sweep run were empty files | rebuilt from the stored matrices; 404 if there is nothing | `test_run_downloads_are_never_empty_files`, `tests/test_web_server_hardening.py` |
| Tab 3 / Tab 1 | Resolve after opening an archived run failed | an archived run carries its measurements into the studio | `tests/test_resolve_after_open_archived_run.py` (6 tests) |
| Tab 4, Tab 1 | *(introduced and fixed during the review; not in the production image)* the fix for Resolve gave a network opened from the archive an experiment object that holds only its measurements; the Perturb-seq export, realism report, trajectory and gene-profile code took it for a simulation and answered HTTP 500 | these four need a simulated network and refuse the archived one with HTTP 404 and the reason, which the page shows | `tests/test_web_server_hardening.py`, `tests/test_resolve_after_open_archived_run.py` |
| all tabs | tab title and header said "GRN-Sim" | "RegNetLab" (display name only) | `test_the_page_calls_itself_regnetlab` |

**What it found in my own tests and scripts** (not studio defects): the review script itself needed eleven corrections (a wrong theme assertion, buttons named by their aria-labels, a click that returned before the page showed busy so a screenshot caught "Resolving... 1 s", a pager walked in an order that disables the next button, a "simulated" network that oscillated and was rightly refused, a wait that always passed). Two browser tests of the repository failed on a freshly started studio (`test_playwright_e2e.py` read the archive file from disk, `test_playwright_overall_stats_and_best15.py` needs 45 curated runs): the first now asks the studio when the file is not readable, the second skips on a studio without the 45 runs. My fix of the first one had a bug (`urllib` imported again inside the function, `UnboundLocalError`) that `ruff check .` caught; the test was fixed and run again.

**Tests after the fixes.** Live browser suite (`pytest -m live_server`, 21 tests, against two scratch containers: the archive-dependent test against the copy of the archive, the rest against an empty one): 21 passed. Files that touch the changed server code (web hardening, archive, jobs, Perturb-seq, docs; host Python 3.9): 276 passed, 1 skipped. `ruff check .`: clean. The full 1,400-test suite and the image build were **not** re-run after these changes.

**Pictures.** `docs/screenshots/studio/` has one light and one dark picture per tab (and the full page of Tab 1), taken by `scripts/capture_doc_screenshots.py` after the page was idle; I looked at each at full size and the review of them found the AIC chart, the clipped comparison table, the 113 px rows and the pager label above. The review's own screenshots (about 100 per pass) are not kept in the repository: those of the first passes were looked at as contact sheets of most tabs and at full size where something looked wrong; the last pass's were not looked at one by one, its evidence is the event log and the scan. The tour video was recorded again on the final page (`docs/tour/regnetlab_studio_tour_*.mp4`, git-ignored).

**What this does not show.** A script can find what it can see: it does not know whether a plot is *right* (the numbers on a chart, the layout of a graph, the colour of an edge), and it cannot tell that a label is badly worded or two words wrap in an ugly place; four of the defects above (the AIC axis, the clipped comparison table, the 113 px rows, the pager label) were found by looking at the pictures, not by the scan. The scan was not extended to catch them: a table that scrolls sideways or a label that wraps is legitimate elsewhere, so a rule would have flagged correct pages; regression tests pin each of these instead. The control-by-control pass used one theme, one window size (1500 x 1000) and one 16-gene network; at 1,280 px the Step 6 comparison table still scrolls sideways (559 px of table in 488 px); mobile and tablet layouts, other browsers, the keyboard and screen-reader paths were not reviewed. The dark theme was looked at in one picture per tab and the full page of Tab 1, not control by control. Tab 4's 1,000 stored simulations and Tab 5's sweep are bundled data: the review checks that they are shown, not that they are correct.

## Not covered

- Networks above 50 genes (see `docs/results/` for the scale benchmarks), the real-data modes of Tab 1 beyond loading, concurrent users, other CPU architectures, a GPU. The browser side is covered by the UI review above, with its limits (one window size, one theme control by control, no mobile layout).
- Whether an algorithm is *right* on real data: this is what the CellGemma and benchmark pages are for. OQ-05 only requires the best algorithm to beat a random ranking on simulated data.
- The container runs as root (observation IQ-06); the production container does too.

## Deployment (2026-12-06, second swap: image 1.0.5-34cc82c)

Later the same day the production container was replaced again, by image `grn-sim-phpiorn:1.0.5-34cc82c` (the qualified image above), on the owner's instruction. The queue was idle (0 queued, 0 running); the archive was copied to `data/backups/rgn_db.before-1.0.5-34cc82c-swap-2026-12-06.sqlite` (SHA-256 `cf242bf7...`, identical to the live file, which had not changed since 2026-11-21); the old container was stopped (exit 137 after the grace period), renamed `grn-sim-phpiorn-old-1.0.5-33403b5p1` and its restart policy set to `no`.
After the swap: healthy after about 24 s, 516 networks and 12,900 algorithm rows unchanged (`/api/status`), the archive file's hash unchanged, `/`, `/api/status`, `/api/algorithms`, `/api/history`, `/api/jobs` and `/api/benchmark/overall_stats` answer 200, the page title is "RegNetLab", 25 algorithms, Tab 5 reads 25 algorithms / 1,725 evaluations (69 sweep networks), the queue shows 0 running / 0 queued. The browser tests were not run against production because they add runs to the archive. `grn-sim-phpiorn:latest` now points to the same image (ID `6473efeca239`). Started with the command below (same as the first swap, other tag):

```bash
docker run -d --name grn-sim-phpiorn --restart unless-stopped -p 8085:8080 -e HOST=0.0.0.0 -e PORT=8080 -v "$PWD/data:/app/data" grn-sim-phpiorn:1.0.5-34cc82c
```

**Roll back to 1.0.5-33403b5p1:** `docker rm -f grn-sim-phpiorn && docker rename grn-sim-phpiorn-old-1.0.5-33403b5p1 grn-sim-phpiorn && docker update --restart unless-stopped grn-sim-phpiorn && docker start grn-sim-phpiorn && docker tag grn-sim-phpiorn:1.0.5-33403b5p1 grn-sim-phpiorn:latest`. The archive is not changed by either image's start-up; the backup above is only needed if a run was added in between and has to be undone.

### Deployment of 2026-12-06, first swap (image 1.0.5-33403b5p1)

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
