# Naming and rename plan

> Written 2026-12-06. The project owner first asked for "Inference of Regulatory Networks" (IoRN) and for further proposals, then **chose RegNetLab with the tagline "simulate, infer, score"**. **Update 2026-12-07: steps 1 to 3 are done** (GitHub repository renamed to `jwildenhain/RegNetLab`; distribution name `regnetlab` in `pyproject.toml` with `regnetlab` as a second command next to `grn-sim`). `grn-sim` was never published on PyPI, so no last release of the old name is needed. The PyPI name is reserved only when the first release is uploaded. The import package `grn_sim`, the environment variables and the Docker image keep their names (steps 4 to 6, optional).

## What is called what today

| thing | name now | where it matters |
|---|---|---|
| display name (README, wiki, papers, studio guide, title and header of the studio page) | **RegNetLab: simulate, infer, score** | text only |
| older display names | "IoRN" (*Inference of Regulatory Networks*), "GRN-Sim", "phpIoRN 2.0" | old docs, commit messages, some texts inside the studio and its exports, the 2006 paper (phpIoRN) |
| GitHub repository | `jwildenhain/gene-network-sim-inference` | every absolute link, the PyPI project URLs, CI badges, clones |
| distribution on PyPI / pip | `grn-sim` | `pip install`, `pyproject.toml` |
| import package | `grn_sim` (102 modules; 293 tracked files mention it) | every user script and test |
| command line | `grn-sim` (`web`, `perturbseq`, `sos-benchmark`, ...) | docs, scripts, Docker `CMD` |
| environment variables | `GRN_SIM_HOME`, `GRN_SIM_URL`, `GRN_SIM_DEVICE`, ... | Docker, tests, deployments |
| Docker image / container | `grn-sim-phpiorn`, container `grn-sim-phpiorn` | compose file, qualification reports, the production container |

## Decision (2026-12-06)

**RegNetLab**, tagline **simulate, infer, score**. The lineage to state in the README and in papers is *phpIoRN (2006) → IoRN → RegNetLab*, so that the 2006 citation and the thesis stay findable.
`regnetlab` and `regnet-lab` were free on PyPI on 2026-12-06 (not claimed: a name is only reserved by publishing a release), and GitHub has no repository of that name.

## Proposals considered

Availability was checked on 2026-12-06: a PyPI name is *free* when `https://pypi.org/pypi/<name>/json` answers 404; GitHub is the repository-name search (`gh api search/repositories`), which only shows that other projects use the name, not whether you could still take it under your own account.
Names are not trademark-checked.

| # | name | reads as | PyPI | GitHub (other projects) | for | against |
|---|---|---|---|---|---|---|
| 1 | **IoRN** (long form: *Inference of Regulatory Networks*) | the owner's first choice; keeps the acronym of the 2006 method and the studio | `iorn`, `iorn-sim`: free | 68 repositories have "iorn" in the name, mostly personal projects and typos of "iron"; none is about regulatory networks | continuity with the 2006 paper and the thesis; the studio and docs already say IoRN; short; the CLI could be `iorn` | the long form names only the inference part, not the simulator or the scoring; "ior" reads like a typo for "IOR" |
| 2 | **RegNetLab** | a lab for regulatory networks: simulate, infer, score | `regnetlab`, `regnet-lab`: free | none | says what it is and covers all three jobs; no history to explain | generic; no link to the 2006 paper |
| 3 | **KnownTruth** | the idea: benchmark methods on networks whose truth is known | `knowntruth`: free | none | memorable; states the one thing that distinguishes this software | says nothing about genes or networks; sounds like a data set |
| 4 | **PerturbSim** | simulation of perturbation experiments | `perturbsim`, `perturb-sim`: free | none | very clear for the simulator side and the Perturb-seq screens | drops inference and scoring, which are half of the work |
| 5 | **GRNBench** | benchmark of GRN inference | `grnbench`, `grn-bench`: free | 5 repositories (a DREAM4 sample, a data-cleaning project, ...) | instantly understood | crowded; "bench" suggests a fixed data set, not a simulator; easy to confuse with the others |
| 6 | **RegBench** | short for the same | `regbench`: free | 17 repositories (registries, regulatory text, histology) | short | crowded and about other things |

Names that are already taken on PyPI and were dropped: `netforge`, `truthnet`, `grnlab`.

**Recommendation at the time.** Keep IoRN with the tagline, or take RegNetLab as the cleanest descriptive alternative (free, neutral, covers all three jobs). The owner chose RegNetLab. Rows 5 and 6 were not recommended: they are crowded, and a benchmark name suggests a fixed data set.

## Rename plan

The display name was changed first because it costs nothing and breaks nothing. The rest is a migration with real consequences for anyone who has installed the package, so it is proposed in steps that can stop at any one of them. **Each step is a separate change and none has been made.**

| step | change | breaks | how to soften |
|---|---|---|---|
| 0 (done) | display name "RegNetLab: simulate, infer, score" in README, wiki, papers, studio guide and, with the UI review of 2026-12-06, the browser title and the header badge of the studio (`index.html`; ships with the next image) | nothing | this page |
| 1 | add the new CLI name as a second entry point (`regnetlab = "grn_sim.cli:main"`) and a Docker tag (`regnetlab:<version>`) next to the old ones; write new docs with the new names; replace the remaining old names inside the studio's texts and exports (the raw-data readme still says "GRN-Sim & phpIoRN 2.0") | nothing | the old names keep working |
| 2 | rename the GitHub repository (Settings, Repository name) | clones with the old URL still work (GitHub redirects the old URL for web pages and `git`); badges and absolute links keep working through the redirect, which ends if a new repository ever takes the old name | afterwards replace the old URL in the README, `pyproject.toml` `[project.urls]`, the papers and the wiki (4 tracked files name the old repository; the wiki sources and papers add more) |
| 3 | rename the PyPI distribution (new name `regnetlab` in `pyproject.toml`; publish a last `grn-sim` release that depends on the new name) | `pip install grn-sim` users | the last release of the old name installs the new one and warns |
| 4 | rename the import package `grn_sim` to the new name, leave a `grn_sim` shim that re-exports it and warns | user scripts and notebooks; 293 tracked files mention `grn_sim` (a mechanical search-and-replace; run the full test suite after it) | keep the shim for at least one minor release |
| 5 | rename the environment variables (`REGNETLAB_HOME`, ...) | deployments | read both, prefer the new one, warn on the old |
| 6 | rename the production container and image (`grn-sim-phpiorn`) | the qualification reports, the compose file and the rollback recipe that name the old container | tag the same image under both names; rename the container in a maintenance window, as in `docs/qualification/README.md` |

Steps 4 to 6 are optional: many projects keep the import name of an earlier era for years. Steps 0 to 2 are enough to present the project as RegNetLab.

Before step 2 or 3, choose the final name, because both are hard to undo cleanly (a PyPI name cannot be renamed, only abandoned).
