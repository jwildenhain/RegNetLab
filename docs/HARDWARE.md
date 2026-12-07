# Hardware: what RegNetLab needs

Written 2026-12-07. **Measured** means a number from this repository's own runs on the machine below; **estimate** means a reasoned figure that was not measured. Read the two differently.

**Reference machine (all measured numbers):** AMD Threadripper 2990WX (32 cores, 64 threads), 125 GB RAM, NVIDIA RTX 5080 (16 GB), NVMe SSDs, Ubuntu, Docker. BLAS pinned to one thread, process pools of up to 16 workers.

## Three levels

| level | what you do with it | CPU | RAM | GPU | disk |
|---|---|---|---|---|---|
| **1. Studio and thesis-scale work** | the web studio, the Docker image, networks of up to about 250 genes, the archive, scoring, the job queue, all 25 algorithms | any 4-core x86-64 or ARM64 laptop (estimate) | 8 GB (estimate; the idle container uses 0.7 GB, measured) | none | 5 GB (image 2 GB, measured) plus the archive (about 1 GB, measured) |
| **2. Scale and Perturb-seq screens** | 500 to 2,000 genes, simulated single-cell screens, the Virtual Cell tab, the real-data downloads (Norman, Replogle, OmniPath) | 8 to 16 cores (more cores shorten GENIE3, GRNBoost, NIR, S2G, G2S and the voting ensembles, which use process pools) | 32 GB (estimate; at 500 genes every algorithm stays within about 1.5 GB above the process baseline, measured; CellBox is the largest) | none needed: the PyTorch version of CellBox and CPA-Lite runs on the CPU (a CPU build of PyTorch is enough) | 50 GB SSD |
| **3. CellGemma predicted knockdowns** | generating expression responses with Gemma-4-E4B (4-bit) | any (the model runs on the GPU) | 32 GB (estimate) | **NVIDIA GPU with 16 GB**: the reference runs used an RTX 5080 and batches of 8 generations; smaller cards need smaller batches (the queue script falls back from 8 to 6, 4, 2, 1 on an out-of-memory error) | about 25 GB for the model and decoder files (20 GB measured) plus 2 GB for the data sets |

The code runs without a GPU at levels 1 and 2. Only the CellGemma generations (level 3) need one; the analysis scripts that read their stored outputs run on a CPU.

## Measured run times (reference machine)

| job | time |
|---|---|
| any algorithm on a network of up to 16 genes | under 1 s |
| 25 algorithms at 500 genes | from instant to 28 s each (voting ensembles 25 to 29 s, GRNBoost 20 s) |
| 1,000 genes | NOTEARS about 5.9 min, voting ensembles about 4.7 min |
| 2,000 genes | voting ensemble 7,712 s (2.1 h), score vote 7,788 s, G2S 4,248 s, GRNBoost 1,350 s, GENIE3 485 s, NOTEARS 86 s |
| container qualification (24 checks, 70 networks added to the archive) | 3,749 s |
| CellGemma stress-regulator test, 81 generations of up to 8,192 tokens | 2 h 50 min on the RTX 5080 (16 GB) |

Where the cores matter: the process-pool algorithms scale with the core count, so a laptop with 8 cores will take roughly four to eight times longer than the 64-thread reference on those algorithms (estimate). The single-threaded ones (Pearson, FAST, mean difference, NetDeconv, DeepRIG) do not change.

## Recommendations

**Minimum (level 1).** A 4-core laptop with 8 GB RAM and 10 GB free disk runs the studio and everything up to a few hundred genes.

**Recommended workstation (levels 1 and 2).** 16 cores, 64 GB RAM, a 1 TB NVMe SSD. This runs the 500-gene screens and the 1,000-gene benchmark within minutes to an hour per algorithm and leaves room for the archive, backups and downloads.

**For CellGemma (level 3).** Add an NVIDIA GPU with 16 GB (an RTX 4080 or 5080 class card, or a 16 GB workstation card). 24 GB lets the batch stay at 8 with room to spare (estimate); 12 GB would force a small batch and longer runs (estimate). Budget about 3 h for 81 generations on a 16 GB card.

**Not recommended.** Running the 2,000-gene voting ensembles on fewer than 16 cores (hours per run); keeping the data directory on a network drive or a spinning disk (the archive is a SQLite file written during runs).

## Where to put it

The repository and its `data/` folder (22 GB of downloads, a 1 GB archive, backups) belong on a local SSD, outside any editor's or agent's session folder. On the reference machine the repository is `~/Source/RegNetLab`; the production container mounts `~/Source/RegNetLab/data` at `/app/data`.

## What was not measured

Memory above 500 genes, the run time on any machine other than the reference one, the VRAM peak of a CellGemma batch, and the performance on ARM or without AVX. The figures marked estimate are reasoned, not tested; test a smaller case on your machine before sizing a purchase.
