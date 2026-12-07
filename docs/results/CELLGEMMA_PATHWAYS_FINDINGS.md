# CellGemma and the 25 inference algorithms on four signalling pathways: findings

Written 2026-12-06 from the files in `docs/results/` (each number below is in `cellgemma_pathways.md`, `cellgemma_drugs.md`, `cellgemma_triggered_genes.md` or
`cellgemma_gene_selection.md`; the page `cellgemma_pathways.html` shows the graphs). Nothing here was fitted to make a result look better; where a result is weak it is said.
Literature statements (Replogle 2022, Nadig 2025 and others) come from a deep-research report that was not checked against the papers; they are context, not results.

## Question

Does CellGemma (Gemma-4-E4B with per-dataset expression decoders, 4-bit, 8,192 generated tokens) predict the response to knocking down, or drugging, the genes of a
signalling pathway well enough for the 25 reverse-engineering algorithms of GRN-Sim to recover the pathway's known interactions (OmniPath edges between the set's genes)?

## What was run

| item | amount |
|---|---|
| pathway sets (genes) | tRNA synthetases / integrated stress response (29), NF-κB (59), DNA damage response and repair (117), JAK-STAT (54); 229 unique genes |
| CellGemma knockdowns | one predicted knockdown per gene, K562 decoder and K562 control cell, 391 generations (23 to 69 per set hit the token limit); plus symbol-only prompts (no knowledge-graph text) and shuffled-partner prompts as controls |
| measured reference | Replogle K562 essential-gene CRISPRi pseudobulk (2,057 knockdowns, 8,563 genes, 109 non-targeting rows): tRNA 29 genes, DDR 37, JAK-STAT 9, NF-κB 5 have a measured knockdown |
| drugs | 39 small molecules with a target in the sets (`examples/cellgemma_pathways/pathway_drugs.tsv`), name + SMILES + 0.5 µM, A549 control cell with the tahoe decoder and K562 control cell with the CRISPRi decoder |
| algorithms | all 25 registered, fitted on the square knockdown x response matrix (or, for drugs, as a partial screen); CellBox and CPA-Lite averaged over 20 seeds; scored by AUROC, AUPR / prevalence ("AUPR x", 1 = chance) and hits among the top-k pairs against OmniPath; the reference for "better than luck" is the best of 25 random rankings |
| controls | label-shuffled predictions, best-of-25-random null, degree-matched drug-target label shuffles (10 per source), random equal-size gene subsets |

## Results

**1. The algorithms barely beat chance on CellGemma data, and no better on measured data.** The median of the 22 non-baseline algorithms scores 0.95 to 1.06 x chance on the
CellGemma knockdowns (best algorithm 1.14 to 1.51 x) and 1.0 to 1.5 x on the Replogle measurements (best 1.4 to 2.2 x); the 95th percentile of the best-of-25-random
ranking is 1.1 to 2.7 x. Median AUROC is 0.46 to 0.55. In 6 of the 15 set / source combinations at least one algorithm clears the random bar, by 0.01 to 0.3 x. No algorithm leads
consistently (`vote`, `score_vote`, `s2g` and `sfinn` are highest on average, `cpa_lite` has the most single best values and the lowest median).

**2. CellGemma's knockdown profiles are mostly generic.** Raw profiles resemble the measured ones (within-set Spearman 0.60 for tRNA against 0.54 for label-shuffled
predictions, p 0.019), but that similarity is the shared stress / growth response. After centring each response on the mean of its kind, the gene-specific part is small:
mean agreement 0.08 for tRNA (Wilcoxon p 0.26) and 0.04 for DDR (p 0.09); retrieving a gene's own measured profile among its set gives a normalised rank of 0.43 and 0.46 (0.5 = chance;
Wilcoxon p 0.27 and 0.37). The earlier permutation test on tRNA retrieval (rank 0.40, p 0.001) and this Wilcoxon test of the per-gene ranks disagree; the ranks of one set are not independent, so I
take the tRNA signal as real but weak. Symbol-only prompts retrieve as well as prompts with the knowledge-graph text for tRNA, while shuffled partners remove it (rank 0.51).
Part of the prompt circularity is known: STRING partner sentences name 247 of 812 tRNA gene pairs.

**3. Choosing other genes or cell lines does not help.** Subsets chosen beforehand (strongly triggered in the measured screen, own gene lowered, no token limit hit, less generic)
were compared with random subsets of the same size, for tRNA (28 genes) and DDR (37); NF-κB and JAK-STAT have too few measured knockdowns. None improves agreement, retrieval or edge recovery
beyond what random subsets give, except tRNA "strongly triggered" (24 of 28 genes; retrieval p 0.048, agreement p 0.06), which is about one hit in 36 tests where two are expected by chance. Knockdown cell line is
fixed: the model ships control cells only for A549 (drugs) and K562.

**4. Which genes are well triggered (measured).** A knockdown is "triggered" when it moves more genes at |z| >= 5 than 99 % of the non-targeting rows (41 genes). tRNA: 25 of 29;
DDR: 11 of 37 measured; JAK-STAT 3 of 9; NF-κB 2 of 5; CAR T 1 of 3; GPNMB 1 of 1. Only the tRNA set has a usable measured reference; the size of CellGemma's response does not follow the
measured strength (Spearman 0.07 over 28 tRNA knockdowns). NF-κB, JAK-STAT, CAR T and GPNMB cannot be tested in K562 essential data.

**5. Drugs do not behave like knocking down their targets.** For each drug, the predicted response over the pathway genes was compared with the knockdown profile of every candidate gene (target genes
left out): normalised rank of the target 0.34 / 0.48 / 0.57 / 0.46 (tRNA / NF-κB / DDR / JAK-STAT, A549) and 0.33 / 0.55 / 0.59 / 0.36 (K562 decoder), all at chance (p 0.19 to 0.92). The same drug in A549 and K562
is no more alike than two different drugs (centred rho 0.059 against 0.060; median rank of the matching drug 20 of 39). Graphs built from drug responses as partial screens (algorithms fitted on the drugged genes' responses; only pairs with a drugged regulator are ranked) do not beat shuffles of the target labels.
The shuffles move each drug to a random other gene of the pathway with a similar number of OmniPath targets (degree-matched, 10 shuffles per source); real and shuffled runs use the same 22 non-baseline algorithms,
best one taken. Best AUPR x with the real targets against the mean (max) of the shuffles: A549 tRNA 4.65 vs 3.98 (5.24; only 3 drugged genes), NF-κB 1.29 vs 1.37 (1.45), DDR 1.45 vs 1.63 (2.09), JAK-STAT 1.40 vs 1.21 (1.36);
K562 decoder tRNA 2.52 vs 3.99 (5.09), NF-κB 1.46 vs 1.13 (1.27), DDR 1.45 vs 1.45 (1.68), JAK-STAT 1.25 vs 1.14 (1.23). The real labels are above all ten shuffles in three of eight cases
(K562 NF-κB by 0.19, A549 JAK-STAT by 0.04, K562 JAK-STAT by 0.02) and below the shuffle mean in three; with ten shuffles the smallest possible p is 1/11 and about one of eight would be expected by luck at that level, so this is a
weak hint at best, not a result. Hits among the top-k pairs are large for DDR in A549 (40 against 17.6 expected by a random ranking) but this is connectivity: the shuffled targets give 2.10 times their (lower) expected hits against 2.27 for the real ones
(4 of 10 shuffles at least as good). The earlier statement that hits were "above chance (p 0.003 to 0.02)" and "disappear against the shuffle" is therefore correct for DDR, NF-κB A549, and tRNA; K562 NF-κB (1.75 against 1.23, 0 of 10 shuffles)
and A549 JAK-STAT (1.56 against 1.31, 1 of 10) are the two cases where the real targets do better than the shuffles. Per-source numbers: `cellgemma_drugs.md`. Re-running the analysis moved the best AUPR by up to 0.03 (random tie-breaking and shuffle draws).

**6. The same algorithms do far better on our simulations.** AUPR as a multiple of chance, 22 algorithms: simulated curated CAR T / GPNMB networks (31 to 47 genes, full knockdown screens, 100 cells) median 6.9 to 7.8 x, best 11.7 to 15.9 x;
simulated modular networks 5.3 x (100 genes) and 13.6 x (250 genes) median, best 9.0 x and 27.2 x; 17 to 22 of 22 algorithms above 3 x. On the pathway data none reaches 3 x except the 3-drugged-gene tRNA sources.
Reasons (inferred, not tested): in the simulations every true edge moves expression, every gene is perturbed, signs are right, no hidden regulators; OmniPath edges are mostly protein-level and incomplete, and a knockdown of an
essential gene triggers a shared response. The measured Replogle data score as poorly as CellGemma, so most of the gap is the data and the reference, not CellGemma. The matched test (simulating these OmniPath topologies in GRN-Sim and scoring against the same edges) is result 8: it holds for tRNA and DDR, not for NF-κB and JAK-STAT.

**7. CAR T and GPNMB (analysed 2026-12-06; `cellgemma_cart_gpnmb.md` / `.json`, `scripts/cellgemma_cart_gpnmb.py`): the algorithms recover the curated edges only as well as the controls do.**
The 66 knockdowns of the union of the two curated networks (29 genes of `gpnmb_thyroid`, 42 of `car_t_signaling` that CellGemma's K562 panel has; PTEN, ID3, ZAP70, TNF and the protein-level nodes are not in the matrices) were run with the
knowledge-graph prompt and with shuffled partners (the control). Each algorithm was scored against the curated `supported` and `extended` edges (53 and 60 edges for GPNMB, 84 and 100 for CAR T) and against the OmniPath edges between the same genes (125 and 236).
Lift is AUPR over the share of true pairs, as in results 1 to 6; on networks this small a random ranking scores slightly above 1 (1.03 to 1.13, the mean of 2,000 label permutations), so every lift is read against that and a permutation p. The scoring route was
checked on a simulated screen of the same network: the 14 algorithms tried give the same AUPR through this script and through `benchmark_cellgemma_cases.py`.
- **Weak.** Median lift of the 22 non-baseline algorithms with the knowledge-graph prompt: GPNMB 1.08 (supported), 1.14 (extended), 1.07 (OmniPath); CAR T 1.25, 1.18, 1.19; chance 1.03 to 1.11. The best algorithm per row reaches 1.30 to 2.02 x (fast, sfinn, inspre, llc_mean; p 0.006 to 0.033),
  but the best of 22 algorithms is expected to have p near 0.03 when nothing is there, and these p values are not corrected. The pair-agnostic `gene_features` baseline (hubness only) scores 1.70, 1.62 and 1.38 x on GPNMB, as high as the best algorithm (1.65, 1.68, 1.30).
- **The knowledge-graph prompt does not help.** Shuffled partners score the same or better: median lift GPNMB 1.28, 1.27, 1.24 (the knowledge-graph prompt is better for only 5, 6 and 2 of 22 algorithms) and CAR T 1.16, 1.13, 1.19 (better for 14, 14 and 10 of 22; mean difference +0.05, +0.02, 0.00).
  Algorithms with p < 0.05: 16 of 132 tests with the knowledge-graph prompt and 24 of 132 with shuffled partners (about 6.6 expected in each by chance).
- **The simulations are far better.** On the same curated networks with simulated knockdown screens the 22 algorithms reach a median 6.9 to 7.8 x and a best 11.7 to 15.9 x (result 6): five to seven times the lift on CellGemma's predictions. For these two networks the matched test of result 6 therefore exists: the same edges, simulated, are recovered at 7 x, so the curated reference is not what limits the score on CellGemma's matrices; what differs is the data (predicted knockdowns of one K562 cell, mostly without a lowered own gene). It does not say whether the model or the choice of K562 is responsible: no measured data exist for these genes in a T cell or thyroid line here.
- **What the predictions look like.** The knocked-down gene is listed as lowered in 6 of 66 generations (3 with shuffled partners) and its predicted response is negative in 8 (7); 26 (21) generations hit the 8,192-token limit; the predicted changes with and without the partner sentences correlate 0.18 (GPNMB) and 0.46 (CAR T).
  The algorithms are fitted with the own-gene response as the perturbation strength, which here is mostly not a knockdown, so methods that use it as the perturbation strength may be poorly conditioned on these matrices; this was not tested.
- **Limits specific to this analysis.** K562 is neither a thyroid carcinoma cell nor a T cell, and the curated edges describe those cells; one cell per prompt; the curated edge tables were revised with OmniPath, so the two references are not independent; signs are not scored; the rows of one network (three references, two prompts) share predictions and algorithms, so they are not independent tests.

**8. Matched simulation of the four OmniPath topologies (2026-12-06; `cellgemma_pathways_matched_simulation.md` / `.json`, `scripts/cellgemma_pathway_matched_simulation.py`).**
Each set's OmniPath edges between the genes of its CellGemma source (OmniPath signs; edges without a sign simulated as activating) became a network with the simulator's anchored Hill kinetics, a 100-cell-per-knockdown screen was simulated (3 seeds)
and the 25 algorithms were scored against the same edges with the same lift definition as results 1 to 7. Median lift of the 22 non-baseline algorithms (best in brackets), simulated against CellGemma against measured Replogle:
tRNA 5.7 x (15.0) against 0.95 x against 1.01 x; DDR 4.1 x (6.9) against 1.06 x against 1.18 x; NF-κB 1.03 x (1.8) against 1.01 x (not measured); JAK-STAT 0.98 x (1.1) against 1.03 x against 1.50 x.
- **tRNA and DDR:** 19 of 22 and 17 of 22 algorithms score at least 3 x on the simulated screens. The topology is recoverable when the data are generated by it, so the roughly 1 x on CellGemma's predictions and on the measured screen is a property of the data
  (or of the reference edges, which are mostly protein-level and need not move transcripts), not of the graph and not of the algorithms. This confirms the explanation given in result 6 for these two sets.
- **NF-κB and JAK-STAT:** no algorithm reaches 3 x even on simulated data. The OmniPath graphs are dense (635 edges among 59 genes, 688 among 54; 19 % and 24 % of all ordered pairs, so a perfect ranking scores at most 5.4 x and 4.2 x) and full of feedback, so the
  response to a knockdown reaches almost every gene and the direct edges cannot be told from the indirect ones. These two sets **cannot test CellGemma or the algorithms by edge recovery**; their ~1 x on CellGemma's and the measured data says nothing about either.
- **Limits.** Generic kinetics, 100 cells per knockdown and the simulator's knockdown efficiency, not those of the measured screen; edges without a recorded sign simulated as activating; signalling edges (protein-level) simulated as transcriptional regulation, which is the most generous reading of them.
  The simulation separates the topology from the data; it does not separate the data from the reference edges (a poor match between OmniPath and what moves transcripts looks the same as poor predictions).

9. **Stress-response regulators and their targets (regulon-style test, 2026-12-07): no recovery, CellGemma at chance.** Design, selection rule and decision rule were written down before the generation (`docs/TODO.md`, `examples/cellgemma_stress_regulators/`).
   Nine regulators (ATF4, DDIT3, ATF3, ATF6, XBP1, TP53, NFE2L2, FOXO3, CEBPB; HSF1 dropped, not in CellGemma's K562 panel) were knocked down in the K562 decoder, 3 control cells each, with the knowledge-graph prompt, the bare symbol and shuffled partners (81 generations, 2 h 50 min on the RTX 5080);
   150 of their OmniPath targets were only read, and the 25 algorithms were scored on the 9 x 150 regulator-to-target pairs (327 signed edges, 24 % of pairs, best possible lift 4.1; `docs/results/cellgemma_stress_regulons.md`).
   - **Median lift of the 22 algorithms: 1.04 x on the knowledge-graph prompt (AUROC 0.51), 1.03 x on the bare symbol, 1.02 x on shuffled partners; chance 1.00 x.** The best algorithm reaches 1.13 x (`nir`), as much as a random ranking can by luck (`by_chance`: 1.11 x, p 0.03). 2 of 22 algorithms have p < 0.05 on the knowledge-graph prompt, 0 on the symbol, 4 on shuffled partners.
   - **The prompt adds nothing:** paired over the 22 algorithms, knowledge-graph minus symbol is +0.012 lift units (p 0.12), minus shuffled partners +0.006 (p 0.30).
   - **Removing the shared response does not rescue it:** with the mean over the nine knockdowns removed the median is 1.07 x, with the first principal component removed 1.04 x. One of the six paired comparisons is below 0.05 (centred, against the symbol: +0.040, p 0.0006), a difference of 0.04 lift units, and the knowledge-graph prompt is not above shuffled partners in the same variant (p 0.18); not corrected for six comparisons.
   - **The graph itself is recoverable:** the same 327-edge graph simulated as a partial screen gives a median of 3.1 x (best 3.7 x), as the matched simulations of tRNA and DDR did (result 8). The failure is in CellGemma's predictions, not in the algorithms or the reference.
   - **Decision rule: no recovery** (success needed a median of 3 x and a paired p < 0.05 above both controls; the partial outcome needed CellGemma between 1.5 x and 3 x).
   - **Limits.** The regulators' own knockdown is mostly absent from the predictions: the model listed the regulator as lowered in 1 of 27 knowledge-graph generations (4 and 6 of 27 for the controls), the predicted own response was negative in 4, 7 and 5 of 27, so the own entry was set to the typical response of the regulators it did lower in 7, 6 and 7 of 9 (the rule written beforehand);
     13, 15 and 10 of 27 generations hit the 8,192-token limit; only 3 cells per regulator, averaged; one reference (OmniPath TF-target edges, signed, not cell-type specific); K562 without stress, so the regulators may not be active. The test cannot say that CellGemma knows nothing about stress regulators, only that the edges recovered from 3 averaged cells are at chance.

10. **Edge level: what the re-engineering recovered, pathway by pathway, and whether any edges or subsets of edges were well predicted (2026-12-07; `cellgemma_edge_recovery.md` / `.json`, `scripts/cellgemma_edge_recovery.py`).**
   The 22 non-baseline algorithms were refitted on every stored knockdown matrix (CellGemma and measured, four sets) and combined into a consensus (mean percentile per pair); p values permute the gene identities of the OmniPath edges (2,000 draws); the subsets were fixed before the run (46 tests, Bonferroni p < 0.0011).
   - **Overall (consensus lift against chance, 1 = chance):** tRNA 0.92 (CellGemma) and 0.86 (measured); NF-κB 0.96; DDR 1.22 (p 0.07) on CellGemma and **1.47 (p 0.02, AUROC 0.596, p 0.010) on the measured screen**; JAK-STAT 1.04 and 1.46 (8 measured genes, p 0.26). The hubness-only baseline scores 0.85 to 1.18, so the DDR numbers are only a little above what gene activity alone gives (CellGemma 1.16, measured 1.18). From the other analyses: stress regulators 1.04 x (result 9), CAR T 1.25 x and GPNMB 1.08 x, curated supported edges (result 7), none above its controls.
   - **True edges in the top 5 % of pairs by consensus:** tRNA 1 of 34 (CellGemma) and 0 of 35 (measured), NF-κB 33 of 635, DDR 38 of 570 (CellGemma) and 4 of 92 (measured), JAK-STAT 41 of 688 and 1 of 12. Chance gives 1.7, 1.8, 31.6, 28.4, 4.7, 34.6 and 0.6; the 95th percentile of the null is 5, 5, 45, 43, 8, 47 and 2. **No set recovers more true edges in the top 5 % than the null's 95th percentile.**
   - **Individual edges.** The best-ranked true edges are listed in section 4 of the page. The ones that stand out are in dense, well-known complexes (CellGemma: PRKDC to XRCC5, ATM to PRKDC, RAD18 to PCNA, CHEK2 to BRCA2; RELB to BCL3, MAP3K7 to NFKB1; measured DDR: RPA2 to CHEK1, BRIP1 to TOPBP1, ATR to XRCC2). They are not more numerous than chance gives, and in NF-κB and DDR 58 % and 60 % of the recovered edges were named in the prompt's STRING sentences against 43 % and 47 % of all true edges, so the prompt text, not the knockdown, may be what places them. In tRNA 88 % of the true edges are named in the prompt and none of the recovered ones.
   - **Subsets.** Three subsets pass the Bonferroni bar, all in DDR on CellGemma's matrix and all broad (thousands of pairs): regulators whose own gene was not listed as lowered (lift 1.31, p 0.001), regulators without a strong measured own knockdown (1.30, p 0.0005) and **targets that are measured in the K562 screen (1.53, p 0.0005; hubness-only baseline 1.29 in the same subset)**. On the measured DDR matrix the same subset is also elevated (1.47, p 0.005, not Bonferroni; there it is nearly all of the pairs). Reading: DDR edges whose target is a gene expressed in K562 are ranked about 1.5 times better than random and 1.2 times better than hubness alone; this is a weak, broad signal, not a list of well-predicted edges, and the two "regulator" subsets are simply the larger part of the pairs (their lifts, 1.30 and 1.31, are close to the overall 1.22). No subset in tRNA, NF-κB or JAK-STAT passes. JAK-STAT regulators with a strong measured own knockdown reach 1.70 (p 0.027, 30 true edges), exploratory.
   - **Kinds of edge.** Transcription-factor target edges are not recovered more often than signalling edges, activating not more than inhibiting, edges with three or more OmniPath sources not more than the rest (section 3 of the page; all within the null's range).
   - **Limits.** OmniPath is the only truth; the consensus is not independent of the algorithms' shared inputs, and there is one control cell per knockdown, so there is no replicate; p values are against a gene-identity permutation. Stress-regulator, CAR T and GPNMB screens are not refitted here.

## Limits

- One cell per prompt; 37 to 49 % of the knockdown generations and 26 to 38 % of the drug generations hit the 8,192-token limit; the CRISPRi decoder is not the recommended decoder for drugs (the SciPlex decoder run has finished, 39 drugs, 11 at the token limit, but is not analysed here).
- tRNA has only 3 drugged genes; NF-κB and JAK-STAT have 5 and 9 measured knockdowns; the p values of the subset analysis are exploratory (many subsets and outcomes).
- OmniPath is incomplete and edge classes "likely false" cannot be told from true unknown interactions without data.
- The consolidated data (`cellgemma_consolidated/`) and all scores come from local files; nothing from other screens was used.

## Open

Generated on 2026-12-06 and **not analysed in this document**: the SciPlex-decoder drug run (`drugs_sciplex.jsonl`, 39 drugs at 0.5 µM, 11 at the token limit) in the git-ignored `data/downloads/cellgemma/pilot/`. Analysing it needs a `sciplex` drug source next to `tahoe` and `k562` in `scripts/cellgemma_pathway_graphs.py`; re-running that script moves the quoted numbers slightly (see the note on shuffle draws in result 5), so the documents would be regenerated together. Also open: double knockdowns (no measured K562
truth; the Norman CRISPRa pairs are a different modality); fixing the random seeds of the shuffles per source so re-runs agree exactly; the degree matching is approximate (the highest-degree real targets get lower-degree partners, so shuffles have fewer expected hits), which is why hits are compared as hits / expected hits.

## Reproduce

```bash
python scripts/cellgemma_pathway_graphs.py --pilot <runs> --replogle <K562_essential h5ad> --omnipath <omnipath dir> --kg <kg_sentences.json> --out docs/results/cellgemma_pathways   # add --drugs-tsv examples/cellgemma_pathways/pathway_drugs.tsv [--only-drugs]
python scripts/score_cellgemma_drugs.py --pilot <runs> --replogle <h5ad> --drugs examples/cellgemma_pathways/pathway_drugs.tsv --analysis docs/results/cellgemma_pathways.json --out docs/results/cellgemma_drugs
python scripts/cellgemma_triggered_genes.py ...        # which knockdowns are triggered
python scripts/consolidate_cellgemma_data.py ...       # one dataset: perturbations.tsv + profiles.npz
python scripts/cellgemma_gene_selection.py --consolidated docs/results/cellgemma_consolidated --triggered docs/results/cellgemma_triggered_genes.json
python scripts/build_cellgemma_pathways_page.py        # docs/results/cellgemma_pathways.html
python scripts/cellgemma_stress_regulators_select.py --model <model dir> --omnipath <omnipath dir> --out examples/cellgemma_stress_regulators   # fixes the regulators, readouts and edges (result 9)
examples/cellgemma_stress_regulators/queue_stress.sh          # the 81 generations (about 3 h on a 16 GB GPU)
python scripts/cellgemma_stress_regulons.py --pilot <runs> --selection examples/cellgemma_stress_regulators --out docs/results/cellgemma_stress_regulons   # result 9; about 25 min on the CPU
python scripts/cellgemma_edge_recovery.py --pathways docs/results/cellgemma_pathways.json --out docs/results/cellgemma_edge_recovery   # result 10; about 5 min on the CPU
python scripts/cellgemma_cart_gpnmb.py --pilot <runs> --omnipath <omnipath dir> --cases docs/results/cellgemma_cases.json --out docs/results/cellgemma_cart_gpnmb   # result 7; deterministic, about 2 min on the CPU
```

The CellGemma generations themselves need the model (about 16 GB, not in the repo) and a GPU; the scripts above run on the stored outputs with the CPU only.
