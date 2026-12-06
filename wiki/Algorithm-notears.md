# NOTEARS (continuous DAG)

`notears` · Causal and DAG methods · status: extended

Learns a directed acyclic graph by continuous optimisation with the constraint tr(exp(W o W)) - d = 0.

## How it works

min 1/2M ||(I - W) X + U||^2 + lambda |W|_1 with an augmented Lagrangian. Cannot represent feedback loops.

## Interface

- Input: `fit(X, U)`: X is genes × perturbations, U is zero except for each perturbed gene's own response.
- Output: `A_est[target, regulator]` on additive data, `[regulator, target]` on Hill data (`orient_prediction` handles both).
- Partial screens (m perturbed genes of n measured): runs on a partial screen as it is.
- Registry key: `notears`; listed by `/api/algorithms` and the studio.

## Measured here

Partial (native, 500 genes): 0.33 / 0.23 at 30 perturbed, 0.37 / 0.34 at 100; at 100 and 250 genes flat at 0.33-0.42 balanced from 6% to 75% perturbed, level with NIR (it was first reported as near chance and as falling with more perturbed genes because it was scored transposed, results/notears_partial_diagnosis.md). Full screens, 50 / 100 genes, mechanistic: 0.55 / 0.36.

Simulator results, 3-4 seeds, wide spreads: orders of magnitude, not rankings. Sources: [`docs/INFERENCE_GAP_ANALYSIS.md`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/docs/INFERENCE_GAP_ANALYSIS.md), [`docs/results/`](https://github.com/jwildenhain/gene-network-sim-inference/tree/main/docs/results).

## Reference and code

- Zheng et al., NeurIPS 2018
- Code: [`src/grn_sim/inference/notears.py`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/src/grn_sim/inference/notears.py)

---
_Generated from `src/grn_sim/inference/descriptions.py` and the registry by `scripts/generate_algorithm_docs.py`; edit the descriptions, not this page._
