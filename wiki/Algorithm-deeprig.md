# DeepRIG (graph autoencoder)

`deeprig` · Neural and latent-space methods · status: extended

Scores gene pairs with a graph autoencoder (GCN encoder, inner-product decoder) on a co-expression prior graph.

## How it works

Covariance-shrunk prior graph, low-rank bottleneck.

## Interface

- Input: `fit(X, U)`: X is genes × perturbations, U is zero except for each perturbed gene's own response.
- Output: `A_est[target, regulator]` on every data model.
- Partial screens (m perturbed genes of n measured): runs on a partial screen as it is.
- Registry key: `deeprig`; listed by `/api/algorithms` and the studio.

## Measured here

Partial (native): 0.022 / 0.16 at 30 perturbed, 0.043 / 0.10 at 100.

Simulator results, 3-4 seeds, wide spreads: orders of magnitude, not rankings. Sources: [`docs/INFERENCE_GAP_ANALYSIS.md`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/docs/INFERENCE_GAP_ANALYSIS.md), [`docs/results/`](https://github.com/jwildenhain/gene-network-sim-inference/tree/main/docs/results).

## Reference and code

- Wang, Chen & Zou, PLoS Genet. 2023 (DeepRIG)
- Code: [`src/grn_sim/inference/deeprig.py`](https://github.com/jwildenhain/gene-network-sim-inference/blob/main/src/grn_sim/inference/deeprig.py)

---
_Generated from `src/grn_sim/inference/descriptions.py` and the registry by `scripts/generate_algorithm_docs.py`; edit the descriptions, not this page._
