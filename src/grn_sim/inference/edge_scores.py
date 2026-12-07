"""
Edge scores for the subset-selection algorithms (S2G, G2S).

S2G and G2S choose a few regressors per gene and give every other candidate a coefficient of exactly zero, so ``|A_est|``
is a ranking of only the selected edges: an AUPR computed from it is capped by the number of edges the criterion chose
(the algorithms were designed to choose the size themselves, with no edge count given). The score here ranks *all* candidates:

* selected edges come first (score above 1), ordered by their share of the target's size, ``|a_j| ||v_j|| / ||y||``;
* the others follow, ordered by how much of the final residual their column explains, ``|v_j . r| / (||v_j|| ||r||)``
  (at most 1): the candidates that would enter the model next.

The 0/1 prediction is not changed; the score is stored in ``InferenceResult.diagnostics["edge_score"]`` (same layout as
``A_est``) and used where a ranking is wanted (AUPR in the studio).
"""

from __future__ import annotations

import numpy as np


def gene_edge_scores(y: np.ndarray, V: np.ndarray, ind: np.ndarray, a: np.ndarray) -> np.ndarray:
    """Scores of all columns of ``V`` as regressors of ``y`` after the model ``y ~ V[:, ind] @ a`` was selected."""
    y = np.asarray(y, dtype=float)
    V = np.asarray(V, dtype=float)
    ind = np.asarray(ind, dtype=int)
    a = np.asarray(a, dtype=float)
    norms = np.sqrt(np.sum(V ** 2, axis=0))
    safe = np.where(norms > 1e-15, norms, 1.0)
    r = y - (V[:, ind] @ a if len(ind) else 0.0)
    rn = float(np.sqrt(np.sum(np.asarray(r) ** 2)))
    score: np.ndarray = np.zeros(V.shape[1], dtype=float)
    if rn > 1e-12:
        score = np.asarray(np.minimum(np.abs(V.T @ r) / (safe * rn), 1.0), dtype=float)
    yn = float(np.sqrt(np.sum(y ** 2)))
    if len(ind):
        share = np.abs(a) * safe[ind] / (yn if yn > 1e-15 else 1.0)
        score[ind] = 1.0 + share
    return score
