"""S2G and G2S: edge scores that rank every candidate, and no edge count on small Hill networks (the designed behaviour)."""
import numpy as np

from grn_sim.evaluation.metrics import compute_aupr
from grn_sim.inference import registry
from grn_sim.inference.edge_scores import gene_edge_scores
from grn_sim.inference.g2s import GeneralToSpecific
from grn_sim.inference.s2g import SimpleToGeneral


def _data(n=14, seed=3):
    rng = np.random.default_rng(seed)
    A = np.zeros((n, n))
    for i in range(n):
        for j in rng.choice([k for k in range(n) if k != i], size=2, replace=False):
            A[i, j] = rng.choice([-1.0, 1.0]) * rng.uniform(0.6, 1.2)
    np.fill_diagonal(A, -1.0)
    U = -np.eye(n) * rng.uniform(0.8, 1.2, size=(n, 1))
    X = np.linalg.solve(A, -U) + rng.normal(0, 0.01, size=(n, n))
    return X, U, A


def test_selected_candidates_rank_above_the_rest_and_the_prediction_is_unchanged():
    X, U, _ = _data()
    for algo in (SimpleToGeneral(), GeneralToSpecific()):
        res = algo.fit(X, U)
        score = res.diagnostics["edge_score"]
        assert score.shape == res.A_est.shape and np.all(np.isfinite(score))
        selected = res.A_est != 0
        assert score[selected].min() > 1.0 >= score[~selected].max()
        assert np.array_equal(res.ranking_matrix(), score)
        assert np.array_equal(res.adjacency_pred != 0, selected)   # the 0/1 prediction is what it was


def test_ranking_matrix_falls_back_to_a_est_without_a_score():
    res = registry.build("nir", registry.BuildContext(k_est=3)).fit(*_data()[:2])
    assert "edge_score" not in res.diagnostics
    assert np.array_equal(res.ranking_matrix(), res.A_est)


def test_gene_edge_scores_orders_unselected_columns_by_their_share_of_the_residual():
    rng = np.random.default_rng(0)
    V = rng.normal(size=(40, 5))
    y = 2.0 * V[:, 0] + 0.5 * V[:, 1]
    s = gene_edge_scores(y, V, np.array([0]), np.array([2.0]))        # column 1 explains the residual best
    assert s[0] > 1.0 and int(np.argmax(s[1:])) == 0


def test_small_hill_networks_get_no_edge_count_and_large_ones_keep_the_cap():
    small = registry.BuildContext(k_est=3, use_reg=True, n_genes=30)
    large = registry.BuildContext(k_est=3, use_reg=True, n_genes=500)
    unknown = registry.BuildContext(k_est=3, use_reg=True)
    additive = registry.BuildContext(k_est=3, use_reg=False, n_genes=30)
    s2g, g2s = registry.build("s2g", small), registry.build("g2s", small)
    assert s2g.criterion == "aic" and s2g.max_interactions is None
    assert g2s.max_interactions is None and g2s.drop_rule == "exact"
    assert registry.build("s2g", large).max_interactions == 3 and registry.build("g2s", large).max_interactions == 6
    assert registry.build("s2g", unknown).max_interactions == 3                     # size unknown: unchanged behaviour
    assert registry.build("s2g", additive).criterion == "mdl"                       # additive data: MATLAB form


def test_the_edge_score_raises_the_aupr_of_the_selection_methods():
    X, U, A = _data(n=16, seed=5)
    truth = (A != 0).astype(float)
    np.fill_diagonal(truth, 0.0)
    res = SimpleToGeneral(criterion="aic").fit(X, U)
    assert compute_aupr(truth, res.ranking_matrix()) >= compute_aupr(truth, res.A_est) - 1e-9
