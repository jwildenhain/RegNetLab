"""Drug perturbations in the CellGemma pathway scripts: grouping and centring, partial-screen fits, retrieval ranks, partial-screen truth on the page."""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"
pytestmark = pytest.mark.skipif(not SCRIPTS.exists(), reason="scripts/ is not shipped")


def _load(name: str):
    sys.path.insert(0, str(SCRIPTS))
    try:
        spec = importlib.util.spec_from_file_location(name, SCRIPTS / f"{name}.py")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod
    finally:
        sys.path.remove(str(SCRIPTS))


@pytest.fixture(scope="module")
def graphs():
    return _load("cellgemma_pathway_graphs")


def _runs(genes, rows):
    """drug -> run record as load_drug_runs returns it."""
    return {d: {"delta": dict(zip(genes, v)), "cells": 1, "n_up": 1.0, "n_down": 1.0, "hit_limit": 0.0, "seconds": 1.0} for d, v in rows.items()}


def test_drug_perturbations_group_on_the_first_in_set_target_and_centre_on_all_drugs(graphs):
    genes = ["A", "B", "C", "D"]
    R = _runs(genes, {"d1": [1, 2, 3, 4], "d2": [3, 2, 1, 0], "d3": [0, 0, 0, 0], "outside": [9, 9, 9, 9]})
    table = [
        {"drug": "d1", "pathways": "p", "targets_in_set": "B,C", "action": "inhibitor"},
        {"drug": "d2", "pathways": "p,q", "targets_in_set": "B", "action": "inhibitor"},          # same target as d1: averaged
        {"drug": "d3", "pathways": "p", "targets_in_set": "D", "action": "activator / stabiliser"},
        {"drug": "outside", "pathways": "q", "targets_in_set": "A", "action": "inhibitor"},         # not in pathway p
        {"drug": "missing", "pathways": "p", "targets_in_set": "A", "action": "inhibitor"},         # no run
        {"drug": "d1", "pathways": "p", "targets_in_set": "Z", "action": "inhibitor"},              # target not in the set: ignored
    ]
    P = graphs.drug_perturbations(table, R, "p", {"A", "B", "C", "D"})
    assert set(P) == {"B", "D"}                                    # C is a second target of d1, not the principal one
    assert P["B"]["drugs"] == ["d1", "d2"] and P["B"]["usign"] == -1 and P["D"]["usign"] == 1
    mean_all = np.mean([[1, 2, 3, 4], [3, 2, 1, 0], [0, 0, 0, 0], [9, 9, 9, 9]], axis=0)
    assert np.allclose([P["B"]["delta"][g] for g in genes], np.mean([[1, 2, 3, 4], [3, 2, 1, 0]], axis=0) - mean_all)
    assert np.allclose([P["D"]["delta"][g] for g in genes], -mean_all)


def test_fit_partial_returns_regulator_by_target_scores_for_every_kind_of_algorithm(graphs):
    rng = np.random.default_rng(0)
    n, perturbed = 14, [0, 1, 2, 3, 4, 5]
    A = -np.eye(n)
    for i, j in [(0, 6), (0, 7), (1, 8), (2, 9), (3, 10), (4, 11), (5, 12), (1, 2), (3, 4)]:
        A[j, i] = 0.6 * rng.choice([-1, 1])                          # A[target, regulator]
    U = np.zeros((n, len(perturbed)))
    for c, g in enumerate(perturbed):
        U[g, c] = -1.0
    X = np.linalg.solve(A, -U)                                       # A X = -U
    keys = ["s2g", "ridge_cv", "inspre", "llc_mean", "pearson", "by_chance"]
    out = graphs.fit_partial(X, U, keys, n_seeds=1)
    assert set(out) == set(keys)
    for k in ("s2g", "ridge_cv", "inspre", "llc_mean"):
        S = out[k]["S"]
        assert out[k]["error"] is None and S.shape == (n, n) and (S >= 0).all()
        assert S[perturbed].sum() > 0
        if k != "llc_mean":                                          # (llc_mean also scores some undrugged rows; the analysis never ranks them)
            assert S[[g for g in range(n) if g not in perturbed]].sum() == 0, f"{k}: only drugged genes are regulators in a partial screen"
    # the true regulator of an unperturbed gene scores above the other drugged genes for the one algorithm built for it
    S = out["inspre"]["S"]
    assert S[0, 6] > np.median(S[perturbed][:, 6]) and S[1, 8] > np.median(S[perturbed][:, 8])


def test_fit_partial_reports_an_algorithm_that_cannot_take_a_partial_screen_instead_of_dropping_it(graphs):
    X, U = np.zeros((6, 3)), np.zeros((6, 3))
    out = graphs.fit_partial(X, U, ["nonexistent_algorithm"], n_seeds=1)
    assert out["nonexistent_algorithm"]["S"] is None and out["nonexistent_algorithm"]["error"]


def test_headline_ignores_the_drug_sources(graphs):
    x = {"algorithms": {"a": {"aupr_lift": 1.5}}, "ranking": ["a"], "null_best_aupr_lift_95": 3.0}
    res = {"sets": {"s": {"title": "Set one", "sources": {"cellgemma": x, "measured": x, "drug_tahoe": x}}}}
    title, lede = graphs.headline(res)
    assert "chance" in title and "drug" not in lede.lower()


def test_retrieval_ranks_the_matching_knockdown_first_and_leaves_the_target_out():
    score = _load("score_cellgemma_drugs")
    rng = np.random.default_rng(1)
    n = 40
    cand = rng.normal(size=(n, n))
    cand -= cand.mean(0, keepdims=True)
    drug = cand[7].copy()
    drug[7] = 100.0                                                  # the candidate's own gene is not a response
    drug[3] = -50.0                                                  # a secondary target: dropped from the comparison
    r = score.retrieval(drug, cand, np.ones(n, bool), list(range(n)), {7}, [7, 3])
    assert r["rank"] == 1 and r["best_target"] == 7 and r["rho"] > 0.9 and r["norm_rank"] < 0.05
    # an unrelated drug does not rank the target first (chance level)
    other = score.retrieval(rng.normal(size=n), cand, np.ones(n, bool), list(range(n)), {7}, [7])
    assert other["rank"] > 1


def test_partial_screen_truth_on_the_page_counts_only_edges_of_drugged_regulators():
    page = _load("build_cellgemma_pathways_page")
    S = {"db": [[0, 1, ["signalling"], 1, 3], [2, 1, ["signalling"], -1, 3], [1, 0, ["signalling"], 1, 3]]}
    X = {"genes": [0, 1, 2], "k": 2, "regulators": [0],
         "algorithms": {"a": {"edges": [[0, 1, 1, 0, "db"], [2, 0, 1, 0, "db"]]}}}
    T, P, _NF = page.local_matrices(S, X, "a")
    assert T[1, 0] == 1 and T[1, 2] == 0 and T[0, 1] == 0            # only 0 -> 1: the other edges have an undrugged regulator
    assert P[1, 0] == 1 and P[0, 2] == 1
    del X["regulators"]
    T, _P, _NF = page.local_matrices(S, X, "a")
    assert T[1, 2] == -1 and T[0, 1] == 1                            # a full screen keeps them all


def test_hits_ratio_compares_real_with_degree_matched_shuffles_and_skips_baselines():
    mod = _load("score_cellgemma_drugs")
    x = {"expected_hits": 10.0,
         "algorithms": {"a": {"hits_at_k": 20}, "b": {"hits_at_k": 15}, "pearson": {"hits_at_k": 90}, "c": {"hits_at_k": None}},
         "shuffle_best_hits": [10, 30, 20], "shuffle_expected_hits": [10.0, 10.0, 10.0]}
    assert mod.hits_ratio(x, {"by_chance", "gene_features", "pearson"}) == "2.00 | 2.00 (2/3)"   # real 20/10; shuffles 1, 3, 2; two reach 2.0
    assert mod.hits_ratio({"algorithms": {}, "expected_hits": 5.0}, set()) == "- | -"
