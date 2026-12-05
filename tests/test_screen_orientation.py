"""On ACE screens NOTEARS, GENIE3, DMD-GRN and GRNBoost-lite return T[regulator, target] as they are; the Gardner table would transpose them."""
import warnings

import numpy as np
import pytest

from grn_sim.inference import orientation
from grn_sim.inference.registry import BuildContext, build


def test_screen_rule_is_the_gardner_table_except_four_algorithms():
    m = np.arange(9.0).reshape(3, 3)
    for key in orientation.SCREEN_AS_IS:
        assert orientation.screen_data_model(key) == orientation.HILL
        assert np.array_equal(orientation.orient_prediction(key, m, orientation.screen_data_model(key)), m)      # as is
    assert orientation.screen_data_model("nir") == orientation.ADDITIVE_GARDNER
    assert np.array_equal(orientation.orient_prediction("nir", m, orientation.screen_data_model("nir")), m.T)     # transposed
    assert np.array_equal(orientation.orient_prediction("sfinn", m, orientation.screen_data_model("sfinn")), m.T)


@pytest.mark.parametrize("key", ["notears"])
def test_notears_scores_better_as_is_than_transposed_on_a_screen(key):
    from grn_sim.evaluation import screen_benchmark as sb
    from grn_sim.evaluation.partial_screen import evaluate_partial
    from grn_sim.perturbseq.pipeline import build_network, run_screen

    warnings.simplefilter("ignore")
    run = run_screen(build_network("replogle_like", 50, seed=2), mode="knockdown", cells_per_condition=60, n_perturbed=30,
                     perturbed_selection="random", seed=2)
    X, U = sb.screen_inputs(run, "cells", 2, min_cells=15).to_xu()
    A = np.abs(build(key, BuildContext(k_est=3, use_reg=False)).fit(X, U).A_est)
    as_is = evaluate_partial(run.screen, A)["aupr_balanced"]
    transposed = evaluate_partial(run.screen, A.T)["aupr_balanced"]
    assert as_is > transposed + 0.05, (as_is, transposed)


def test_the_diagnosis_page_matches_its_data():
    import importlib.util
    import json
    from pathlib import Path

    root = Path(__file__).resolve().parent.parent
    page, data = root / "docs" / "results" / "notears_partial_diagnosis.md", root / "docs" / "results" / "notears_partial_diagnosis.json"
    if not data.exists():                                       # the Docker image ships no docs/
        pytest.skip("docs/results is not available (installed package or Docker image)")
    spec = importlib.util.spec_from_file_location("diagnose_notears_screens", root / "scripts" / "diagnose_notears_screens.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    assert page.read_text() == mod.render(json.loads(data.read_text())) + "\n", "run python scripts/diagnose_notears_screens.py --render ..."
