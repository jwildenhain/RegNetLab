"""docs/results/cellgemma_cart_gpnmb.md is written from the json by scripts/cellgemma_cart_gpnmb.py; the json holds every number of the CAR T / GPNMB analysis."""
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "cellgemma_cart_gpnmb.py"
RESULT = ROOT / "docs" / "results" / "cellgemma_cart_gpnmb.json"
pytestmark = pytest.mark.skipif(not SCRIPT.exists() or not RESULT.exists(), reason="scripts/ and docs/results/ are not shipped")


def _mod():
    sys.path.insert(0, str(ROOT / "scripts"))
    spec = importlib.util.spec_from_file_location("cellgemma_cart_gpnmb", SCRIPT)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def test_the_page_matches_the_json():
    m = _mod()
    res = json.loads(RESULT.read_text())
    assert RESULT.with_suffix(".md").read_text() == m.render_text(res)


def test_the_analysis_covers_both_networks_both_prompts_and_every_algorithm_without_errors():
    from grn_sim.inference import registry
    res = json.loads(RESULT.read_text())
    assert res["genes"] == 66 and set(res["cases"]) == {"gpnmb_thyroid", "car_t_signaling"}
    assert res["algorithms"] == registry.keys()
    for s in ("links", "shuffled"):
        assert res["facts"][s]["rows"] == 66
    for case, b in res["cases"].items():
        for s, src in b["sources"].items():
            assert set(src["algorithms"]) == set(res["algorithms"]), (case, s)
            assert not [k for k, v in src["algorithms"].items() if "error" in v], (case, s)
            for k, v in src["algorithms"].items():
                for ref, r in v["refs"].items():
                    assert 0 < r["p"] <= 1 and r["lift"] > 0 and 0 <= r["auroc"] <= 1, (case, s, k, ref)


def test_evaluate_gives_a_perfect_score_the_full_lift_and_a_small_p_and_a_reversed_one_a_poor_one():
    m = _mod()
    rng = np.random.default_rng(0)
    n = 12
    T = np.zeros((n, n), dtype=bool)
    for i in range(n):
        T[i, (i + 1) % n] = T[i, (i + 3) % n] = True
    ref = {"cover": list(range(n)), "T": T, "tiers": {}}
    good = m.evaluate(T.astype(float), ref, rng)
    assert good["aupr"] == pytest.approx(1.0) and good["p_at_k"] == 1.0
    assert good["lift"] == pytest.approx(1.0 / good["base"]) and good["p"] < 0.01
    bad = m.evaluate(1.0 - T.astype(float), ref, rng)
    assert bad["aupr"] < good["base"] and bad["p"] > 0.9
