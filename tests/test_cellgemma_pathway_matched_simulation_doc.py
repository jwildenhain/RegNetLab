"""docs/results/cellgemma_pathways_matched_simulation.md is written from the json by scripts/cellgemma_pathway_matched_simulation.py."""
import importlib.util
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "cellgemma_pathway_matched_simulation.py"
RESULT = ROOT / "docs" / "results" / "cellgemma_pathways_matched_simulation.json"
pytestmark = pytest.mark.skipif(not SCRIPT.exists() or not RESULT.exists(), reason="scripts/ and docs/results/ are not shipped")


def _mod():
    sys.path.insert(0, str(ROOT / "scripts"))
    spec = importlib.util.spec_from_file_location("cellgemma_pathway_matched_simulation", SCRIPT)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def test_the_page_matches_the_json():
    res = json.loads(RESULT.read_text())
    assert RESULT.with_suffix(".md").read_text() == _mod().render_text(res)


def test_every_set_was_simulated_with_every_algorithm_and_the_truth_is_the_omnipath_edges():
    from grn_sim.inference import registry
    res = json.loads(RESULT.read_text())
    assert res["algorithms"] == registry.keys() and set(res["sets"]) == {"trna", "nfkb", "ddr", "jakstat"}
    for sid, r in res["sets"].items():
        assert "error" not in r, (sid, r.get("error"))
        assert len(r["seeds"]) == res["seeds"]
        for sd in r["seeds"]:
            assert sd["direct_edges"] == r["edges"], (sid, sd["seed"])          # the simulated network has exactly the OmniPath edges
            assert set(sd["algorithms"]) == set(res["algorithms"]) and not [k for k, a in sd["algorithms"].items() if "error" in a], (sid, sd["seed"])
    # the reference numbers come from cellgemma_pathways.json, whose genes and edges the simulation uses
    ana = json.loads((ROOT / "docs" / "results" / "cellgemma_pathways.json").read_text())
    for sid, r in res["sets"].items():
        src = ana["sets"][sid]["sources"]["cellgemma"]
        assert (r["genes"], r["edges"]) == (src["n_genes"], src["db_edges"]), sid
