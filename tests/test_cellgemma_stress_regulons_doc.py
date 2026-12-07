"""docs/results/cellgemma_stress_regulons.md is written from the json by scripts/cellgemma_stress_regulons.py; the design files fixed before the generation are consistent."""
import importlib.util
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "cellgemma_stress_regulons.py"
RESULT = ROOT / "docs" / "results" / "cellgemma_stress_regulons.json"
SEL = ROOT / "examples" / "cellgemma_stress_regulators"
pytestmark = pytest.mark.skipif(not SCRIPT.exists() or not RESULT.exists() or not SEL.exists(), reason="scripts/, docs/results/ and examples/ are not shipped")


def _mod():
    sys.path.insert(0, str(ROOT / "scripts"))
    spec = importlib.util.spec_from_file_location("cellgemma_stress_regulons", SCRIPT)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def test_the_page_matches_the_json():
    res = json.loads(RESULT.read_text())
    assert RESULT.with_suffix(".md").read_text() == _mod().render_text(res)


def test_the_design_files_agree_with_each_other_and_with_the_result():
    sel = json.loads((SEL / "selection.json").read_text())
    regs = [r["gene"] for r in sel["regulators"]]
    res = json.loads(RESULT.read_text())
    assert res["regulators"] == regs and res["readouts"] == len(sel["readouts"]) == 150
    edges = [ln.split("\t") for ln in (SEL / "reference_edges.tsv").read_text().split("\n")[1:] if ln]
    assert len(edges) == sel["reference_edges"] == res["edges"]
    assert {e[0] for e in edges} <= set(regs) and {e[1] for e in edges} <= set(sel["readouts"]) and not set(regs) & set(sel["readouts"])
    assert [d["gene"] for d in sel["dropped"]] == ["HSF1"]                  # the rule dropped one candidate, none was added afterwards
    assert json.loads((SEL / "set.json").read_text())["stress_regulons"]["genes"] == regs + sel["readouts"]


def test_every_algorithm_was_scored_on_every_source_and_variant_and_the_rule_was_applied_as_written():
    from grn_sim.inference import registry
    res = json.loads(RESULT.read_text())
    assert res["algorithms"] == registry.keys()
    for var in ("as_predicted", "centred", "no_pc1"):
        for c in ("links", "symbol", "shuffled"):
            al = res["sources"][var][c]["algorithms"]
            assert not [k for k, a in al.items() if "error" in a], (var, c)
            assert set(res["algorithms"]) | set(res["baselines"]) == set(al)
    v = res["verdict"]
    pp = res["paired"]["as_predicted"]
    above = all(pp[c]["p"] < 0.05 and pp[c]["mean_diff"] > 0 for c in ("symbol", "shuffled"))
    want = "success" if v["median_lift_links"] >= 3 and above else "partial" if v["simulated_median_lift"] >= 3 and 1.5 <= v["median_lift_links"] < 3 else "no recovery"
    assert v["outcome"] == want and v["above_both_controls"] == above
    for sd in res["simulated"]["seeds"]:
        assert sd["shape"] == [159, 9]
