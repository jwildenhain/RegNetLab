"""The sweep snapshot that ships in the package is what a fresh install shows on Tab 5 (an empty archive has no sweep networks of its own).
It once listed 24 algorithms after the registry had 25, so the page said "24 inference algorithms" next to a leaderboard of 25 on any other archive."""
import json
from pathlib import Path

import grn_sim
from grn_sim.inference import registry

BUNDLED = Path(grn_sim.__file__).parent / "data" / "overall_statistics_sweep.json"


def test_bundled_snapshot_lists_every_registered_algorithm():
    snap = json.loads(BUNDLED.read_text())
    n = len(registry.specs())
    assert snap["algorithms_evaluated_count"] == n, f"regenerate it: python -m grn_sim.benchmarks.overall_stats (the registry has {n})"
    assert len(snap["algorithm_leaderboard"]) == n


def test_bundled_snapshot_totals_are_consistent():
    snap = json.loads(BUNDLED.read_text())
    assert snap["total_algorithmic_evaluations"] == snap["total_sweep_runs"] * snap["algorithms_evaluated_count"]


def test_tab5_cards_carry_no_fixed_numbers():
    """The three KPI cards once held the numbers of an earlier sweep under the name of whatever algorithm now led (SFINN with AtlasShift's F1)."""
    import re
    html = (Path(grn_sim.__file__).parent / "web" / "static" / "index.html").read_text()
    for cid in ("kpi-overall-top-sub", "kpi-overall-best-sub", "kpi-overall-ensemble-sub"):
        m = re.search(rf'id="{cid}">([^<]*)<', html)
        assert m, f"{cid} is missing"
        assert not re.search(r"\d", m.group(1)), f"{cid} holds fixed numbers: {m.group(1)!r}; they must be filled from the leaderboard"
