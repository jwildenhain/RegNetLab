"""docs/WORKFLOW_STEPS_PIPELINE.md shows the bundled sweep snapshot's leaderboard (written by scripts/render_sweep_leaderboard.py)."""
import importlib.util
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "render_sweep_leaderboard.py"
pytestmark = pytest.mark.skipif(not SCRIPT.exists() or not (ROOT / "docs" / "WORKFLOW_STEPS_PIPELINE.md").exists(), reason="docs/ and scripts/ are not shipped")


def _mod():
    spec = importlib.util.spec_from_file_location("render_sweep_leaderboard", SCRIPT)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def test_the_page_section_matches_the_snapshot():
    m = _mod()
    page = m.PAGE.read_text()
    assert m.splice(page, m.render(json.loads(m.SNAPSHOT.read_text()))) == page, "run: python scripts/render_sweep_leaderboard.py"


def test_the_section_names_every_algorithm_of_the_snapshot_once_in_the_table():
    m = _mod()
    snap = json.loads(m.SNAPSHOT.read_text())
    body = m.render(snap)
    table = [ln for ln in body.splitlines() if ln.startswith("| **#")]
    assert len(table) == snap["algorithms_evaluated_count"] == 25
    assert f"{snap['total_algorithmic_evaluations']:,}" in body
