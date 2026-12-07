"""The small edition (REGNETLAB_EDITION=small): limits, allow-list and blocked endpoints, checked by scripts/smoke_small.py in a fresh process (the edition is read at import)."""
import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SMOKE = ROOT / "scripts" / "smoke_small.py"


def test_the_full_edition_is_the_default():
    from grn_sim import edition
    if os.environ.get("REGNETLAB_EDITION", "full") != "full":
        pytest.skip("run under another edition")
    assert not edition.SMALL and edition.MAX_GENES == 2000 and not edition.is_blocked("/api/perturbseq/realism")


@pytest.mark.skipif(not SMOKE.exists(), reason="scripts/ is not shipped")
def test_the_small_edition_enforces_its_limits(tmp_path):
    env = dict(os.environ, REGNETLAB_EDITION="small", GRN_SIM_HOME=str(tmp_path))
    out = subprocess.run([sys.executable, str(SMOKE)], env=env, capture_output=True, text=True, timeout=300)
    assert out.returncode == 0, out.stderr[-2000:]
    assert "smoke test passed" in out.stdout


def test_the_allow_list_names_registered_algorithms():
    from grn_sim import edition
    from grn_sim.inference import registry
    assert set(edition.SMALL_ALGORITHMS) <= set(registry.keys())
