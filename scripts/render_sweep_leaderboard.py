"""The leaderboard and the architecture comparison in docs/WORKFLOW_STEPS_PIPELINE.md (section 5.1), from the sweep snapshot the studio
shows on Tab 5 when its archive is empty (``src/grn_sim/data/overall_statistics_sweep.json``).

The text between the two marker lines of the page is written by ``render``; ``tests/test_sweep_leaderboard_doc.py`` fails when it differs
from the snapshot, so the page cannot go stale again when the snapshot is regenerated.

    python scripts/render_sweep_leaderboard.py          # rewrite the section
    python scripts/render_sweep_leaderboard.py --check  # exit 1 when the page differs
"""
import json
import sys
from pathlib import Path
from typing import Any, Dict

ROOT = Path(__file__).resolve().parents[1]
SNAPSHOT = ROOT / "src" / "grn_sim" / "data" / "overall_statistics_sweep.json"
PAGE = ROOT / "docs" / "WORKFLOW_STEPS_PIPELINE.md"
START = "<!-- sweep-leaderboard:start (written by scripts/render_sweep_leaderboard.py) -->"
END = "<!-- sweep-leaderboard:end -->"


def render(snap: Dict[str, Any]) -> str:
    rows = snap["algorithm_leaderboard"]
    names = {r["algorithm_key"]: r["algorithm_name"] for r in rows}
    out = [f"#### Leaderboard across the {snap['algorithms_evaluated_count']} registered algorithms "
           f"({snap['total_algorithmic_evaluations']:,} algorithmic evaluations across {snap['total_sweep_runs']} sweep runs):",
           "| Rank | Algorithm | Method Type | Mean $F_1$ | Power (%) | Specificity (%) | FDR (%) | Total Errors | Benchmark Standing |",
           "|:---:|:---|:---|:---:|:---:|:---:|:---:|:---:|:---|"]
    for r in rows:
        out.append(f"| **#{r['rank']}** | **{r['algorithm_name']}** | {r['method_type']} | {r['mean_f1']:.3f} | {r['mean_power_pct']:.1f}% | "
                   f"{r['mean_specificity_pct']:.1f}% | {r['mean_fdr_pct']:.1f}% | {r['mean_total_errors']:.1f} | `#{r['rank']} {r['standing_badge']}` |")
    out += ["", "#### Graph Architecture Cross-Comparison:"]
    for key in snap["architectures_evaluated"]:
        a = snap["architecture_summary"][key]
        top = sorted(a["algorithms"].items(), key=lambda kv: -kv[1]["mean_f1"])[:3]
        text = f"- **{a['label']}** ({a['runs_evaluated']} runs): Mean $F_1 = {a['mean_f1']:.3f}$, Power $= {a['mean_power_pct']:.1f}\\%$, " \
               f"Specificity $= {a['mean_specificity_pct']:.1f}\\%$, FDR $= {a['mean_fdr_pct']:.1f}\\%$. "
        text += f"Top performer: **{names[top[0][0]]}** ($F_1 = {top[0][1]['mean_f1']:.3f}$), followed by **{names[top[1][0]]}** " \
                f"($F_1 = {top[1][1]['mean_f1']:.3f}$) and **{names[top[2][0]]}** ($F_1 = {top[2][1]['mean_f1']:.3f}$)."
        out.append(text)
    return "\n".join(out) + "\n"


def splice(page: str, body: str) -> str:
    head, rest = page.split(START, 1)
    _, tail = rest.split(END, 1)
    return f"{head}{START}\n{body}{END}{tail}"


def main() -> int:
    page = PAGE.read_text()
    new = splice(page, render(json.loads(SNAPSHOT.read_text())))
    if "--check" in sys.argv:
        return 0 if new == page else 1
    PAGE.write_text(new)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
