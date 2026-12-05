"""
Revises the curated CellGemma-report edge tables with OmniPath (https://omnipathdb.org), as decided after ``check_cases_against_omnipath.py``:

  * every edge gets a ``database`` verdict (the verdicts of the checker) and ``db_families`` (independent resources behind it);
  * tier T3 (hypotheses: model predictions and unexplained effects) edges are dropped into ``<case>_dropped_edges.tsv``; none of them had a direct database edge;
  * signed database edges between the genes that remain, at least ``--min-families`` independent resource families, in a direction the table does not
    already hold in the opposite sense, are added as tier ``DB`` (basis: the resources).

    python scripts/revise_cases_from_omnipath.py --signaling data/downloads/omnipath/signaling_interactions.tsv \
        --tf-target data/downloads/omnipath/tf_target_interactions.tsv --min-families 5 [--dry-run]

Independent resource families: a resource name is cut at its first ``_`` or ``-``, lower-cased and stripped of trailing digits (``HPRD_MIMP``, ``HPRD-phos`` and ``HPRD`` count once, ``CollecTRI2`` is ``CollecTRI``;
``SIGNOR_ProtMapper`` counts as SIGNOR), because OmniPath lists derived resources next to their sources. It is a heuristic, not a statement about independence.
Idempotent: a second run changes nothing. The edge columns are ``regulator target sign tier confidence basis database db_families``.
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import re
from pathlib import Path
from typing import Any, Dict, List

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("check_omnipath", HERE / "check_cases_against_omnipath.py")
chk = importlib.util.module_from_spec(spec)
spec.loader.exec_module(chk)
COLUMNS = ["regulator", "target", "sign", "tier", "confidence", "basis", "database", "db_families"]


def families(sources) -> List[str]:
    return sorted({re.sub(r"\d+$", "", re.split(r"[_\-]", s)[0].lower()) for s in sources})


def read_table(path: Path) -> List[Dict[str, str]]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_table(path: Path, rows: List[Dict[str, Any]]) -> None:
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, "") for c in COLUMNS})


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--signaling", type=Path, required=True)
    ap.add_argument("--tf-target", type=Path, required=True)
    ap.add_argument("--min-families", type=int, default=5)
    ap.add_argument("--cases-dir", type=Path, default=HERE.parent / "src" / "grn_sim" / "data" / "cases")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    db = chk.load_db([a.signaling, a.tf_target])
    out = {}
    for (s, t) in db:
        out.setdefault(s, []).append(t)
    for case in ("gpnmb_thyroid", "car_t_signaling"):
        path = a.cases_dir / f"{case}_edges.tsv"
        rows = read_table(path)
        dropped_path = a.cases_dir / f"{case}_dropped_edges.tsv"
        dropped = read_table(dropped_path) if dropped_path.exists() else []
        kept = [r for r in rows if r["tier"] != "T3"]
        for r in rows:
            if r["tier"] == "T3":
                v, note = chk.verdict(db, out, chk.LOOKUP.get(r["regulator"], r["regulator"]), chk.LOOKUP.get(r["target"], r["target"]), int(r["sign"]))
                dropped.append({**r, "database": v, "db_families": ""})
        for r in kept:
            if r["tier"] == "DB":
                continue
            lr, lt = chk.LOOKUP.get(r["regulator"], r["regulator"]), chk.LOOKUP.get(r["target"], r["target"])
            v, _ = chk.verdict(db, out, lr, lt, int(r["sign"]))
            r["database"] = v
            e = db.get((lr, lt)) if lr and lt else None
            r["db_families"] = str(len(families(e["sources"]))) if e else "0"
        nodes = {g for r in kept for g in (r["regulator"], r["target"])}
        have = {(r["regulator"], r["target"]) for r in kept}
        added = []
        for reg in sorted(nodes):
            for tgt in sorted(nodes):
                lr, lt = chk.LOOKUP.get(reg, reg), chk.LOOKUP.get(tgt, tgt)
                if reg == tgt or (reg, tgt) in have or (tgt, reg) in have or not lr or not lt:
                    continue
                e = db.get((lr, lt))
                sg = chk.sign_of(e)
                if e is None or sg is None:
                    continue
                fam = families(e["sources"])
                if len(fam) < a.min_families:
                    continue
                added.append({"regulator": reg, "target": tgt, "sign": str(sg), "tier": "DB", "confidence": "high" if len(fam) >= 8 else "medium",
                              "basis": f"OmniPath, {len(fam)} resource families ({', '.join(fam[:5])}{', ...' if len(fam) > 5 else ''}); lookup as {lr} -> {lt}",
                              "database": "added", "db_families": str(len(fam))})
        added.sort(key=lambda r: (-int(r["db_families"]), r["regulator"], r["target"]))
        print(f"{case}: {len(rows)} edges -> {len(kept)} kept (+{len(added)} added from the database), {len(rows) - len(kept)} T3 edges dropped; "
              f"nodes {len({g for r in rows for g in (r['regulator'], r['target'])})} -> {len(nodes)}")
        if not a.dry_run:
            write_table(path, kept + added)
            if dropped:
                seen, uniq = set(), []
                for r in dropped:
                    key = (r["regulator"], r["target"])
                    if key not in seen:
                        seen.add(key)
                        uniq.append(r)
                write_table(dropped_path, uniq)


if __name__ == "__main__":
    main()
