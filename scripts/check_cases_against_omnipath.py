"""
Checks the curated CellGemma-report networks (``grn_sim.benchmarks.cellgemma_cases``) against OmniPath (https://omnipathdb.org), a collection of
signed, directed signalling and TF-target resources (SIGNOR, SignaLink, KEGG-MEDICUS, CollecTRI, DoRothEA, ...).

    python scripts/check_cases_against_omnipath.py --signaling data/downloads/omnipath/signaling_interactions.tsv \
        --tf-target data/downloads/omnipath/tf_target_interactions.tsv --out docs/results/cellgemma_cases_database_check

The two inputs are OmniPath ``interactions`` tables (``genesymbols=1``): datasets ``omnipath,pathwayextra,kinaseextra,ligrecextra`` and ``collectri``.
They are third-party data: read as plain TSV, never executed.

Per curated edge (regulator -> target, sign) the verdict is
  ``supported``      a directed database edge with the same sign and no opposite sign
  ``supported_mixed``  the database has the edge with both signs (context dependent)
  ``unsigned``       the database has the directed edge but reports no sign
  ``sign_conflict``  only the opposite sign is reported
  ``reverse_only``   the database has target -> regulator but not regulator -> target
  ``indirect``       no direct edge, but a sign-consistent two-step path exists (weak: see the baseline in the report)
  ``absent``         none of the above
  ``not_applicable`` protein-level readout node (``GPNMB_surf``)
The CAR construct nodes are looked up as the receptor domains they carry: ``CAR_CD3Z`` as CD247 (CD3-zeta) and ``CAR_41BB`` as TNFRSF9 (4-1BB).
A chance baseline is computed on the same node set: how often an ordered gene pair that is NOT an edge of the table has a direct edge, or a sign-consistent two-step path.
"""
from __future__ import annotations

import argparse
import collections
import csv
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

from grn_sim.benchmarks import cellgemma_cases as cc

LOOKUP = {"CAR_CD3Z": "CD247", "CAR_41BB": "TNFRSF9", "GPNMB_surf": None}      # None: protein-level readout, no database counterpart
Pair = Tuple[str, str]


def load_db(paths: List[Path]) -> Dict[Pair, Dict[str, Any]]:
    """Directed edges by (source symbol, target symbol): stimulation/inhibition flags and the resources that report them."""
    db: Dict[Pair, Dict[str, Any]] = {}
    for path in paths:
        with open(path, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r["is_directed"] != "True":
                    continue
                s, t = r["source_genesymbol"], r["target_genesymbol"]
                if not s or not t or s == t or any(c in s + t for c in ":_"):
                    continue                                          # complexes and unnamed entries
                e = db.setdefault((s, t), {"stim": False, "inh": False, "sources": set(), "effort": 0})
                e["stim"] |= r["is_stimulation"] == "True"
                e["inh"] |= r["is_inhibition"] == "True"
                e["sources"].update(x for x in r["sources"].split(";") if x)
                e["effort"] = max(e["effort"], int(r["curation_effort"] or 0))
    return db


def sign_of(e: Optional[Dict[str, Any]]) -> Optional[int]:
    if e is None or e["stim"] == e["inh"]:
        return None
    return 1 if e["stim"] else -1


def verdict(db: Dict[Pair, Dict[str, Any]], out: Dict[str, List[str]], reg: Optional[str], tgt: Optional[str], sign: int) -> Tuple[str, str]:
    if reg is None or tgt is None or reg == tgt:
        return "not_applicable", ""
    e = db.get((reg, tgt))
    if e is not None:
        if e["stim"] and e["inh"]:
            return "supported_mixed", ",".join(sorted(e["sources"])[:4])
        if (sign == 1) == e["stim"] and (e["stim"] or e["inh"]):
            return "supported", ",".join(sorted(e["sources"])[:4])
        if e["stim"] or e["inh"]:
            return "sign_conflict", ",".join(sorted(e["sources"])[:4])
        return "unsigned", ",".join(sorted(e["sources"])[:4])
    if (tgt, reg) in db:
        return "reverse_only", ""
    via = two_step(db, out, reg, tgt, sign)
    if via:
        return "indirect", ",".join(via[:4])
    return "absent", ""


def two_step(db: Dict[Pair, Dict[str, Any]], out: Dict[str, List[str]], reg: str, tgt: str, sign: int) -> List[str]:
    found = []
    for m in out.get(reg, []):
        a, b = sign_of(db.get((reg, m))), sign_of(db.get((m, tgt)))
        if a is not None and b is not None and a * b == sign and m not in (reg, tgt):
            found.append(m)
    return sorted(found, key=lambda m: -(len(db[(reg, m)]["sources"]) + len(db[(m, tgt)]["sources"])))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--signaling", type=Path, required=True)
    ap.add_argument("--tf-target", type=Path, required=True)
    ap.add_argument("--out", type=Path, default=Path("docs/results/cellgemma_cases_database_check"))
    a = ap.parse_args()
    db = load_db([a.signaling, a.tf_target])
    out: Dict[str, List[str]] = collections.defaultdict(list)
    for (s, t) in db:
        out[s].append(t)
    print(f"{len(db)} directed database edges loaded")
    rows: List[Dict[str, Any]] = []
    summary: Dict[str, Any] = {}
    for case in cc.CASES:
        edges = cc.load_edges(case)
        nodes = sorted({g for e in edges for g in (e.regulator, e.target)})
        looked = {g: LOOKUP.get(g, g) for g in nodes}
        table: Set[Pair] = {(e.regulator, e.target) for e in edges}
        for e in edges:
            v, note = verdict(db, out, looked[e.regulator], looked[e.target], e.sign)
            rows.append({"case": case, "regulator": e.regulator, "target": e.target, "sign": e.sign, "tier": e.tier, "confidence": e.confidence,
                         "verdict": v, "database_resources_or_intermediates": note, "basis": e.basis})
        # chance baseline: ordered pairs of this node set that are not edges of the table
        pairs = [(r, t) for r in nodes for t in nodes if r != t and (r, t) not in table and looked[r] and looked[t]]
        direct = sum(1 for r, t in pairs if (looked[r], looked[t]) in db)
        indirect_rand = sum(1 for r, t in pairs for s in (1, -1) if two_step(db, out, looked[r], looked[t], s)) / (2 * len(pairs))
        # database edges among these genes that the table lacks (either orientation), with at least two resources
        extra = []
        for r, t in pairs:
            d = db.get((looked[r], looked[t]))
            if d is not None and len(d["sources"]) >= 2 and sign_of(d) is not None and (t, r) not in table:
                extra.append((len(d["sources"]), r, t, sign_of(d), ",".join(sorted(d["sources"])[:3])))
        extra.sort(reverse=True)
        summary[case] = {"genes": len(nodes), "pairs_not_in_table": len(pairs), "direct_rate_other_pairs": direct / len(pairs),
                         "two_step_rate_other_pairs": indirect_rand, "extra": extra}
    out_tsv = a.out.with_suffix(".tsv")
    with open(out_tsv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    with open(a.out.with_suffix(".extra.tsv"), "w") as fh:
        fh.write("case\tresources\tregulator\ttarget\tdatabase_sign\tfirst_resources\n")
        for case, s in summary.items():
            for n, r, t, sg, src in s["extra"]:
                fh.write(f"{case}\t{n}\t{r}\t{t}\t{sg}\t{src}\n")
    write_report(a.out.with_suffix(".md"), rows, summary, len(db))
    print(f"wrote {out_tsv} and the report")


def write_report(path: Path, rows: List[Dict[str, Any]], summary: Dict[str, Any], n_db: int) -> None:
    order = ["supported", "supported_mixed", "unsigned", "indirect", "absent", "reverse_only", "sign_conflict", "not_applicable"]
    lines = ["# Curated CellGemma-report networks against OmniPath", "",
             f"{n_db:,} directed OmniPath edges (signalling: omnipath, pathwayextra, kinaseextra, ligrecextra; TF-target: CollecTRI). Generated by `scripts/check_cases_against_omnipath.py`; "
             "per-edge verdicts in `cellgemma_cases_database_check.tsv`, database edges the tables lack in `cellgemma_cases_database_check.extra.tsv`. "
             "Tier `DB` edges were added from this database, so they are supported by construction; the report of the tables before the revision is `cellgemma_cases_database_check_original.md`.", ""]
    for case in summary:
        rs = [r for r in rows if r["case"] == case]
        s = summary[case]
        lines += [f"## {case}", "", f"{len(rs)} curated edges among {s['genes']} nodes. For comparison, an ordered gene pair of the same node set that is *not* an edge of the table has a direct database edge "
                  f"in {100 * s['direct_rate_other_pairs']:.1f}% of cases and a sign-consistent two-step path in {100 * s['two_step_rate_other_pairs']:.0f}%.", "",
                  "| group | edges | " + " | ".join(order) + " |", "|---|---|" + "---|" * len(order)]
        groups = [("all", rs)] + [(f"tier {t}", [r for r in rs if r["tier"] == t]) for t in ("T1", "T2", "T3", "DB")] + \
                 [(f"confidence {c}", [r for r in rs if r["confidence"] == c]) for c in ("high", "medium", "low")]
        for name, g in groups:
            if not g:
                continue
            c = collections.Counter(r["verdict"] for r in g)
            lines.append(f"| {name} | {len(g)} | " + " | ".join(str(c.get(k, 0)) for k in order) + " |")
        lines += ["", "Edges without direct database support:", "", "| edge | sign | tier | confidence | verdict | via / note |", "|---|---|---|---|---|---|"]
        for r in rs:
            if r["verdict"] not in ("supported", "not_applicable"):
                lines.append(f"| {r['regulator']} -> {r['target']} | {'+' if r['sign'] > 0 else '-'} | {r['tier']} | {r['confidence']} | {r['verdict']} | {r['database_resources_or_intermediates']} |")
        lines += ["", f"Database edges between these genes with at least two resources that the table lacks: {len(s['extra'])} (first 25 by number of resources):", "",
                  "| regulator | target | database sign | resources | first resources |", "|---|---|---|---|---|"]
        for n, r, t, sg, src in s["extra"][:25]:
            lines.append(f"| {r} | {t} | {'+' if sg > 0 else '-'} | {n} | {src} |")
        lines.append("")
    path.write_text("\n".join(lines))


if __name__ == "__main__":
    main()
