"""
Fixes, before any generation, the regulators, readout genes and reference edges of the regulon-style CellGemma test (docs/TODO.md, "regulon-style test of stress-response regulators").

    python -I scripts/cellgemma_stress_regulators_select.py --model data/downloads/cellgemma/model --omnipath data/downloads/omnipath --out examples/cellgemma_stress_regulators

Rule (written 2026-12-06, not changed after seeing results): a candidate regulator is kept when its gene is in CellGemma's K562 panel and in its knowledge-graph sentences, and
it has at least 10 signed (stimulating xor inhibiting) OmniPath TF-target edges (CollecTRI / DoRothEA) to panel genes. Readouts: targets of the kept regulators that are in the panel and the
knowledge graph, taken round-robin over the regulators in order of OmniPath curation effort (then symbol) until 150 genes. Reference = the signed edges regulator -> readout.
Writes ``selection.json`` (the decision, with the dropped candidates and why), ``reference_edges.tsv`` and ``set.json`` (the pilot's set file: perturbed regulators + readouts).
"""
from __future__ import annotations

import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path

CANDIDATES = {                       # branch -> regulators, fixed before the run
    "integrated stress response": ["ATF4", "DDIT3", "ATF3"],
    "unfolded protein response": ["ATF6", "XBP1"],
    "heat shock": ["HSF1"],
    "p53 / DNA damage": ["TP53"],
    "oxidative stress": ["NFE2L2", "FOXO3"],
    "C/EBP stress": ["CEBPB"],
}
MIN_TARGETS, CAP = 10, 150


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--model", type=Path, required=True)
    ap.add_argument("--omnipath", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    panel = {g.upper() for g in json.load(open(a.model / "controls_sample.json"))["k562"]["genes"]}
    kg = {g.upper() for g in json.load(open(a.model / "kg_sentences.json"))}
    edges: dict = defaultdict(dict)
    with open(a.omnipath / "tf_target_interactions.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            s, t = r["source_genesymbol"].upper(), r["target_genesymbol"].upper()
            stim, inh = r["is_stimulation"] == "True", r["is_inhibition"] == "True"
            if s != t and t in panel and t in kg and stim != inh:
                eff = int(r["curation_effort"] or 0)
                if t not in edges[s] or eff > edges[s][t][1]:
                    edges[s][t] = (1 if stim else -1, eff)
    kept, dropped = [], []
    for branch, regs in CANDIDATES.items():
        for g in regs:
            n = len(edges.get(g, {}))
            why = "" if g in panel and g in kg and n >= MIN_TARGETS else (f"not in the K562 panel" if g not in panel else "not in the knowledge graph" if g not in kg else f"only {n} signed targets")
            (dropped if why else kept).append({"gene": g, "branch": branch, "signed_targets_in_panel": n} | ({"reason": why} if why else {}))
    regs = [k["gene"] for k in kept]
    ranked = {g: sorted((t for t in edges[g] if t not in regs), key=lambda t: (-edges[g][t][1], t)) for g in regs}
    readouts: list = []
    i = 0
    while len(readouts) < CAP and any(i < len(v) for v in ranked.values()):
        for g in regs:
            if i < len(ranked[g]) and ranked[g][i] not in readouts and len(readouts) < CAP:
                readouts.append(ranked[g][i])
        i += 1
    ref = [(g, t, edges[g][t][0]) for g in regs for t in readouts if t in edges[g]]
    a.out.mkdir(parents=True, exist_ok=True)
    (a.out / "selection.json").write_text(json.dumps({"rule": f"in panel and knowledge graph, >= {MIN_TARGETS} signed OmniPath TF-target edges to panel genes; readouts round-robin by curation effort, cap {CAP}",
                                                       "regulators": kept, "dropped": dropped, "readouts": readouts, "reference_edges": len(ref)}, indent=1))
    with open(a.out / "reference_edges.tsv", "w") as fh:
        fh.write("regulator\ttarget\tsign\n" + "".join(f"{g}\t{t}\t{s}\n" for g, t, s in ref))
    (a.out / "set.json").write_text(json.dumps({"stress_regulons": {"genes": regs + readouts, "perturbed": regs}}, indent=1))
    print(f"{len(regs)} regulators {regs}; dropped {[(d['gene'], d['reason']) for d in dropped]}; {len(readouts)} readouts; {len(ref)} reference edges")


if __name__ == "__main__":
    main()
