"""The curated CellGemma-report networks: valid edge tables, consistent variants, kinetics that reach a steady state, a runnable screen."""
import numpy as np
import pytest

from grn_sim.benchmarks import cellgemma_cases as cc


@pytest.mark.parametrize("case", sorted(cc.CASES))
def test_edge_tables_are_valid(case):
    edges = cc.load_edges(case)                           # raises on self loops, bad signs/tiers/confidence, duplicates
    assert len(edges) > 40
    assert all(e.basis.strip() for e in edges), "every edge states its basis"
    assert {e.tier for e in edges} <= {"T1", "T2", "T3", "DB"}
    assert all(e.database for e in edges), "every edge carries its database verdict"


@pytest.mark.parametrize("case", sorted(cc.CASES))
def test_supported_is_a_subset_of_extended_and_every_edge_has_database_support(case):
    supported = {(e.regulator, e.target, e.sign) for e in cc.select_edges(case, "supported")}
    extended = {(e.regulator, e.target, e.sign) for e in cc.select_edges(case, "extended")}
    assert supported < extended
    assert all(e.tier == "DB" or e.database in cc.DIRECT_VERDICTS for e in cc.select_edges(case, "supported"))
    assert all(e.tier != "T3" for e in cc.load_edges(case)), "hypothesis edges live in *_dropped_edges.tsv"
    assert all(e.db_families >= 5 for e in cc.load_edges(case) if e.tier == "DB")


def test_readout_genes_exist_and_gpnmb_reaches_its_surface_node():
    for case, readouts in cc.READOUTS.items():
        names, A, _ = cc.case_adjacency(case, "extended")
        assert all(r in names for r in readouts), case
    names, A, _ = cc.case_adjacency("gpnmb_thyroid", "supported")
    i = {g: k for k, g in enumerate(names)}
    assert A[i["MITF"], i["GPNMB"]] == 1 and A[i["MAPK3"], i["MITF"]] == -1
    assert A[i["GPNMB"], i["GPNMB_surf"]] == 1 and A[i["ADAM10"], i["GPNMB_surf"]] == -1
    assert "PPARA" not in names, "the model-predicted hypotheses were dropped after the database check"


@pytest.mark.parametrize("case", sorted(cc.CASES))
@pytest.mark.parametrize("variant", cc.VARIANTS)
def test_networks_build_with_a_steady_state(case, variant):
    net, names, edges, diag = cc.build_case(case, variant, seed=1)
    assert diag["converged"] and diag["steady"]
    assert net.topology.adjacency.shape == (len(names), len(names))
    assert int((net.topology.adjacency != 0).sum()) == len(edges)
    assert np.all(net.steady_state_unperturbed > 0)


def test_a_small_screen_runs_and_knocking_down_mtor_raises_gpnmb():
    for variant, threshold in (("supported", 0.05), ("extended", 0.1)):
        run, names, edges, _ = cc.run_case("gpnmb_thyroid", variant, seed=1, cells=20)
        s = run.screen
        g = names.index("GPNMB")
        k = {c[0]: i for i, c in enumerate(s.conditions) if len(c) == 1}
        assert s.total_effects[g, k[names.index("MTOR")]] > threshold      # mTORC1 restrains TFEB/TFE3, which drive GPNMB
        assert s.total_effects[g, k[names.index("MITF")]] < -0.1


def test_the_reports_lead_gene_needs_the_extended_variant():
    assert "EPHA2" not in cc.case_adjacency("gpnmb_thyroid", "supported")[0], "EPHA2 has no direct database edge in the direction of the table"
    assert "EPHA2" in cc.case_adjacency("gpnmb_thyroid", "extended")[0]


def _checker():
    import importlib.util
    from pathlib import Path

    spec = importlib.util.spec_from_file_location("check_omnipath", Path(__file__).resolve().parent.parent / "scripts" / "check_cases_against_omnipath.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_database_check_verdicts():
    chk = _checker()

    def e(stim, inh, n=1):
        return {"stim": stim, "inh": inh, "sources": {f"r{i}" for i in range(n)}, "effort": 1}
    db = {("A", "B"): e(True, False), ("A", "C"): e(True, True), ("A", "D"): e(False, False), ("A", "E"): e(False, True),
          ("F", "A"): e(True, False), ("A", "M"): e(True, False), ("M", "T"): e(False, True)}
    out = {"A": ["B", "C", "D", "E", "M"], "M": ["T"], "F": ["A"]}
    assert chk.verdict(db, out, "A", "B", 1)[0] == "supported"
    assert chk.verdict(db, out, "A", "C", -1)[0] == "supported_mixed"
    assert chk.verdict(db, out, "A", "D", 1)[0] == "unsigned"
    assert chk.verdict(db, out, "A", "E", 1)[0] == "sign_conflict"
    assert chk.verdict(db, out, "A", "F", 1)[0] == "reverse_only"
    assert chk.verdict(db, out, "A", "T", -1)[0] == "indirect"        # + then - = -
    assert chk.verdict(db, out, "A", "T", 1)[0] == "absent"
    assert chk.verdict(db, out, None, "B", 1)[0] == "not_applicable"


def _inducer_script():
    import importlib.util
    from pathlib import Path
    path = Path(__file__).resolve().parents[1] / "scripts" / "score_cellgemma_inducers.py"
    spec = importlib.util.spec_from_file_location("score_cellgemma_inducers", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_inducer_ranking_helpers():
    m = _inducer_script()
    # chain 0 -> 1 -> 2 where 0 represses 1 and 1 activates 2: knocking down 0 raises 1 and 2; knocking down 1 lowers 2
    S = np.zeros((3, 3))
    S[0, 1], S[1, 2] = -1.0, 1.0
    T = m.response_matrix(S, k=2)
    assert -T[2, 0] > 0 and -T[1, 0] > 0 and -T[2, 1] < 0
    # a 2-cycle of any strength is rescaled to spectral radius 0.8: the self-response is 1 / (1 - 0.8**2)
    cyc = m.response_matrix(np.array([[0.0, 5.0], [5.0, 0.0]]), k=None)
    assert cyc[0, 0] == pytest.approx(1.0 / (1.0 - m.RHO ** 2))
    # ranking metrics: a perfect predictor, a reversed one, a constant one
    true = np.array([0.5, 0.2, 0.0, -0.3, 0.05])
    good = m.ranking_metrics(true, true, 0.1)
    assert good["auroc"] == 1.0 and good["best_rank"] == 1 and good["top5_recall"] == 1.0 and good["spearman"] == pytest.approx(1.0)
    assert m.ranking_metrics(true, -true, 0.1)["auroc"] == 0.0
    flat = m.ranking_metrics(true, np.zeros(5), 0.1)
    assert flat["auroc"] == 0.5 and flat["spearman"] == 0.0
    assert m.ranking_metrics(np.array([0.0, 0.01, -0.02]), np.array([1.0, 0.0, 2.0]), 0.1)["auroc"] is None, "no inducer, no AUROC"
    # sign agreement: the two strongest true edges are recovered, one with the wrong sign
    A = np.zeros((3, 3))
    A[0, 1], A[1, 2] = 1.0, -1.0
    got = m.sign_agreement(np.array([[0, 2.0, 0], [0, 0, 1.5], [0, 0, 0]]), A, k=2)
    assert got == {"sign_agreement": 0.5, "edges_in_top_k": 2}
