"""Opening a run from the archive and pressing "Resolve" (POST /api/infer) failed with a 500 ('NoneType' object has no attribute 'X'): the loader copied the
state of whatever network was open before, whose experiment is that network's (or none). It must use the opened run's own measurements."""
import numpy as np
import pytest

from grn_sim.web import server


@pytest.fixture
def two_runs(tmp_path, monkeypatch):
    monkeypatch.setenv("RGN_DB_PATH", str(tmp_path / "t.sqlite"))
    saved_state, saved_store = dict(server.CURRENT_STATE), dict(server.SIMULATION_RUN_STORE)
    server._execute_simulation({"num_genes": 12, "topology": "random", "k_av": 1.8, "seed": 11})
    run_a = server.CURRENT_STATE["run_id"]
    x_a = np.array(server.CURRENT_STATE["experiment"].X)
    server.SIMULATION_RUN_STORE.clear()  # what a server restart does: run A is now only in the database
    server._execute_simulation({"num_genes": 8, "topology": "random", "k_av": 1.5, "seed": 5})  # the network open when A is opened
    yield run_a, x_a
    server.CURRENT_STATE.clear()
    server.CURRENT_STATE.update(saved_state)
    server.SIMULATION_RUN_STORE.clear()
    server.SIMULATION_RUN_STORE.update(saved_store)


def test_opening_an_archived_run_replaces_the_previous_experiment(two_runs):
    run_a, x_a = two_runs
    assert server._load_archived_run(run_a) is not None
    exp = server.CURRENT_STATE["experiment"]
    assert exp is not None and exp.X.shape == (12, 12), "the open network's own measurements, not the previous network's"
    assert np.allclose(exp.X, x_a, atol=1e-3)


def test_resolve_after_opening_an_archived_run_uses_that_run(two_runs):
    run_a, _ = two_runs
    server._load_archived_run(run_a)
    out = server._execute_inference(["by_chance", "mean_difference"])
    assert out["run_id"] == run_a
    assert set(out["metrics"]) == {"by_chance", "mean_difference"}
    assert len(out["pred_matrices"]["mean_difference"]) == 12


def test_resolve_without_measurements_is_a_clear_error_not_an_attribute_error(two_runs):
    run_a, _ = two_runs
    server._load_archived_run(run_a)
    server.CURRENT_STATE["experiment"] = None
    server.CURRENT_STATE["X"] = None
    server.CURRENT_STATE["U"] = None
    with pytest.raises(ValueError, match="Simulate Only"):
        server._execute_inference(["by_chance"])


def test_resolve_restores_the_experiment_from_the_state_payload(two_runs):
    run_a, x_a = two_runs
    server._load_archived_run(run_a)
    server.CURRENT_STATE["experiment"] = None            # a start-up network rebuilt from its payload only
    out = server._execute_inference(["by_chance"])
    assert out["run_id"] == run_a and np.allclose(server.CURRENT_STATE["experiment"].X, x_a, atol=1e-3)


def test_things_that_need_a_full_simulation_do_not_receive_the_measurements_only_object(two_runs):
    """An opened archive run keeps only X and U. The Perturb-seq export used to read ``experiment.reference_steady_state`` from it (HTTP 500), and the trajectory
    and gene-profile endpoints would have raised AttributeError instead of their LookupError."""
    run_a, _ = two_runs
    server._load_archived_run(run_a)
    assert server._simulated_experiment(server.CURRENT_STATE) is None
    with pytest.raises(LookupError):
        server._trajectory_payload(None, 0)
    with pytest.raises(LookupError):
        server._gene_profile_payload(None, "G1")
    data, filename = server._build_perturb_seq_h5ad_bytes(run_id=run_a, cells_per_condition=3, perturbation_mode="input")
    assert data and filename.endswith((".h5ad", ".npz")) and "perturb_seq" in filename


def test_a_state_with_a_real_simulation_is_still_served_in_full(two_runs):
    exp = server.CURRENT_STATE["experiment"]                # the 8-gene run simulated last in the fixture
    assert server._simulated_experiment(server.CURRENT_STATE) is exp
    assert server._trajectory_payload(None, 0)["perturbation"] == 0
