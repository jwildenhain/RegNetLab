# Python API and command line

> Moved from the project README on 2026-12-06. The text is as it was, except that links now point at the repository on GitHub.

### Python quickstart
```python
from grn_sim import GeneNetwork, PerturbationSimulator, SimpleToGeneral, TopologyType, evaluate_inference

# a random 12-gene scale-free network, perturbed one gene at a time (1% measurement noise)
net = GeneNetwork.create(n=12, k_av=1.8, net_type=TopologyType.POWER_LAW, seed=1)
experiment = PerturbationSimulator(perturbation_factor=2.0, measurement_noise=0.01).run(net, seed=1)

# reverse-engineer the network from the 12 x 12 responses X and perturbations U, then compare with the truth
result = SimpleToGeneral().fit(experiment.X, experiment.U)
metrics = evaluate_inference(experiment.true_matrix, result.adjacency_pred)
print(f"{result.total_predicted_edges} edges predicted: coverage {metrics.coverage_pct:.0f}%, "
      f"FDR {metrics.fp_per_inferred_pct:.0f}%, F1 {metrics.f1_score:.2f}")     # 30 edges predicted: coverage 78%, FDR 70%, F1 0.37
```
The other algorithms (`NIRAlgorithm`, `FastSVD`, `VotingEnsemble`, `CellBoxNeuralODE`, `GENIE3Algorithm`, ...) are in
`grn_sim.inference` and share the same `fit(X, U)` interface.
