# Consolidated CellGemma pathway data

Generated 2026-12-06 02:04 by `scripts/consolidate_cellgemma_data.py` (re-run it when runs finish).

- `perturbations.tsv`: one row per perturbation x set x decoder x condition (columns in the script docstring).
- `profiles.npz`: matrices per set (keys `<set>__...`, see the docstring); load with `numpy.load`.

| set | genes | CellGemma knockdowns (links) | measured Replogle rows | OmniPath edges | drugs |
|---|---|---|---|---|---|
| trna | 29 | 28 | 29 | 35 | tahoe: 3, k562: 3 |
| nfkb | 59 | 59 | 5 | 635 | tahoe: 13, k562: 13 |
| ddr | 117 | 117 | 37 | 570 | tahoe: 13, k562: 13 |
| jakstat | 54 | 54 | 9 | 688 | tahoe: 13, k562: 13 |

447 perturbation rows. K562 knockdown runs use the k562 decoder and K562 control cell; drug runs: tahoe = A549 control cells, k562 = K562 control cell with the CRISPRi decoder, sciplex = K562 control cell with the SciPlex decoder.
