# SYNTHETIC bundle — not real benchmark data

This directory is a **fabricated, clearly marked SYNTHETIC** input bundle used
only to exercise the existing `foldbench compare` interface offline.

- No row, score or identifier here comes from Protenix, PXMeter, FoldBench or
  any other real benchmark package.
- Target/chain/PDB identifiers are prefixed with `SYNTHETIC` so they cannot be
  mistaken for real structures.
- CSV columns mirror the schemas consumed by the existing adapters
  (`adapters/runs_n_poses.py`, `adapters/foldbench_raw.py`) as exercised in
  `tests/test_runs_n_poses.py` and `tests/test_foldbench_raw.py`.
- `manifest.json` pins SHA-256 of the three CSV files so `FrozenBundle.open`
  verifies them before parsing (the same frozen-input check as real packages).

| File | Purpose in the offline example |
|---|---|
| `Protenix-v1.csv` | model 1 per-pose rows: 4 poses (one with only blank RMSD, one unique to this model) |
| `Protenix-v0_5_0.csv` | model 2 per-pose rows: 3 poses, 2 shared with model 1 and 1 with only blank RMSD |
| `raw/Protenix-v1/interface_protein_protein_ost.csv` | 3 synthetic interfaces: 2 scored, 1 with only blank DockQ |

Synthetic expectations (computed by the existing adapters, not by this report):

- selection for model 1: `rank` 2/3, `min_rmsd` 3/3, `first` 1/3 (spread 66.6667 pp)
- denominator for model 1 family: drop-missing 1/2, missing-as-failure 1/3 (coverage 2, units 3)
- common pose keys across the two models: 3 (`SYNTHETIC-T1`, `SYNTHETIC-T2`, `SYNTHETIC-T3`);
  the model-1-only `SYNTHETIC-T4` is excluded from the common set.
