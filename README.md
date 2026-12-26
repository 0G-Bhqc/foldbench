# foldbench

[![tests](https://github.com/0G-Bhqc/foldbench/actions/workflows/tests.yml/badge.svg)](https://github.com/0G-Bhqc/foldbench/actions/workflows/tests.yml)
[![Python](https://img.shields.io/badge/Python-3.10%2B-green.svg)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Code of conduct](https://img.shields.io/badge/Code%20of%20Conduct-Contributor%20Covenant-ff69b4.svg)](.github/CODE_OF_CONDUCT.md)
[![Contributing](https://img.shields.io/badge/Contributing-Welcome-brightgreen.svg)](CONTRIBUTING.md)
[![Security](https://img.shields.io/badge/Security-Policy-blue.svg)](SECURITY.md)

**A reproduction layer for structure-prediction scoring.** Not a leaderboard.

foldbench rescores frozen, SHA-256-pinned prediction artifacts under explicit,
named conventions — and attributes differences between conventions instead of
chasing a single headline number. Every emitted number traces back to frozen
inputs, fixed code, and a declared aggregation rule.

- **No models are run.** foldbench consumes published prediction outputs; it
  never executes inference and never fits a parameter.
- **Conventions are first-class.** `uniform` (target-equal-weight) and
  `weighted` (compound-count) aggregations are reported side by side, plus
  cohort sensitivity at a reference mix; pooled correlations are never
  silently substituted.
- **Optional chemistry.** Identity checks (stereochemistry-only vs. molecular
  graph differences) use RDKit via the `chem` extra; everything else is
  dependency-free CPython.

## Install

From a checkout (foldbench is not on PyPI yet):

```bash
pip install .            # core: metrics, adapters, CLI
pip install '.[chem]'    # + RDKit identity checks
pip install '.[test]'    # + pytest/numpy for the suite
```

## Usage

```bash
foldbench verify <bundle-dir>                 # hash-check and parse frozen inputs
foldbench report <bundle-dir> \
    --identity identity-audit.json \
    --bootstrap \
    --json report.json --html report.html     # rescore + stability + report
foldbench pxm <pkg-dir> --track all --json report.json
    # rescore PXMeter structure tracks: rmsd (default), dockq, lddt, or all
foldbench foldbench-raw <pkg-dir> --model-dir Protenix-v1 --json out.json
    # rescore the external FoldBench raw per-prediction CSVs
foldbench runs-n-poses <pkg-dir> --csv Protenix-v1.csv
    # per-pose protein-ligand metrics across pose-selection rules
foldbench compare <pkg-dir> [--rnp-csv ...] [--fbr-family ...]
    # three-block convention-comparison report (no leaderboard)
foldbench manifest <dir> <file...>            # pin files with SHA-256
```

A *bundle* is a directory containing the frozen files plus a `manifest.json`
listing each file's SHA-256 (generate with `foldbench manifest`). The
`boltz-community636` adapter consumes the frozen CASP16 #636 community
predictions; see `docs/datasets.md` for how to fetch them and what the
reference numbers are.

## Status

- **M0 (done)**: independent re-audit of Boltz #636 —
  `artifacts/foldbench/m0-636-20261130/`.
- **M1 (v0.1.0)**: package with frozen-data loader, convention
  matrix + bootstrap ranking stability, Boltz-2 adapter, JSON + HTML reports,
  and a full-cohort regression test reproducing the M0 audit to `1e-12`.
- **M2 (pre-research, v0.2.0)**: PXMeter structure track — `foldbench pxm`
  rescores official packages and reconciles **8,712 published rows / 33,188
  numbers** across six frozen PXMeter packages (Ligand, PXM-2024, Ab-Ag,
  PXM-2025, PXM-2025-H2, Legacy) to `5e-05` —
  `artifacts/foldbench/m2-pxm-recon-20261201/` and
  `artifacts/foldbench/m2-multipkg-20261201/`. Covers RMSD (with all 17
  PoseBusters per-check rates), DockQ and LDDT, 5–7 models, DNA/RNA/protein
  eval types and antibody/peptide subsets. Row keys include `eval_dataset`,
  `eval_type` and `subset`; PXM-Legacy mixes two datasets in one table and
  would silently lose 54 rows without that dimension. The DockQ track exposes
  two published success rates side by side; their gap is dataset-dependent.
  A cross-package ranking-fragility analysis is at
  `artifacts/foldbench/m2-ranking-fragility-20261201/`: the RMSD `best`-ranker
  champion stays first under only 39% of other rankers on average, and
  geometric accuracy vs PoseBusters validity rank models almost independently
  (Kendall τ 0.41). Two further downloads are raw-only and not
  `pxm`-compatible.
- **M3 (v0.3.0, corrected v0.3.1)**: raw-data layers for both raw-only packages —
  `artifacts/foldbench/m3-raw-layer-20261202/`. `foldbench foldbench-raw`
  rescores the external FoldBench benchmark's per-prediction CSVs (9 families,
  2 Protenix versions) under an explicit convention: no summary rows exist in
  the package. Under the same drop-missing convention as the upstream
  pipeline, the independent numbers still sit above the upstream README
  leaderboard (Protenix-v1: PP +7.1, Ab-Ag +17.6, Ligand +12.2 pp) — the gap
  is **not attributed**: the failed/missing-prediction denominator effect
  (their issue #23) and pdb-level aggregation were both tested and cannot
  explain it, and the README's "released after 2023-01" cohort is not
  reconstructable from the package (no release dates in the CSVs). foldbench
  reports the delta and states what remains unexplained, not a reproduction
  claim. `foldbench runs-n-poses` summarizes per-pose protein-ligand metrics
  and exposes pose-selection sensitivity: the rank-best headline trails the
  in-package oracle (min-RMSD over published candidates) by ~10 pp on both
  packages. Chai: no published results-level package exists (only 427 raw
  prediction PDBs for PoseBusters); a structure-level adapter would need
  PoseBusters reference data + RDKit and is tracked upstream in chai-lab#280
  — deferred.
- **M4 (v0.4.0)**: `foldbench compare` — a three-block convention-comparison
  report, not a leaderboard. Every rate carries successes and an explicit
  denominator; the blocks never merge: (1) *selection* — same units under
  different pose/interface selection rules, with the spread labeled as
  selection sensitivity; (2) *denominator* — same selection with missing
  units counted as failures vs excluded, coverage reported next to every
  rate; (3) *external* — published outside numbers, each tagged
  `reconciled` / `partially_comparable` / `not_comparable` and never
  merged with foldbench's own rates. Cross-model comparisons run only over
  the common unit key set (stated size) and declare no winner. JSON +
  self-contained HTML; golden-fixture tests pin the no-winner invariants.
- **Version trail** (`git log` + `pyproject.toml`): `0.2.0` (31d7cec) →
  `0.3.0` (c91ae9f) → `0.3.1` (eb467e9) → `0.4.0` (0933460), carried
  unchanged through the docs commit `6b764bb` and the CI commit `fdec48e`;
  current `pyproject.toml` declares `version = "0.4.0"`.
- M2 note: Protenix has no affinity head (structure metrics only), so the
  original "Protenix affinity adapter" plan was replaced by this track.

Report/audit entry points: the offline protein-report deliverable — compare
contract checks, family/target-queue audit and rerun commands — is documented in
[`docs/protein-report/README.md`](docs/protein-report/README.md) (main report:
[`comparability-report.md`](docs/protein-report/comparability-report.md)).
CI (badge above) runs the pytest suite plus the offline protein-report checks on
`ubuntu-latest` and `windows-latest` via
[`.github/workflows/tests.yml`](.github/workflows/tests.yml).

## Community and support

- Bugs, feature proposals, and usage questions: [GitHub Issues](https://github.com/0G-Bhqc/foldbench/issues)
- Development setup, test expectations, and PR structure: [CONTRIBUTING.md](CONTRIBUTING.md)
- Private vulnerability reports: [SECURITY.md](SECURITY.md)
- Community behavior: [CODE_OF_CONDUCT.md](.github/CODE_OF_CONDUCT.md)
- Use synthetic or explicitly redistributable fixtures in public reports.

## License

MIT — see [LICENSE](LICENSE).
