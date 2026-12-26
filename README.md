# foldbench

**Rescore frozen structure-prediction artifacts under explicit conventions—and see how much the answer changes when the convention changes.**

foldbench is a **reproduction and convention-audit layer, not a leaderboard**. It consumes published prediction outputs, pins inputs with SHA-256, and reports selection sensitivity, missing-data denominators, and external comparability side by side. It does not run models or fit parameters.

[Run the offline example](#five-minute-example) · [Frozen bundles](#rescore-a-frozen-bundle) · [Evidence](#evidence--maturity) · [Boundaries](#boundaries) · [Contribute](#contribute)

[![Tests](https://github.com/0G-Bhqc/foldbench/actions/workflows/tests.yml/badge.svg)](https://github.com/0G-Bhqc/foldbench/actions/workflows/tests.yml)
[![Python 3.10+](https://img.shields.io/badge/Python-3.10%2B-green.svg)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

```text
frozen predictions + explicit metric convention
                    ↓
       selection / denominator / external blocks
                    ↓
 JSON + self-contained HTML with provenance
```

## Five-minute example

No installation, network, model, or external dataset is needed. This example uses the repository’s **synthetic** bundle:

```bash
git clone https://github.com/0G-Bhqc/foldbench.git
cd foldbench
python -I -B docs/protein-report/offline_example.py --out-dir ../foldbench-demo-out
```

Expected terminal summary:

```text
SYNTHETIC offline example (not a leaderboard; no real benchmark data)
blocks: selection, denominator, external, cross_model
selection rank: 2/3; oracle: 3/3; first valid row: 1/3
denominator drop-missing: 1/2; missing-as-failure: 1/3
edge checks: zero-denominator undefined; unknown status rejected; ...
```

Open `../foldbench-demo-out/synthetic-report.html`. The output directory also contains `synthetic-report.json`, `synthetic-run-meta.json`, and `edge-checks.json`.

The example demonstrates the report contract and edge cases. It does **not** reproduce metrics from three-dimensional coordinates; real frozen-package reconciliation is a separate evidence track described below.

## Rescore a frozen bundle

Install from a checkout (the package is not on PyPI yet):

```bash
python -m pip install .
python -m pip install '.[chem]'   # optional RDKit identity checks
```

A bundle is a directory of frozen inputs plus a SHA-256 `manifest.json`:

```bash
foldbench manifest <bundle-dir> <file...>
foldbench verify <bundle-dir>
foldbench report <bundle-dir> \
  --identity identity-audit.json \
  --bootstrap \
  --json report.json --html report.html
```

`verify` checks hashes and parses inputs. `report` rescores them under named conventions and produces JSON plus an offline HTML report. The `boltz-community636` adapter targets the frozen CASP16 #636 community predictions; see [datasets](docs/datasets.md).

For published structure-scoring packages:

```bash
foldbench pxm <pkg-dir> --track all --json report.json
foldbench foldbench-raw <pkg-dir> --model-dir Protenix-v1 --json out.json
foldbench runs-n-poses <pkg-dir> --csv Protenix-v1.csv
foldbench compare <pkg-dir> --json report.json
```

## What the report keeps separate

| Block | Question answered |
|---|---|
| **Selection** | How much does the result change across pose or interface selection rules? |
| **Denominator** | What happens when missing units are excluded versus counted as failures? |
| **External** | Which published numbers are reconciled, partially comparable, or not comparable? |
| **Cross-model** | What do models score over the same common unit set, without declaring a winner? |

Rates carry successes and explicit denominators. External numbers are tagged and never silently merged with foldbench’s own rates.

## Evidence & maturity

| Capability | Status | Evidence / scope |
|---|---|---|
| Synthetic report contract | Verified offline | Included example; edge cases pinned by tests |
| Boltz #636 reproduction | Verified offline | Full-cohort regression matches the M0 audit to `1e-12` |
| PXMeter reconciliation | Verified offline | 8,712 rows / 33,188 numbers across six frozen packages; maximum deviation `5e-05` |
| Raw FoldBench rescoring | Implemented | Reports deltas; remaining upstream gap is explicitly unattributed |
| Convention comparison | Verified offline | Golden fixtures pin no-winner and denominator invariants |
| Model inference | **Not provided** | Consumes frozen artifacts only |

The external FoldBench raw-package discrepancy is **not** a reproduction claim. Tested denominator and aggregation explanations do not fully account for it; foldbench reports the residual and its limits. See the [comparability report](docs/protein-report/comparability-report.md).

## Boundaries

- **Not the external FoldBench leaderboard.** This repository is an independent scoring and audit layer; it is not affiliated with the external benchmark’s organizers.
- **Not a model runner.** Prediction generation, dataset licensing, and inference compute remain outside the package.
- **Conventions matter.** `uniform` and `weighted` aggregations answer different questions; pooled correlations are not silently substituted for cohort-level results.
- **Chemistry is optional.** RDKit identity checks require the `chem` extra; core reporting uses CPython’s standard library.
- **Synthetic fixtures are teaching data.** Do not present their numbers as biological or benchmark results.

## Documentation

| Document | Purpose |
|---|---|
| [Protein-report guide](docs/protein-report/README.md) | Offline example, report blocks, and rerun commands |
| [Comparability report](docs/protein-report/comparability-report.md) | Contract checks and current findings |
| [Datasets](docs/datasets.md) | Frozen-package provenance and reference numbers |
| [Conventions](docs/conventions.md) | Aggregation and comparability rules |
| [CONTRIBUTING.md](CONTRIBUTING.md) | Development setup and PR expectations |

## Contribute

Good first contributions include:

- adding an adapter for a published, redistributable prediction package;
- adding a golden fixture for a metric or denominator edge case;
- improving HTML report readability without changing its evidence contract;
- documenting a convention mismatch with a reproducible minimal example.

Open an issue before changing metric conventions, report contracts, or adapters. Run the offline example and test suite, and keep real datasets out of public fixtures unless redistribution is permitted.

Issues: [GitHub Issues](https://github.com/0G-Bhqc/foldbench/issues) · Security: [SECURITY.md](SECURITY.md) · Conduct: [CODE_OF_CONDUCT.md](.github/CODE_OF_CONDUCT.md)

## Cite

```bibtex
@software{foldbench2026,
  author = {0G-Bhqc},
  title = {foldbench: Convention-Aware Reproduction of Structure-Prediction Scoring},
  year = {2026},
  url = {https://github.com/0G-Bhqc/foldbench}
}
```

## License & third-party data

The software is [MIT licensed](LICENSE). The included synthetic bundle is fictional teaching data. External prediction packages are not redistributed by this project and retain their original authors’ rights; see [datasets](docs/datasets.md).
