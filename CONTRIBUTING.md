# Contributing to foldbench

foldbench is a reproducibility and rescoring layer, not a leaderboard. It
consumes frozen prediction artifacts and makes aggregation conventions,
denominators, and comparability limits explicit.

## Before you start

Read [README.md](README.md), [docs/datasets.md](docs/datasets.md), and
[docs/protein-report/README.md](docs/protein-report/README.md). Open an issue
before adding an adapter, changing a metric convention, or altering report
contracts.

Do not:

- fetch or redistribute prediction artifacts without the appropriate rights;
- replace frozen inputs or edit archived outputs to reproduce a headline number;
- hide missing units, denominators, cohort restrictions, or incompatible tracks;
- merge external numbers with internally computed rates;
- claim a model ranking or scientific conclusion that the analysis does not
  support.

## Development setup

Python 3.10+ is recommended for the core package. From the repository root:

```bash
python -m pip install -e '.[test]'
python -m pytest
python docs/protein-report/test_protein_report.py
```

Use synthetic or explicitly licensed fixtures. Metric and adapter changes need
tests for known-answer cases, missing data, and aggregation boundaries. Numerical
comparisons should state their tolerance and explain any platform sensitivity.

## Pull requests

Use a focused branch and this description structure:

1. **Summary** — problem and proposed change.
2. **Scope** — affected adapters/metrics and explicit non-goals.
3. **Validation** — commands, data provenance, environment, results, and skips.
4. **Limitations** — unverified datasets, numerical tolerances, or conclusions.
5. **AI assistance** — tools used and their role.

CI must pass. Keep generated reports self-contained where practical and state
whether a number is reconciled, partially comparable, or not comparable. Report
security issues privately via [SECURITY.md](SECURITY.md).
