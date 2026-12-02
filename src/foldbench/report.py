"""Report assembly: fixed conventions, cohort sensitivity, machine-readable JSON.

``build_report`` is pure: same inputs -> same JSON bytes (dicts are ordered
deterministically).  The CLI writes the JSON and renders a self-contained HTML
view of it; HTML is presentation only, never the record.
"""

from __future__ import annotations

import random
from typing import Any, Mapping, Sequence

from .adapters import boltz_community636 as boltz
from .common import Record
from .data import FrozenBundle
from .metrics import GroupedMetric, bootstrap_ci, grouped_metric, pearson

# The convention matrix M0 pinned: prediction fields x cohort definitions.
DEFAULT_PREDICTIONS = ("raw", "mw_corrected_csv", "mw_corrected_cli", "model1", "model2")
DEFAULT_METRICS = ("pearson", "spearman")

# Default bootstrap settings for the ranking-stability section.  The seed is
# part of the convention: same data -> same intervals, no per-run randomness.
BOOTSTRAP_ITERATIONS = 2000
BOOTSTRAP_SEED = 20261130


def build_report(
    records: Sequence[Record],
    bundle: FrozenBundle | None = None,
    adapter_name: str = "boltz-community636",
    predictions: Sequence[str] = DEFAULT_PREDICTIONS,
    metrics: Sequence[str] = DEFAULT_METRICS,
    excluded_ids: Mapping[str, Mapping[str, str]] | None = None,
    reference_mix: Mapping[str, int] | None = None,
    bootstrap: bool = False,
    iterations: int = BOOTSTRAP_ITERATIONS,
    seed: int = BOOTSTRAP_SEED,
) -> dict[str, Any]:
    """Evaluate every prediction field on the full cohort and the retained cohort.

    ``excluded_ids`` maps id -> {'target': ..., 'type': ...} as produced by the
    identity check; those records are dropped from the ``retained`` view only.
    ``reference_mix`` optionally adds a weighted aggregate at a fixed target
    weight (e.g. the original 17:123 mix) for cohort-sensitivity rows.
    ``bootstrap`` adds a per-target ranking-stability section (fixed seed).
    """
    excluded_ids = excluded_ids or {}
    retained = [r for r in records if r.id not in excluded_ids]
    report: dict[str, Any] = {
        "foldbench_version": _version(),
        "adapter": adapter_name,
        "inputs": dict(bundle.files) if bundle else {},
        "cohort": {
            "total": len(records),
            "excluded": len(excluded_ids),
            "retained": len(retained),
            "per_target_total": _counts(records),
            "per_target_retained": _counts(retained),
        },
        "excluded_ids": dict(sorted(excluded_ids.items())),
        "matrix": {},
        "retained": {},
    }
    for prediction in predictions:
        report["matrix"][prediction] = {}
        report["retained"][prediction] = {}
        for cohort_name, cohort in (("matrix", records), ("retained", retained)):
            groups = boltz.groups(cohort, prediction)
            for metric in metrics:
                result = grouped_metric(groups, metric)
                row = _as_dict(result)
                if cohort_name == "retained" and reference_mix is not None:
                    # Report the weighted aggregate at the fixed reference mix
                    # only for targets present in the mix.
                    mix = {t: n for t, n in reference_mix.items() if t in result.per_target}
                    if mix and set(mix) == set(reference_mix):
                        at_mix = grouped_metric(groups, metric, weights=mix)
                        row["weighted_at_reference_mix"] = at_mix.weighted
                report[cohort_name][prediction][metric] = row
    if bootstrap:
        report["bootstrap"] = _bootstrap_section(
            records, retained, predictions, iterations=iterations, seed=seed
        )
    return report


def _bootstrap_section(
    records: Sequence[Record],
    retained: Sequence[Record],
    predictions: Sequence[str],
    iterations: int,
    seed: int,
) -> dict[str, Any]:
    """Per-target bootstrap intervals for Pearson R, full and retained cohorts.

    Rows are resampled within each target with replacement.  The section is a
    ranking-stability diagnostic for the frozen cohort, not a population claim.
    """
    section: dict[str, Any] = {}
    for prediction in predictions:
        section[prediction] = {}
        for cohort_name, cohort in (("full", records), ("retained", retained)):
            groups = boltz.groups(cohort, prediction)
            per_target = {}
            for target, (xs, ys) in sorted(groups.items()):
                if len(xs) < 3:
                    # n=2: every resample either keeps both rows (same r) or
                    # collapses to one row (r undefined). An interval would be
                    # meaningless; report the point only.
                    per_target[target] = {"n": len(xs), "note": "too few rows for a bootstrap interval"}
                    continue
                rng = random.Random(seed)
                interval = bootstrap_ci(
                    xs, ys, pearson, rng=rng, iterations=iterations
                )
                interval["n"] = len(xs)
                per_target[target] = interval
            section[prediction][cohort_name] = per_target
    return section


def _version() -> str:
    from . import __version__

    return __version__


def _counts(records: Sequence[Record]) -> dict[str, int]:
    counts: dict[str, int] = {}
    for record in records:
        counts[record.target] = counts.get(record.target, 0) + 1
    return dict(sorted(counts.items()))


def _as_dict(result: GroupedMetric) -> dict[str, Any]:
    return {
        "n": dict(result.n),
        "per_target": dict(result.per_target),
        "uniform": result.uniform,
        "weighted": result.weighted,
    }


def compare_with_reference(
    report: Mapping[str, Any],
    reference: Mapping[str, Any],
    paths: Sequence[tuple[str, ...]],
    tol: float = 1e-12,
) -> dict[str, float]:
    """Max |report - reference| over named JSON paths; caller asserts <= tol."""
    errors: dict[str, float] = {}
    for path in paths:
        try:
            expected = _dig(reference, path)
            actual = _dig(report, path)
        except KeyError:
            continue  # reference lacks this cell; not an error
        errors["/".join(path)] = abs(float(actual) - float(expected))
    return errors


def _dig(data: Mapping[str, Any], path: Sequence[str]) -> Any:
    node: Any = data
    for key in path:
        node = node[key]
    return node
