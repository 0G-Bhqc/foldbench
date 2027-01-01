"""Report assembly: fixed conventions, cohort sensitivity, machine-readable JSON.

``build_report`` is pure: same inputs -> same JSON bytes (dicts are ordered
deterministically).  The CLI writes the JSON and renders a self-contained HTML
view of it; HTML is presentation only, never the record.
"""

from __future__ import annotations

import json
import random
from pathlib import Path
from typing import Any, Mapping, Sequence

from .adapters import boltz_community636 as boltz
from .adapters import get as get_adapter
from .adapters import reference_mix as get_reference_mix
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


def render_html(report: Mapping[str, Any]) -> str:
    """Self-contained single-file HTML view of the JSON report."""
    rows = []
    for cohort in ("matrix", "retained"):
        for prediction, metrics in report[cohort].items():
            for metric, row in metrics.items():
                cells = "".join(
                    f"<td>{row['per_target'][t]:.6f}</td>" for t in sorted(row["per_target"])
                )
                extra = (
                    f"<td>{row['weighted_at_reference_mix']:.6f}</td>"
                    if "weighted_at_reference_mix" in row
                    else ""
                )
                rows.append(
                    f"<tr><td>{cohort}</td><td>{prediction}</td><td>{metric}</td>"
                    f"<td>{row['uniform']:.6f}</td><td>{row['weighted']:.6f}</td>"
                    f"{cells}{extra}</tr>"
                )
    boot_rows = []
    for prediction, cohorts in report.get("bootstrap", {}).items():
        for cohort_name, per_target in cohorts.items():
            for target, interval in sorted(per_target.items()):
                if "low" in interval:
                    boot_rows.append(
                        f"<tr><td>{prediction}</td><td>{cohort_name}</td><td>{target}</td>"
                        f"<td>{interval['n']}</td><td>{interval['point']:.4f}</td>"
                        f"<td>[{interval['low']:.4f}, {interval['high']:.4f}]</td>"
                        f"<td>{int(interval['usable'])}/{int(interval['iterations'])}</td></tr>"
                    )
                else:
                    boot_rows.append(
                        f"<tr><td>{prediction}</td><td>{cohort_name}</td><td>{target}</td>"
                        f"<td>{interval['n']}</td><td colspan='3'>{interval['note']}</td></tr>"
                    )
    boot_html = ""
    if boot_rows:
        boot_html = (
            "<h2>Ranking stability (bootstrap)</h2>\n"
            "<p>95% percentile intervals for per-target Pearson R over row resampling within "
            "each target (seed fixed; part of the convention). A stability diagnostic for "
            "this frozen cohort, not a population claim.</p>\n"
            "<table><thead><tr><th>prediction</th><th>cohort</th><th>target</th><th>n</th>"
            "<th>point</th><th>95% interval</th><th>usable resamples</th></tr></thead>"
            f"<tbody>{''.join(boot_rows)}</tbody></table>"
        )
    columns = sorted(report["matrix"]["raw"]["pearson"]["per_target"] if report["matrix"] else {})
    head = "".join(f"<th>{name}</th>" for name in columns)
    head_mix = "<th>weighted@17:123</th>" if any(
        "weighted_at_reference_mix" in row
        for metrics in report["retained"].values()
        for row in metrics.values()
    ) else ""
    styles = (
        "body{font-family:system-ui,sans-serif;margin:2rem;color:#111}"
        "table{border-collapse:collapse;font-variant-numeric:tabular-nums}"
        "th,td{border:1px solid #ccc;padding:4px 10px;text-align:right}"
        "th{background:#f5f5f5}td:first-child,td:nth-child(2),td:nth-child(3){text-align:left}"
        "code{background:#f5f5f5;padding:1px 4px}"
    )
    inputs_html = " ".join(f"<code>{name}</code>" for name in sorted(report["inputs"]))
    return (
        f"<!doctype html>\n<html lang=\"en\"><head><meta charset=\"utf-8\">\n"
        f"<title>foldbench report</title><style>{styles}</style></head>\n<body>\n"
        f"<h1>foldbench report</h1>\n"
        f"<p>Adapter <code>{report['adapter']}</code> &middot; cohort "
        f"{report['cohort']['total']} total, {report['cohort']['retained']} retained "
        f"({report['cohort']['excluded']} identity-flagged) &middot; foldbench "
        f"{report['foldbench_version']}.</p>\n"
        "<p>Every number below is rescored from the frozen inputs pinned by SHA-256 in "
        "the JSON report. Uniform = unweighted mean over targets; weighted = per-target "
        "correlations weighted by compound count. Neither is a pooled correlation.</p>\n"
        "<table>\n<thead><tr><th>cohort</th><th>prediction</th><th>metric</th>"
        f"<th>uniform</th><th>weighted</th>{head}{head_mix}</tr></thead>\n"
        f"<tbody>{''.join(rows)}</tbody>\n</table>\n{boot_html}\n"
        f"<p>Inputs: {inputs_html}</p>\n</body></html>"
    )


def run_report(
    bundle_dir: Path | str,
    *,
    adapter: str = "boltz-community636",
    identity: Path | None = None,
    json_out: Path | None = None,
    html_out: Path | None = None,
    bootstrap: bool = False,
    iterations: int = BOOTSTRAP_ITERATIONS,
    seed: int = BOOTSTRAP_SEED,
) -> int:
    """Rescore a frozen bundle and emit JSON and/or HTML report outputs."""
    bundle = FrozenBundle.open(bundle_dir)
    records = get_adapter(adapter)(bundle)
    excluded: dict[str, dict[str, str]] = {}
    if identity:
        for entry in json.loads(Path(identity).read_text(encoding="utf-8")):
            excluded[entry["id"]] = {"target": entry["target"], "type": entry["type"]}
    report = build_report(
        records,
        bundle=bundle,
        adapter_name=adapter,
        excluded_ids=excluded,
        reference_mix=get_reference_mix(adapter) if records else None,
        bootstrap=bootstrap,
        iterations=iterations,
        seed=seed,
    )
    payload = json.dumps(report, indent=2, allow_nan=False)
    if json_out:
        Path(json_out).write_text(payload, encoding="utf-8")
        print(f"wrote {json_out}")
    if html_out:
        Path(html_out).write_text(render_html(report), encoding="utf-8")
        print(f"wrote {html_out}")
    if not (json_out or html_out):
        print(payload)
    return 0
