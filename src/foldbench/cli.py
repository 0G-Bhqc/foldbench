"""``foldbench`` command line: verify, rescore, report.

Commands
--------
foldbench verify <bundle-dir>
    Re-verify input hashes and parse the frozen files.
foldbench report <bundle-dir> [--identity <audit.json>] [--json <out>] [--html <out>]
    Rescore the frozen predictions and emit a self-contained report.
foldbench pxm <pkg-dir> [--track rmsd|dockq|lddt|all]
    Rescore one frozen PXMeter structure track, or every complete track present,
    and reconcile each published summary row (default: rmsd).
foldbench foldbench-raw <pkg-dir> [--model-dir Protenix-v1] [--ranker rank]
    Rescore the external FoldBench raw per-prediction CSVs under an explicit
    convention (the package publishes no summary rows; see the adapter
    docstring for the attribution note).
foldbench runs-n-poses <pkg-dir> [--csv Protenix-v1.csv]
    Summarize per-pose protein-ligand metrics and report how much the headline
    moves across pose-selection rules (rank / oracle / first).
foldbench compare <pkg-dir> [--rnp-csv ...] [--fbr-family ...]
    Build the three-block convention-comparison report (selection /
    denominator / external-with-status). No leaderboard: every rate carries
    successes and denominator, and no winner is declared.
foldbench manifest <dir> <file>...
    Write a manifest.json pinning the listed files.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Sequence

from . import __version__
from .adapters import get
from .adapters import boltz_community636 as boltz
from .data import DEFAULT_MANIFEST, FrozenBundle, write_manifest
from .report import build_report

# The target weights of the original full cohort (17 + 123); used to report a
# weighted aggregate at the reference mix on the retained cohort.
REFERENCE_MIX = {"L1000": 17, "L3000": 123}


def cmd_verify(args: argparse.Namespace) -> int:
    bundle = FrozenBundle.open(args.bundle)
    adapter = get(args.adapter)(bundle)
    print(f"OK {len(adapter)} records from {len(bundle.files)} verified files")
    return 0


def cmd_report(args: argparse.Namespace) -> int:
    bundle = FrozenBundle.open(args.bundle)
    records = get(args.adapter)(bundle)
    excluded: dict[str, dict[str, str]] = {}
    if args.identity:
        for entry in json.loads(Path(args.identity).read_text(encoding="utf-8")):
            excluded[entry["id"]] = {"target": entry["target"], "type": entry["type"]}
    report = build_report(
        records,
        bundle=bundle,
        adapter_name=args.adapter,
        excluded_ids=excluded,
        reference_mix=REFERENCE_MIX if records else None,
        bootstrap=args.bootstrap,
        iterations=args.iterations,
        seed=args.seed,
    )
    payload = json.dumps(report, indent=2, allow_nan=False)
    if args.json:
        Path(args.json).write_text(payload, encoding="utf-8")
        print(f"wrote {args.json}")
    if args.html:
        Path(args.html).write_text(render_html(report), encoding="utf-8")
        print(f"wrote {args.html}")
    if not (args.json or args.html):
        print(payload)
    return 0


def _rmsd_track(bundle: FrozenBundle, args: argparse.Namespace) -> dict:
    from .adapters import pxm_structure as pxm

    rows = pxm.load_rows(bundle, details=args.details)
    published = {
        (r["name"], r["eval_dataset"], r["ranker"], r["subset"]): r
        for r in bundle.csv_rows(args.results)
    }
    report_rows = []
    errors: dict[str, float] = {}
    numbers = 0
    for (model, eval_dataset, ranker, subset), ref in sorted(published.items()):
        if args.models and model not in args.models:
            continue
        if args.rankers and ranker not in args.rankers:
            continue
        summary = pxm.summarize(rows, model, ranker, subset, eval_dataset=eval_dataset)
        deviations = pxm.compare_with_published(summary, ref)
        errors[f"{model}/{eval_dataset}/{ranker}/{subset}"] = max(deviations.values())
        numbers += len(deviations)
        report_rows.append(
            {
                "model": model,
                "eval_dataset": eval_dataset,
                "ranker": ranker,
                "subset": subset,
                "n_clusters": summary.n_clusters,
                "lig_avg_rmsd": summary.lig_avg_rmsd,
                "lig_rmsd_sr": summary.lig_rmsd_sr,
                "pb_all_valid_sr": summary.pb_all_valid_sr,
                "pb_all_valid_and_good_rmsd_sr": summary.pb_all_valid_and_good_rmsd_sr,
                "pb_check_sr": dict(summary.pb_check_sr),
            }
        )
    return {
        "convention": {
            "grouping": "cluster_id; per-row value, cluster mean, unweighted cluster mean",
            "good_rmsd_threshold": pxm.GOOD_RMSD,
            "pb_checks": len(pxm.PB_CHECKS),
            "pb_check_aggregation": "per-row 0/1 indicator, cluster mean, unweighted cluster mean",
        },
        "rows": report_rows,
        "reconciliation": _reconciliation(errors, numbers),
    }


def _dockq_track(bundle: FrozenBundle, args: argparse.Namespace) -> dict:
    from .adapters import pxm_structure as pxm

    rows = pxm.load_dockq_rows(bundle)
    index = pxm.index_dockq_rows(rows)
    published = {
        (r["name"], r["eval_dataset"], r["eval_type"], r["ranker"], r["subset"]): r
        for r in bundle.csv_rows(pxm.DOCKQ_RESULTS)
    }
    report_rows = []
    errors: dict[str, float] = {}
    numbers = 0
    for (model, eval_dataset, eval_type, ranker, subset), ref in sorted(published.items()):
        if args.models and model not in args.models:
            continue
        if args.rankers and ranker not in args.rankers:
            continue
        summary = pxm.summarize_dockq_index(
            index, model, eval_dataset, eval_type, ranker, subset
        )
        deviations = pxm.compare_dockq_with_published(summary, ref)
        errors[f"{model}/{eval_dataset}/{eval_type}/{ranker}/{subset}"] = max(deviations.values())
        numbers += len(deviations)
        report_rows.append(
            {
                "model": model,
                "eval_dataset": eval_dataset,
                "eval_type": eval_type,
                "ranker": ranker,
                "subset": subset,
                "n_clusters": summary.n_clusters,
                "avg_dockq_avg_sr": summary.cluster_sr,
                "avg_dockq_sr_avg_sr": summary.row_sr,
            }
        )
    return {
        "convention": {
            "grouping": (
                "cluster_id within (model, eval_type, ranker, subset); "
                "avg_dockq_avg_sr thresholds the cluster mean, "
                "avg_dockq_sr_avg_sr thresholds per row then averages clusters"
            ),
            "good_dockq_threshold": pxm.DOCKQ_GOOD,
        },
        "rows": report_rows,
        "reconciliation": _reconciliation(errors, numbers),
    }


def _lddt_track(bundle: FrozenBundle, args: argparse.Namespace) -> dict:
    from .adapters import pxm_structure as pxm

    rows = pxm.load_lddt_rows(bundle)
    index = pxm.index_lddt_rows(rows)
    published = {
        (r["name"], r["eval_dataset"], r["eval_type"], r["ranker"], r["subset"]): r
        for r in bundle.csv_rows(pxm.LDDT_RESULTS)
    }
    report_rows = []
    errors: dict[str, float] = {}
    numbers = 0
    for (model, eval_dataset, eval_type, ranker, subset), ref in sorted(published.items()):
        if args.models and model not in args.models:
            continue
        if args.rankers and ranker not in args.rankers:
            continue
        summary = pxm.summarize_lddt_index(
            index, model, eval_dataset, eval_type, ranker, subset
        )
        deviations = pxm.compare_lddt_with_published(summary, ref)
        errors[f"{model}/{eval_dataset}/{eval_type}/{ranker}/{subset}"] = max(deviations.values())
        numbers += len(deviations)
        report_rows.append(
            {
                "model": model,
                "eval_dataset": eval_dataset,
                "eval_type": eval_type,
                "ranker": ranker,
                "subset": subset,
                "n_clusters": summary.n_clusters,
                "lddt": summary.lddt,
            }
        )
    return {
        "convention": {
            "grouping": "cluster_id; per-row lddt, cluster mean, unweighted cluster mean",
        },
        "rows": report_rows,
        "reconciliation": _reconciliation(errors, numbers),
    }


TRACKS = {
    "rmsd": (_rmsd_track, ("RMSD_details.csv", "RMSD_results.csv")),
    "dockq": (_dockq_track, ("DockQ_details.csv", "DockQ_results.csv")),
    "lddt": (_lddt_track, ("LDDT_details.csv", "LDDT_results.csv")),
}


def _reconciliation(errors: dict[str, float], numbers_checked: int = 0) -> dict:
    return {
        "pairs_checked": len(errors),
        "numbers_checked": numbers_checked,
        "max_abs_deviation": max(errors.values()) if errors else None,
    }


def cmd_pxm(args: argparse.Namespace) -> int:
    """Rescore frozen PXMeter structure tracks and reconcile with published."""
    bundle = FrozenBundle.open(args.bundle, manifest=args.manifest)
    if args.track == "all":
        selected = [
            name
            for name, (_, (details, results)) in TRACKS.items()
            if details in bundle.files and results in bundle.files
        ]
        if not selected:
            raise ValueError("no complete PXMeter track found in the bundle")
    else:
        selected = [args.track]

    per_track = {name: TRACKS[name][0](bundle, args) for name in selected}
    total = sum(t["reconciliation"]["pairs_checked"] for t in per_track.values())
    numbers = sum(t["reconciliation"]["numbers_checked"] for t in per_track.values())
    deviations = [
        t["reconciliation"]["max_abs_deviation"]
        for t in per_track.values()
        if t["reconciliation"]["max_abs_deviation"] is not None
    ]
    aggregate = {
        "pairs_checked": total,
        "numbers_checked": numbers,
        "max_abs_deviation": max(deviations) if deviations else None,
        "by_track": {
            name: t["reconciliation"] for name, t in per_track.items()
        },
    }

    payload: dict = {
        "foldbench_version": __version__,
        "track": args.track,
        "bundle": {k: v for k, v in sorted(bundle.files.items())},
    }
    if len(selected) == 1:
        payload.update(per_track[selected[0]])
        payload["track"] = selected[0]
    else:
        payload["tracks"] = per_track
    payload["reconciliation"] = aggregate

    text = json.dumps(payload, indent=2, allow_nan=False)
    if args.json:
        Path(args.json).write_text(text, encoding="utf-8")
        print(f"wrote {args.json}")
    else:
        print(text)
    if total:
        scope = f" across {', '.join(selected)}" if len(selected) > 1 else ""
        unit = "published rows" if args.track != "rmsd" else "(model, ranker) pairs"
        print(
            f"reconciled {total} {unit}{scope} ({numbers} numbers); "
            f"max deviation {aggregate['max_abs_deviation']:.2e}"
        )
    else:
        print("nothing to reconcile")
    return 0


def cmd_foldbench_raw(args: argparse.Namespace) -> int:
    """Rescore the external FoldBench raw per-prediction CSVs."""
    from .adapters import foldbench_raw as fbr

    bundle = FrozenBundle.open(args.bundle, manifest=args.manifest)
    payload: dict = {
        "foldbench_version": __version__,
        "adapter": "foldbench-raw",
        "model_dir": args.model_dir,
        "ranker": args.ranker,
        "bundle": {k: v for k, v in sorted(bundle.files.items())},
        "summary": fbr.summarize_model(bundle, args.model_dir, args.ranker),
    }
    text = json.dumps(payload, indent=2, allow_nan=False)
    if args.json:
        Path(args.json).write_text(text, encoding="utf-8")
        print(f"wrote {args.json}")
    else:
        print(text)
    fam = payload["summary"]["families"]
    parts = []
    for name, row in fam.items():
        if row["success_rate"] is not None:
            parts.append(f"{name}={row['success_rate']:.2f}% ({row['scored']}/{row['interfaces']})")
        else:
            parts.append(f"{name}: mean {row['metric']}={row['mean_metric']:.4f} (n={row['interfaces']})")
    print("; ".join(parts))
    return 0


def cmd_runs_n_poses(args: argparse.Namespace) -> int:
    """Summarize per-pose runs-n-poses metrics with selection sensitivity."""
    from .adapters import runs_n_poses as rnp

    bundle = FrozenBundle.open(args.bundle, manifest=args.manifest)
    spread = rnp.summarize_selection_spread(bundle, args.csv)
    payload: dict = {
        "foldbench_version": __version__,
        "adapter": "runs-n-poses",
        "csv": args.csv,
        "bundle": {k: v for k, v in sorted(bundle.files.items())},
        "selection_spread": spread,
    }
    text = json.dumps(payload, indent=2, allow_nan=False)
    if args.json:
        Path(args.json).write_text(text, encoding="utf-8")
        print(f"wrote {args.json}")
    else:
        print(text)
    r = spread["rules"]
    print(
        f"pose SR: rank={r['rank']['success_rate']:.2f}% "
        f"oracle(min_rmsd)={r['min_rmsd']['success_rate']:.2f}% "
        f"first={r['first']['success_rate']:.2f}% "
        f"(n={r['rank']['scored']}); rank-to-oracle gap "
        f"{spread['rank_to_oracle_gap']:.2f} pp"
    )
    return 0


def cmd_compare(args: argparse.Namespace) -> int:
    """Build the three-block convention-comparison report (no leaderboard)."""
    from .adapters import foldbench_raw as fbr
    from .adapters import runs_n_poses as rnp
    from .compare import (
        NOT_COMPARABLE,
        Rate,
        build_report,
        cross_model_block,
        denominator_block,
        external_block,
        render_html,
        selection_block,
    )

    blocks: list[dict] = []
    bundle = FrozenBundle.open(args.bundle, manifest=args.manifest)

    if args.rnp_csv:
        # Block 1: pose-selection sensitivity over the same frozen poses.
        full = {
            rule: rnp.summarize(bundle, args.rnp_csv, rule)
            for rule in ("rank", "min_rmsd", "first")
        }
        rates = []
        for rule, label in [
            ("rank", "rank (highest ranking_score)"),
            ("min_rmsd", "in-package oracle (min RMSD)"),
            ("first", "first valid row in file order"),
        ]:
            s = full[rule]
            rates.append({
                "label": label,
                "rate": Rate(
                    rnp.summarize(bundle, args.rnp_csv, rule, successes=True),
                    rnp.summarize(bundle, args.rnp_csv, rule, denominator=True),
                    label, coverage=s.scored, units=s.poses,
                ),
            })
        blocks.append(selection_block(rates))

        if args.rnp_csv2:
            # Cross-model block over the common pose key set.
            common = (
                rnp.pose_keys(bundle, args.rnp_csv)
                & rnp.pose_keys(bundle, args.rnp_csv2)
            )
            per_model = {}
            for model, csv_name in [
                (args.rnp_label1 or args.rnp_csv, args.rnp_csv),
                (args.rnp_label2 or args.rnp_csv2, args.rnp_csv2),
            ]:
                s = rnp.summarize(bundle, csv_name, "rank", only_keys=common)
                per_model[model] = Rate(
                    rnp.summarize(bundle, csv_name, "rank",
                                  only_keys=common, successes=True),
                    rnp.summarize(bundle, csv_name, "rank",
                                  only_keys=common, denominator=True),
                    "rank over common pose set",
                    coverage=s.scored, units=s.poses,
                )
            blocks.append(cross_model_block(
                list(per_model), per_model, len(common), "poses",
            ))

    if args.fbr_family:
        # Block 2: missing-unit treatment over the same interfaces.
        family, model_dir = args.fbr_family, args.fbr_model_dir
        rates = []
        for keep, label in [
            (False, "missing units excluded (upstream dropna semantics)"),
            (True, "missing units counted as failures"),
        ]:
            succ = fbr.summarize_family(bundle, family, model_dir,
                                        count_missing_as_failure=keep,
                                        successes=True)
            denom = fbr.summarize_family(bundle, family, model_dir,
                                         count_missing_as_failure=keep,
                                         denominator=True)
            full = fbr.summarize_family(bundle, family, model_dir,
                                        count_missing_as_failure=keep)
            rates.append({
                "label": label,
                "rate": Rate(succ, denom, label,
                             coverage=full.scored, units=full.interfaces),
            })
        blocks.append(denominator_block(rates))

    if args.ext_readme:
        # Block 3: external published numbers with comparability status.
        entries = [{
            "source": "FoldBench README leaderboard (Protenix row, "
                      "'targets released after 2023-01')",
            "value": args.ext_readme,
            "unit": "percent",
            "status": NOT_COMPARABLE,
            "detail": "Upstream cohort definition, clustering denominator and "
                      "evaluation-run version are not reconstructable from "
                      "the frozen package; the foldbench-vs-README gap is "
                      "unattributed (see artifacts/foldbench/"
                      "m3-raw-layer-20261202/AUDIT.md).",
        }]
        blocks.append(external_block(entries))

    if not blocks:
        raise ValueError(
            "nothing to compare: pass --rnp-csv and/or --fbr-family"
        )

    report = build_report(blocks)
    text = json.dumps(report, indent=2, allow_nan=False)
    if args.json:
        Path(args.json).write_text(text, encoding="utf-8")
        print(f"wrote {args.json}")
    else:
        print(text)
    if args.html:
        Path(args.html).write_text(render_html(report), encoding="utf-8")
        print(f"wrote {args.html}")
    print(
        "blocks: " + ", ".join(b["kind"] for b in blocks)
        + " — no winner is declared anywhere in this report"
    )
    return 0


def cmd_manifest(args: argparse.Namespace) -> int:
    files = write_manifest(args.dir, args.files)
    print(json.dumps(files, indent=2, sort_keys=True))
    return 0


def render_html(report: dict) -> str:
    """Self-contained single-file HTML view of the JSON report."""
    rows = []
    for cohort in ("matrix", "retained"):
        for prediction, metrics in report[cohort].items():
            for metric, row in metrics.items():
                cells = "".join(
                    f"<td>{row['per_target'][t]:.6f}</td>" for t in sorted(row["per_target"])
                )
                extra = ""
                if "weighted_at_reference_mix" in row:
                    extra = f"<td>{row['weighted_at_reference_mix']:.6f}</td>"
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
        boot_html = f"""<h2>Ranking stability (bootstrap)</h2>
<p>95% percentile intervals for per-target Pearson R over row resampling within
each target (seed fixed; part of the convention). A stability diagnostic for
this frozen cohort, not a population claim.</p>
<table><thead><tr><th>prediction</th><th>cohort</th><th>target</th><th>n</th>
<th>point</th><th>95% interval</th><th>usable resamples</th></tr></thead>
<tbody>{''.join(boot_rows)}</tbody></table>"""
    columns = sorted(
        report["matrix"]["raw"]["pearson"]["per_target"] if report["matrix"] else {}
    )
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
    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<title>foldbench report</title><style>{styles}</style></head>
<body>
<h1>foldbench report</h1>
<p>Adapter <code>{report['adapter']}</code> &middot; cohort
{report['cohort']['total']} total, {report['cohort']['retained']} retained
({report['cohort']['excluded']} identity-flagged) &middot; foldbench
{report['foldbench_version']}.</p>
<p>Every number below is rescored from the frozen inputs pinned by SHA-256 in
the JSON report. Uniform = unweighted mean over targets; weighted = per-target
correlations weighted by compound count. Neither is a pooled correlation.</p>
<table>
<thead><tr><th>cohort</th><th>prediction</th><th>metric</th>
<th>uniform</th><th>weighted</th>{head}{head_mix}</tr></thead>
<tbody>{''.join(rows)}</tbody>
</table>
{boot_html}
<p>Inputs: {' '.join(f'<code>{name}</code>' for name in sorted(report['inputs']))}</p>
</body></html>"""


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="foldbench", description=__doc__.split("\n")[0]
    )
    parser.add_argument("--version", action="version", version=__version__)
    sub = parser.add_subparsers(dest="command", required=True)

    p_verify = sub.add_parser("verify", help="verify hashes and parse the bundle")
    p_verify.add_argument("bundle", type=Path)
    p_verify.add_argument("--adapter", default="boltz-community636")
    p_verify.set_defaults(fn=cmd_verify)

    p_report = sub.add_parser("report", help="rescore and emit a report")
    p_report.add_argument("bundle", type=Path)
    p_report.add_argument("--adapter", default="boltz-community636")
    p_report.add_argument("--identity", type=Path, help="identity audit JSON with excluded ids")
    p_report.add_argument("--json", type=Path, help="output JSON path")
    p_report.add_argument("--html", type=Path, help="output self-contained HTML path")
    p_report.add_argument("--bootstrap", action="store_true",
                          help="add per-target bootstrap ranking-stability intervals")
    p_report.add_argument("--iterations", type=int, default=2000,
                          help="bootstrap resamples per interval (default 2000)")
    p_report.add_argument("--seed", type=int, default=20261130,
                          help="bootstrap RNG seed, part of the convention")
    p_report.set_defaults(fn=cmd_report)

    p_manifest = sub.add_parser("manifest", help="pin files with SHA-256")
    p_manifest.add_argument("dir", type=Path)
    p_manifest.add_argument("files", nargs="+")
    p_manifest.set_defaults(fn=cmd_manifest)

    p_pxm = sub.add_parser("pxm", help="rescore PXMeter structure tracks")
    p_pxm.add_argument("bundle", type=Path, help="extracted package directory")
    p_pxm.add_argument("--manifest", default="manifest.json",
                       help="manifest file name inside the bundle (default manifest.json)")
    p_pxm.add_argument("--track", choices=["rmsd", "dockq", "lddt", "all"],
                       default="rmsd",
                       help="structure track to rescore (default rmsd; 'all' = every "
                            "complete track present in the bundle)")
    p_pxm.add_argument("--details", default="RMSD_details.csv",
                       help="RMSD details CSV (rmsd track only)")
    p_pxm.add_argument("--results", default="RMSD_results.csv",
                       help="RMSD results CSV (rmsd track only)")
    p_pxm.add_argument("--models", nargs="*", help="restrict to these models (default all)")
    p_pxm.add_argument("--rankers", nargs="*", help="restrict to these rankers (default all)")
    p_pxm.add_argument("--json", type=Path, help="output JSON path")
    p_pxm.set_defaults(fn=cmd_pxm)

    p_fbr = sub.add_parser(
        "foldbench-raw",
        help="rescore the external FoldBench raw per-prediction CSVs",
    )
    p_fbr.add_argument("bundle", type=Path, help="extracted package directory")
    p_fbr.add_argument("--manifest", default="manifest.json",
                       help="manifest file name inside the bundle (default manifest.json)")
    p_fbr.add_argument("--model-dir", default="Protenix-v1",
                       help="model directory under raw/ to rescore (default Protenix-v1)")
    p_fbr.add_argument("--ranker", choices=["rank", "best_max", "best_min"],
                       default="rank",
                       help="best-row selection: rank = highest ranking_score "
                            "(default), best_max/best_min = metric optimum")
    p_fbr.add_argument("--json", type=Path, help="output JSON path")
    p_fbr.set_defaults(fn=cmd_foldbench_raw)

    p_rnp = sub.add_parser(
        "runs-n-poses",
        help="summarize runs-n-poses per-pose metrics with pose-selection sensitivity",
    )
    p_rnp.add_argument("bundle", type=Path, help="extracted package directory")
    p_rnp.add_argument("--manifest", default="manifest.json",
                       help="manifest file name inside the bundle (default manifest.json)")
    p_rnp.add_argument("--csv", default="Protenix-v1.csv",
                       help="per-pose CSV to rescore (default Protenix-v1.csv)")
    p_rnp.add_argument("--json", type=Path, help="output JSON path")
    p_rnp.set_defaults(fn=cmd_runs_n_poses)

    p_cmp = sub.add_parser(
        "compare",
        help="build the three-block convention-comparison report (no leaderboard)",
    )
    p_cmp.add_argument("bundle", type=Path, help="extracted package directory")
    p_cmp.add_argument("--manifest", default="manifest.json",
                       help="manifest file name inside the bundle (default manifest.json)")
    p_cmp.add_argument("--rnp-csv", default=None,
                       help="runs-n-poses CSV for the selection-sensitivity block")
    p_cmp.add_argument("--rnp-csv2", default=None,
                       help="second model's CSV for the cross-model common-set block")
    p_cmp.add_argument("--rnp-label1", default=None, help="label for --rnp-csv")
    p_cmp.add_argument("--rnp-label2", default=None, help="label for --rnp-csv2")
    p_cmp.add_argument("--fbr-family", default=None,
                       help="FoldBench raw family for the denominator block")
    p_cmp.add_argument("--fbr-model-dir", default="Protenix-v1",
                       help="model directory for --fbr-family (default Protenix-v1)")
    p_cmp.add_argument("--ext-readme", type=float, default=None,
                       help="external published value (percent) to list in the "
                            "external block with a comparability status")
    p_cmp.add_argument("--json", type=Path, help="output JSON path")
    p_cmp.add_argument("--html", type=Path, help="output self-contained HTML path")
    p_cmp.set_defaults(fn=cmd_compare)

    args = parser.parse_args(argv)
    try:
        return args.fn(args)
    except (ValueError, KeyError, FileNotFoundError) as exc:
        print(f"foldbench: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
