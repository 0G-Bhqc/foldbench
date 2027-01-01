"""CLI execution helpers for PXMeter structure-track reconciliation."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Sequence

from .. import __version__
from ..data import FrozenBundle
from . import pxm_structure as pxm


def _reconciliation(errors: dict[str, float], numbers_checked: int = 0) -> dict:
    return {
        "pairs_checked": len(errors),
        "numbers_checked": numbers_checked,
        "max_abs_deviation": max(errors.values()) if errors else None,
    }


def _selected(model: str, ranker: str, models: Sequence[str] | None, rankers: Sequence[str] | None) -> bool:
    return (not models or model in models) and (not rankers or ranker in rankers)


def _rmsd_track(
    bundle: FrozenBundle, *, details: str = pxm.RMSD_DETAILS, results: str = pxm.RMSD_RESULTS,
    models: Sequence[str] | None = None, rankers: Sequence[str] | None = None,
) -> dict:
    rows = pxm.load_rows(bundle, details=details)
    published = {
        (r["name"], r["eval_dataset"], r["ranker"], r["subset"]): r
        for r in bundle.csv_rows(results)
    }
    report_rows, errors, numbers = [], {}, 0
    for (model, eval_dataset, ranker, subset), ref in sorted(published.items()):
        if not _selected(model, ranker, models, rankers):
            continue
        summary = pxm.summarize(rows, model, ranker, subset, eval_dataset=eval_dataset)
        deviations = pxm.compare_with_published(summary, ref)
        errors[f"{model}/{eval_dataset}/{ranker}/{subset}"] = max(deviations.values())
        numbers += len(deviations)
        report_rows.append({
            "model": model, "eval_dataset": eval_dataset, "ranker": ranker, "subset": subset,
            "n_clusters": summary.n_clusters, "lig_avg_rmsd": summary.lig_avg_rmsd,
            "lig_rmsd_sr": summary.lig_rmsd_sr, "pb_all_valid_sr": summary.pb_all_valid_sr,
            "pb_all_valid_and_good_rmsd_sr": summary.pb_all_valid_and_good_rmsd_sr,
            "pb_check_sr": dict(summary.pb_check_sr),
        })
    return {
        "convention": {
            "grouping": "cluster_id; per-row value, cluster mean, unweighted cluster mean",
            "good_rmsd_threshold": pxm.GOOD_RMSD, "pb_checks": len(pxm.PB_CHECKS),
            "pb_check_aggregation": "per-row 0/1 indicator, cluster mean, unweighted cluster mean",
        },
        "rows": report_rows, "reconciliation": _reconciliation(errors, numbers),
    }


def _dockq_track(
    bundle: FrozenBundle, *, details: str = pxm.DOCKQ_DETAILS, results: str = pxm.DOCKQ_RESULTS,
    models: Sequence[str] | None = None, rankers: Sequence[str] | None = None,
) -> dict:
    index = pxm.index_dockq_rows(pxm.load_dockq_rows(bundle))
    published = {
        (r["name"], r["eval_dataset"], r["eval_type"], r["ranker"], r["subset"]): r
        for r in bundle.csv_rows(pxm.DOCKQ_RESULTS)
    }
    report_rows, errors, numbers = [], {}, 0
    for (model, eval_dataset, eval_type, ranker, subset), ref in sorted(published.items()):
        if not _selected(model, ranker, models, rankers):
            continue
        summary = pxm.summarize_dockq_index(index, model, eval_dataset, eval_type, ranker, subset)
        deviations = pxm.compare_dockq_with_published(summary, ref)
        errors[f"{model}/{eval_dataset}/{eval_type}/{ranker}/{subset}"] = max(deviations.values())
        numbers += len(deviations)
        report_rows.append({
            "model": model, "eval_dataset": eval_dataset, "eval_type": eval_type,
            "ranker": ranker, "subset": subset, "n_clusters": summary.n_clusters,
            "avg_dockq_avg_sr": summary.cluster_sr, "avg_dockq_sr_avg_sr": summary.row_sr,
        })
    return {
        "convention": {
            "grouping": (
                "cluster_id within (model, eval_type, ranker, subset); "
                "avg_dockq_avg_sr thresholds the cluster mean, "
                "avg_dockq_sr_avg_sr thresholds per row then averages clusters"
            ),
            "good_dockq_threshold": pxm.DOCKQ_GOOD,
        },
        "rows": report_rows, "reconciliation": _reconciliation(errors, numbers),
    }


def _lddt_track(
    bundle: FrozenBundle, *, details: str = pxm.LDDT_DETAILS, results: str = pxm.LDDT_RESULTS,
    models: Sequence[str] | None = None, rankers: Sequence[str] | None = None,
) -> dict:
    index = pxm.index_lddt_rows(pxm.load_lddt_rows(bundle))
    published = {
        (r["name"], r["eval_dataset"], r["eval_type"], r["ranker"], r["subset"]): r
        for r in bundle.csv_rows(pxm.LDDT_RESULTS)
    }
    report_rows, errors, numbers = [], {}, 0
    for (model, eval_dataset, eval_type, ranker, subset), ref in sorted(published.items()):
        if not _selected(model, ranker, models, rankers):
            continue
        summary = pxm.summarize_lddt_index(index, model, eval_dataset, eval_type, ranker, subset)
        deviations = pxm.compare_lddt_with_published(summary, ref)
        errors[f"{model}/{eval_dataset}/{eval_type}/{ranker}/{subset}"] = max(deviations.values())
        numbers += len(deviations)
        report_rows.append({
            "model": model, "eval_dataset": eval_dataset, "eval_type": eval_type,
            "ranker": ranker, "subset": subset, "n_clusters": summary.n_clusters, "lddt": summary.lddt,
        })
    return {
        "convention": {"grouping": "cluster_id; per-row lddt, cluster mean, unweighted cluster mean"},
        "rows": report_rows, "reconciliation": _reconciliation(errors, numbers),
    }


TRACKS = {
    "rmsd": (_rmsd_track, (pxm.RMSD_DETAILS, pxm.RMSD_RESULTS)),
    "dockq": (_dockq_track, (pxm.DOCKQ_DETAILS, pxm.DOCKQ_RESULTS)),
    "lddt": (_lddt_track, (pxm.LDDT_DETAILS, pxm.LDDT_RESULTS)),
}


def run_pxm(
    bundle_dir: Path | str, *, manifest: str = "manifest.json", track: str = "rmsd",
    details: str = pxm.RMSD_DETAILS, results: str = pxm.RMSD_RESULTS,
    models: Sequence[str] | None = None, rankers: Sequence[str] | None = None,
    json_out: Path | None = None,
) -> int:
    """Rescore frozen PXMeter structure tracks and reconcile with published."""
    bundle = FrozenBundle.open(bundle_dir, manifest=manifest)
    if track == "all":
        selected = [
            name for name, (_, (det_name, res_name)) in TRACKS.items()
            if det_name in bundle.files and res_name in bundle.files
        ]
        if not selected:
            raise ValueError("no complete PXMeter track found in the bundle")
    else:
        selected = [track]

    per_track = {
        name: TRACKS[name][0](bundle, details=details, results=results, models=models, rankers=rankers)
        for name in selected
    }
    total = sum(t["reconciliation"]["pairs_checked"] for t in per_track.values())
    numbers = sum(t["reconciliation"]["numbers_checked"] for t in per_track.values())
    devs = [t["reconciliation"]["max_abs_deviation"] for t in per_track.values() if t["reconciliation"]["max_abs_deviation"] is not None]
    aggregate = {
        "pairs_checked": total, "numbers_checked": numbers,
        "max_abs_deviation": max(devs) if devs else None,
        "by_track": {name: t["reconciliation"] for name, t in per_track.items()},
    }
    payload: dict = {"foldbench_version": __version__, "track": track, "bundle": dict(sorted(bundle.files.items()))}
    if len(selected) == 1:
        payload.update(per_track[selected[0]])
        payload["track"] = selected[0]
    else:
        payload["tracks"] = per_track
    payload["reconciliation"] = aggregate

    text = json.dumps(payload, indent=2, allow_nan=False)
    if json_out:
        Path(json_out).write_text(text, encoding="utf-8")
        print(f"wrote {json_out}")
    else:
        print(text)
    if total:
        scope = f" across {', '.join(selected)}" if len(selected) > 1 else ""
        unit = "published rows" if track != "rmsd" else "(model, ranker) pairs"
        print(f"reconciled {total} {unit}{scope} ({numbers} numbers); max deviation {aggregate['max_abs_deviation']:.2e}")
    else:
        print("nothing to reconcile")
    return 0
