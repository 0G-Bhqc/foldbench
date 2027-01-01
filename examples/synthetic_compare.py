#!/usr/bin/env python3
"""Runnable offline example using the fabricated SYNTHETIC bundle."""

from __future__ import annotations

import argparse
import json
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
SRC = HERE.parent / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from foldbench import __version__ as foldbench_version  # noqa: E402
from foldbench.adapters import foldbench_raw as fbr  # noqa: E402
from foldbench.adapters import runs_n_poses as rnp  # noqa: E402
from foldbench.compare import (  # noqa: E402
    NOT_COMPARABLE, PARTIALLY_COMPARABLE, RECONCILED, Rate, build_report,
    cross_model_block, denominator_block, external_block, render_html, selection_block,
)
from foldbench.data import FrozenBundle  # noqa: E402

BUNDLE_DIR = HERE / "synthetic-bundle"
SYNTHETIC = "SYNTHETIC (fabricated, not real benchmark data)"


def _rnp_rate(bundle: FrozenBundle, csv_name: str, rule: str, convention: str, only_keys: set[tuple] | None = None) -> Rate:
    full = rnp.summarize(bundle, csv_name, rule, only_keys=only_keys)
    succ = rnp.summarize(bundle, csv_name, rule, only_keys=only_keys, successes=True)
    denom = rnp.summarize(bundle, csv_name, rule, only_keys=only_keys, denominator=True)
    return Rate(int(succ), int(denom), convention, coverage=full.scored, units=full.poses)


def _fbr_rate(bundle: FrozenBundle, family: str, model_dir: str, keep_missing: bool, convention: str) -> Rate:
    full = fbr.summarize_family(bundle, family, model_dir, count_missing_as_failure=keep_missing)
    succ = fbr.summarize_family(bundle, family, model_dir, count_missing_as_failure=keep_missing, successes=True)
    denom = fbr.summarize_family(bundle, family, model_dir, count_missing_as_failure=keep_missing, denominator=True)
    return Rate(int(succ), int(denom), convention, coverage=full.scored, units=full.interfaces)


def build_synthetic_report(bundle_dir: Path = BUNDLE_DIR) -> dict:
    """Build the four-block SYNTHETIC report via public foldbench APIs."""
    bundle = FrozenBundle.open(bundle_dir)
    selection = [
        {"label": label, "rate": _rnp_rate(
            bundle, "Protenix-v1.csv", rule,
            f"{SYNTHETIC} | model=Protenix-v1 | rule={rule} | success=RMSD below 2.0 A | missing poses excluded",
        )}
        for rule, label in [
            ("rank", "SYNTHETIC rank (highest ranking_score)"),
            ("min_rmsd", "SYNTHETIC in-package oracle (min RMSD)"),
            ("first", "SYNTHETIC first valid row in file order"),
        ]
    ]
    family, model_dir = "interface_protein_protein", "Protenix-v1"
    denominator = [
        {"label": label, "rate": _fbr_rate(
            bundle, family, model_dir, keep,
            f"{SYNTHETIC} | family={family} | model={model_dir} | ranker=rank | success=DockQ at or above 0.23",
        )}
        for keep, label in [
            (False, "SYNTHETIC missing units excluded (drop-missing)"),
            (True, "SYNTHETIC missing units counted as failures"),
        ]
    ]
    external = [
        {"source": "SYNTHETIC external summary A (fabricated; not a published score)", "value": 70.0, "unit": "percent", "status": RECONCILED, "detail": "SYNTHETIC demo: matched under a declared convention."},
        {"source": "SYNTHETIC external summary B (fabricated; not a published score)", "value": 72.5, "unit": "percent", "status": PARTIALLY_COMPARABLE, "detail": "SYNTHETIC demo: documented convention difference."},
        {"source": "SYNTHETIC external summary C (fabricated; not a published score)", "value": 80.0, "unit": "percent", "status": NOT_COMPARABLE, "detail": "SYNTHETIC demo: upstream cohort not reconstructable."},
    ]
    common = rnp.pose_keys(bundle, "Protenix-v1.csv") & rnp.pose_keys(bundle, "Protenix-v0_5_0.csv")
    per_model = {
        label: _rnp_rate(
            bundle, csv_name, "rank",
            f"{SYNTHETIC} | common pose keys only | rule=rank | success=RMSD below 2.0 A",
            only_keys=common,
        )
        for label, csv_name in [("SYNTHETIC Protenix-v1", "Protenix-v1.csv"), ("SYNTHETIC Protenix-v0.5.0", "Protenix-v0_5_0.csv")]
    }
    return build_report([
        selection_block(selection),
        denominator_block(denominator),
        external_block(external),
        cross_model_block(list(per_model), per_model, len(common), "poses"),
    ])


def render_outputs(report: dict, out_dir: Path, bundle_dir: Path = BUNDLE_DIR) -> dict[str, Path]:
    """Write deterministic JSON and HTML outputs (no timestamps)."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    bundle = FrozenBundle.open(bundle_dir)
    paths = {
        "report_json": out_dir / "synthetic-report.json",
        "report_html": out_dir / "synthetic-report.html",
        "run_meta": out_dir / "synthetic-run-meta.json",
    }
    paths["report_json"].write_text(json.dumps(report, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")
    paths["report_html"].write_text(render_html(report), encoding="utf-8")
    paths["run_meta"].write_text(json.dumps({
        "synthetic": True,
        "foldbench_version": foldbench_version,
        "input_sha256": dict(sorted(bundle.files.items())),
        "block_kinds": [b["kind"] for b in report["blocks"]],
    }, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")
    return paths


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-dir", type=Path, default=None)
    parser.add_argument("--bundle-dir", type=Path, default=BUNDLE_DIR)
    args = parser.parse_args(argv)
    report = build_synthetic_report(args.bundle_dir)
    if args.out_dir is None:
        with tempfile.TemporaryDirectory(prefix="foldbench-synthetic-") as tmp:
            paths = render_outputs(report, Path(tmp), args.bundle_dir)
            print(f"SYNTHETIC foldbench {foldbench_version}; verified {len(paths)} deterministic outputs")
    else:
        paths = render_outputs(report, args.out_dir, args.bundle_dir)
        print(f"SYNTHETIC foldbench {foldbench_version}; wrote {', '.join(str(p) for p in paths.values())}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
