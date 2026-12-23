#!/usr/bin/env python3
"""Offline, dependency-free example for the foldbench structure-report audit.

SYNTHETIC INPUTS ONLY.  This script reads ``synthetic-bundle/`` next to itself:
a fabricated mini bundle whose identifiers are prefixed ``SYNTHETIC``.  It does
not touch real frozen packages, does not run a model and does not recompute any
biological structure metric.  It only feeds the existing foldbench adapters and
``foldbench.compare`` API to demonstrate the report contract:

- every rate carries successes, an explicit denominator, a convention, coverage
  and units;
- a zero denominator stays undefined (no ``rate_percent``; HTML shows ``n/a``);
- an unknown comparability status or duplicate block kind is rejected loudly;
- external numbers carry ``reconciled`` / ``partially_comparable`` /
  ``not_comparable`` and are never merged with foldbench's own rates;
- cross-model rates cover only the common unit key set and state its size;
- no winner is declared anywhere.

Run with an isolated interpreter (no site/user paths, no bytecode, no pytest
cache):

    python -I -B projects/foldbench/docs/protein-report/offline_example.py
    python -I -B projects/foldbench/docs/protein-report/offline_example.py \\
        --out-dir <temporary-dir>

Outputs are deterministic (no timestamps) so two runs are byte-identical.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
FOLDBENCH_ROOT = HERE.parents[1]  # docs/protein-report -> docs -> foldbench
SRC = FOLDBENCH_ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from foldbench import __version__ as foldbench_version  # noqa: E402
from foldbench.adapters import foldbench_raw as fbr  # noqa: E402
from foldbench.adapters import runs_n_poses as rnp  # noqa: E402
from foldbench.compare import (  # noqa: E402
    NOT_COMPARABLE,
    PARTIALLY_COMPARABLE,
    RECONCILED,
    Rate,
    build_report,
    cross_model_block,
    denominator_block,
    external_block,
    render_html,
    selection_block,
)
from foldbench.data import FrozenBundle  # noqa: E402

BUNDLE_DIR = HERE / "synthetic-bundle"
DEFAULT_OUT_DIR = HERE / "generated"
SYNTHETIC = "SYNTHETIC (fabricated, not real benchmark data)"


def _rnp_rate(
    bundle: FrozenBundle,
    csv_name: str,
    rule: str,
    convention: str,
    only_keys: set[tuple] | None = None,
) -> Rate:
    full = rnp.summarize(bundle, csv_name, rule, only_keys=only_keys)
    successes = rnp.summarize(
        bundle, csv_name, rule, only_keys=only_keys, successes=True
    )
    denominator = rnp.summarize(
        bundle, csv_name, rule, only_keys=only_keys, denominator=True
    )
    return Rate(
        int(successes),
        int(denominator),
        convention,
        coverage=full.scored,
        units=full.poses,
    )


def _fbr_rate(
    bundle: FrozenBundle,
    family: str,
    model_dir: str,
    count_missing_as_failure: bool,
    convention: str,
) -> Rate:
    full = fbr.summarize_family(
        bundle, family, model_dir,
        count_missing_as_failure=count_missing_as_failure,
    )
    successes = fbr.summarize_family(
        bundle, family, model_dir,
        count_missing_as_failure=count_missing_as_failure, successes=True,
    )
    denominator = fbr.summarize_family(
        bundle, family, model_dir,
        count_missing_as_failure=count_missing_as_failure, denominator=True,
    )
    return Rate(
        int(successes),
        int(denominator),
        convention,
        coverage=full.scored,
        units=full.interfaces,
    )


def build_synthetic_report(bundle_dir: Path = BUNDLE_DIR) -> dict:
    """Build the four-block SYNTHETIC report through the public API."""
    bundle = FrozenBundle.open(bundle_dir)

    # Block 1: selection sensitivity over the same synthetic poses.
    selection_entries = []
    for rule, label in [
        ("rank", "SYNTHETIC rank (highest ranking_score)"),
        ("min_rmsd", "SYNTHETIC in-package oracle (min RMSD)"),
        ("first", "SYNTHETIC first valid row in file order"),
    ]:
        selection_entries.append({
            "label": label,
            "rate": _rnp_rate(
                bundle, "Protenix-v1.csv", rule,
                f"{SYNTHETIC} | model=Protenix-v1 | rule={rule} | "
                "success=RMSD below 2.0 A | missing poses excluded",
            ),
        })

    # Block 2: same selection, different treatment of missing units.
    family, model_dir = "interface_protein_protein", "Protenix-v1"
    denominator_entries = []
    for keep, label in [
        (False, "SYNTHETIC missing units excluded (drop-missing)"),
        (True, "SYNTHETIC missing units counted as failures"),
    ]:
        denominator_entries.append({
            "label": label,
            "rate": _fbr_rate(
                bundle, family, model_dir, keep,
                f"{SYNTHETIC} | family={family} | model={model_dir} | "
                "ranker=rank | success=DockQ at or above 0.23",
            ),
        })

    # Block 3: external numbers with the closed comparability vocabulary.
    external_entries = [
        {
            "source": "SYNTHETIC external summary A (fabricated; not a published score)",
            "value": 70.0,
            "unit": "percent",
            "status": RECONCILED,
            "detail": (
                "SYNTHETIC demo: a published artifact was matched number-by-number "
                "under a declared convention. Value is fabricated and is never "
                "merged with foldbench rates."
            ),
        },
        {
            "source": "SYNTHETIC external summary B (fabricated; not a published score)",
            "value": 72.5,
            "unit": "percent",
            "status": PARTIALLY_COMPARABLE,
            "detail": (
                "SYNTHETIC demo: same benchmark family but a convention difference "
                "is documented. Value is fabricated and is never merged."
            ),
        },
        {
            "source": "SYNTHETIC external summary C (fabricated; not a published score)",
            "value": 80.0,
            "unit": "percent",
            "status": NOT_COMPARABLE,
            "detail": (
                "SYNTHETIC demo: upstream cohort or pipeline cannot be reconstructed "
                "from frozen inputs. Value is carried verbatim and never merged."
            ),
        },
    ]

    # Block 4: cross-model over the common pose key set only.
    common = (
        rnp.pose_keys(bundle, "Protenix-v1.csv")
        & rnp.pose_keys(bundle, "Protenix-v0_5_0.csv")
    )
    per_model = {}
    for model_label, csv_name in [
        ("SYNTHETIC Protenix-v1", "Protenix-v1.csv"),
        ("SYNTHETIC Protenix-v0.5.0", "Protenix-v0_5_0.csv"),
    ]:
        per_model[model_label] = _rnp_rate(
            bundle, csv_name, "rank",
            f"{SYNTHETIC} | common pose keys only | rule=rank | "
            "success=RMSD below 2.0 A",
            only_keys=common,
        )

    return build_report([
        selection_block(selection_entries),
        denominator_block(denominator_entries),
        external_block(external_entries),
        cross_model_block(list(per_model), per_model, len(common), "poses"),
    ])


def run_edge_checks() -> dict:
    """Exercise the explicit failure/undefined contracts with assertions."""
    zero = Rate(0, 0, f"{SYNTHETIC} zero-denominator probe")
    zero_dict = zero.to_dict()
    assert zero.rate is None
    assert "rate_percent" not in zero_dict
    zero_report = build_report([selection_block([
        {"label": "SYNTHETIC zero-denominator probe", "rate": zero},
    ])])
    zero_html = render_html(zero_report)
    assert "n/a" in zero_html
    json.dumps(zero_report, allow_nan=False)

    try:
        external_block([{
            "source": "SYNTHETIC unknown-status probe",
            "value": 1.0,
            "unit": "percent",
            "status": "reproduced",  # outside the closed vocabulary
            "detail": "must be rejected",
        }])
    except ValueError as exc:
        unknown_status = {"rejected": True, "error": str(exc)}
    else:  # pragma: no cover - assertion guards the contract
        raise AssertionError("unknown comparability status was accepted")

    try:
        build_report([
            selection_block([{"label": "SYNTHETIC a", "rate": Rate(1, 2, "c")}]),
            selection_block([{"label": "SYNTHETIC b", "rate": Rate(1, 2, "c")}]),
        ])
    except ValueError as exc:
        duplicate_blocks = {"rejected": True, "error": str(exc)}
    else:  # pragma: no cover - assertion guards the contract
        raise AssertionError("duplicate block kinds were accepted")

    ext = external_block([{
        "source": "SYNTHETIC not-comparable probe",
        "value": 80.0,
        "unit": "percent",
        "status": NOT_COMPARABLE,
        "detail": "must stay in the external block",
    }])
    ref = ext["references"][0]
    assert ref["status"] == NOT_COMPARABLE
    assert ref["value"] == 80.0
    assert not ({"successes", "denominator", "rate_percent"} & set(ref))

    return {
        "zero_denominator": {
            "rate": zero.rate,
            "rate_percent_present": "rate_percent" in zero_dict,
            "html_renders_n_a": "n/a" in zero_html,
        },
        "unknown_comparability_status": unknown_status,
        "duplicate_block_kinds": duplicate_blocks,
        "not_comparable": {
            "kept_in_external_block": True,
            "merged_into_rates": False,
            "value_verbatim": ref["value"],
        },
    }


def render_outputs(
    report: dict,
    out_dir: Path = DEFAULT_OUT_DIR,
    bundle_dir: Path = BUNDLE_DIR,
) -> dict:
    """Write JSON, HTML, run metadata and edge-check results."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    json_text = json.dumps(report, indent=2, ensure_ascii=False, allow_nan=False)
    html_text = render_html(report)
    bundle = FrozenBundle.open(bundle_dir)
    meta = {
        "synthetic": True,
        "warning": (
            "SYNTHETIC bundle only; not published benchmark data. "
            "No model was run and no biological structure metric was recomputed."
        ),
        "foldbench_version": foldbench_version,
        "bundle_dir": "synthetic-bundle",
        "input_sha256": dict(sorted(bundle.files.items())),
        "block_kinds": [b["kind"] for b in report["blocks"]],
    }
    files = {
        "report_json": out_dir / "synthetic-report.json",
        "report_html": out_dir / "synthetic-report.html",
        "run_meta": out_dir / "synthetic-run-meta.json",
        "edge_checks": out_dir / "edge-checks.json",
    }
    files["report_json"].write_text(json_text + "\n", encoding="utf-8")
    files["report_html"].write_text(html_text, encoding="utf-8")
    files["run_meta"].write_text(
        json.dumps(meta, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    files["edge_checks"].write_text(
        json.dumps(run_edge_checks(), indent=2, ensure_ascii=False, allow_nan=False)
        + "\n",
        encoding="utf-8",
    )
    return {k: str(v) for k, v in files.items()}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--bundle-dir", type=Path, default=BUNDLE_DIR)
    args = parser.parse_args(argv)

    report = build_synthetic_report(args.bundle_dir)
    paths = render_outputs(report, args.out_dir, args.bundle_dir)

    sel = report["blocks"][0]["rates"]
    den = report["blocks"][1]["rates"]
    ext = report["blocks"][2]["references"]
    cm = report["blocks"][3]
    print("SYNTHETIC offline example (not a leaderboard; no real benchmark data)")
    try:
        bundle_shown = Path(args.bundle_dir).resolve().relative_to(HERE)
    except ValueError:
        bundle_shown = Path(args.bundle_dir)
    print(f"foldbench {foldbench_version}; bundle: {bundle_shown}")
    print("blocks: " + ", ".join(b["kind"] for b in report["blocks"]))
    for label, rate in sel.items():
        print(f"  selection {label}: {rate['successes']}/{rate['denominator']}")
    for label, rate in den.items():
        print(f"  denominator {label}: {rate['successes']}/{rate['denominator']}")
    print(f"  external references: {len(ext)} statuses: "
          + ", ".join(r["status"] for r in ext))
    print(f"  cross_model common_units={cm['common_units']} unit={cm['unit']}")
    for label, rate in cm["rates"].items():
        print(f"  cross_model {label}: {rate['successes']}/{rate['denominator']}")
    print("edge checks: zero-denominator undefined (n/a); "
          "unknown status rejected; duplicate blocks rejected; "
          "not_comparable kept separate")
    for name, path in paths.items():
        try:
            shown = Path(path).resolve().relative_to(HERE)
        except ValueError:
            shown = Path(path)
        print(f"wrote {name}: {shown}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
