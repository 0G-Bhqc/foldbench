"""Full-cohort regression against the M0 frozen community inputs.

Skipped unless ``FOLDBENCH_M0_BUNDLE`` points at a directory containing the
five pinned files with a ``manifest.json`` (see
``docs/datasets.md#boltz-community636`` for how to fetch them).  The reference
JSON is read lazily from ``FOLDBENCH_M0_REFERENCE`` or
``<bundle>/result.json`` (skipped if absent).
"""

from __future__ import annotations

import json
import os
from pathlib import Path

import pytest

from foldbench.adapters import boltz_community636 as boltz
from foldbench.data import FrozenBundle
from foldbench.report import build_report

BUNDLE = os.environ.get("FOLDBENCH_M0_BUNDLE")
pytestmark = pytest.mark.skipif(
    not BUNDLE, reason="set FOLDBENCH_M0_BUNDLE to the frozen M0 data directory"
)


@pytest.fixture(scope="module")
def reference():
    ref_env = os.environ.get("FOLDBENCH_M0_REFERENCE")
    ref_path = Path(ref_env) if ref_env else Path(BUNDLE) / "result.json"
    if not ref_path.is_file():
        pytest.skip(f"M0 reference JSON not found: {ref_path}")
    return json.loads(ref_path.read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def report(reference):
    bundle = FrozenBundle.open(BUNDLE)
    records = boltz.load_records(bundle)
    excluded = {
        key: {"target": value["target"], "type": value["type"]}
        for key, value in reference["identity_mismatches"].items()
    }
    return build_report(
        records,
        bundle=bundle,
        excluded_ids=excluded,
        reference_mix=boltz.REFERENCE_MIX,
    )


FIELD_MAP = {  # foldbench report field -> M0 result.json field
    "raw": "raw",
    "mw_corrected_csv": "mw_corrected",
    "mw_corrected_cli": "cli_mw",
    "model1": "model1",
    "model2": "model2",
}


@pytest.mark.parametrize("prediction,m0", FIELD_MAP.items())
def test_full_cohort_matches_m0(report, reference, prediction, m0):
    row = report["matrix"][prediction]["pearson"]
    ref = reference["matrix"][m0]
    for target in ("L1000", "L3000"):
        assert row["per_target"][target] == pytest.approx(ref["per_target"][target], abs=1e-12)
    assert row["uniform"] == pytest.approx(ref["uniform"], abs=1e-12)
    assert row["weighted"] == pytest.approx(ref["weighted"], abs=1e-12)


def test_retained_cohort_matches_m0(report, reference):
    row = report["retained"]["mw_corrected_cli"]["pearson"]
    ref = reference["matched_only_cli_mw"]
    for target in ("L1000", "L3000"):
        assert row["per_target"][target] == pytest.approx(ref["per_target"][target], abs=1e-12)
    assert row["uniform"] == pytest.approx(ref["uniform"], abs=1e-12)
    assert row["weighted"] == pytest.approx(ref["weighted"], abs=1e-12)
    assert row["weighted_at_reference_mix"] == pytest.approx(
        ref["weighted_at_original_mix"], abs=1e-12
    )


def test_cohort_counts(report):
    assert report["cohort"]["total"] == 140
    assert report["cohort"]["retained"] == 121
    assert report["cohort"]["per_target_total"] == {"L1000": 17, "L3000": 123}
    assert report["cohort"]["per_target_retained"] == {"L1000": 12, "L3000": 109}
