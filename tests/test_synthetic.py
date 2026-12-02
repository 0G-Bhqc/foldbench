"""Synthetic-bundle tests for the data layer, adapter, and report builder.

Builds a tiny frozen bundle in tmp_path (with a real manifest), loads it
through the public API, and asserts conventions end to end without any
external data.
"""

from __future__ import annotations

import json

import pytest

from foldbench.adapters import boltz_community636 as boltz
from foldbench.adapters.boltz_community636 import mw_correct
from foldbench.common import Record
from foldbench.data import FrozenBundle, HashMismatchError, write_manifest
from foldbench.report import build_report

CSV_NAME = boltz.CSV_NAME
MW_NAME = boltz.MW_NAME

CSV = """id,target,task,true_ic50_um,true_log10_ic50_um,mw,raw,mw_corrected,mw_only,model1,model2,probability_binary,prediction_file
A1,T1,PA,1.0,0.0,300.0,-1.0,-2.0,-5.0,-0.5,-1.5,0.9,x.json
A2,T1,PA,10.0,1.0,400.0,0.0,-1.0,-5.0,0.5,1.5,0.1,x.json
B1,T2,PA,0.1,-1.0,350.0,-2.0,-3.0,-5.0,-1.5,-2.5,0.8,y.json
B2,T2,A,1.0,0.0,450.0,-1.0,-2.0,-5.0,-0.5,-1.5,0.9,y.json
B3,T2,A,10.0,1.0,500.0,0.5,-0.5,-5.0,1.0,0.0,0.2,y.json
"""

MW = {
    "pairs": [
        {"id": "A1", "target": "T1", "csv_molwt": 300.0, "processed_manifest_mw": 300.0,
         "raw": -1.0, "cli_mw_corrected_fp64": mw_correct(-1.0, 300.0), "true_log10_ic50_um": 0.0},
        {"id": "A2", "target": "T1", "csv_molwt": 400.0, "processed_manifest_mw": 400.0,
         "raw": 0.0, "cli_mw_corrected_fp64": mw_correct(0.0, 400.0), "true_log10_ic50_um": 1.0},
        {"id": "B1", "target": "T2", "csv_molwt": 350.0, "processed_manifest_mw": 350.0,
         "raw": -2.0, "cli_mw_corrected_fp64": mw_correct(-2.0, 350.0), "true_log10_ic50_um": -1.0},
        {"id": "B2", "target": "T2", "csv_molwt": 450.0, "processed_manifest_mw": 450.0,
         "raw": -1.0, "cli_mw_corrected_fp64": mw_correct(-1.0, 450.0), "true_log10_ic50_um": 0.0},
        {"id": "B3", "target": "T2", "csv_molwt": 500.0, "processed_manifest_mw": 500.0,
         "raw": 0.5, "cli_mw_corrected_fp64": mw_correct(0.5, 500.0), "true_log10_ic50_um": 1.0},
    ]
}


@pytest.fixture()
def bundle(tmp_path):
    (tmp_path / CSV_NAME).write_text(CSV, encoding="utf-8", newline="")
    (tmp_path / MW_NAME).write_text(json.dumps(MW), encoding="utf-8")
    write_manifest(tmp_path, [CSV_NAME, MW_NAME])
    return FrozenBundle.open(tmp_path)


def test_bundle_verifies_and_loads(bundle):
    records = boltz.load_records(bundle)
    assert [r.id for r in records] == ["A1", "A2", "B1", "B2", "B3"]
    assert records[0].truth == 0.0
    assert records[0].weights["mw_cli"] == 300.0
    assert set(records[0].predictions) == {
        "raw", "mw_corrected_csv", "mw_corrected_cli", "model1", "model2",
    }


def test_hash_mismatch_detected(tmp_path):
    (tmp_path / CSV_NAME).write_text(CSV.replace("-1.0,", "-9.0,"), encoding="utf-8", newline="")
    (tmp_path / MW_NAME).write_text(json.dumps(MW), encoding="utf-8")
    write_manifest(tmp_path, [CSV_NAME, MW_NAME])
    # Tamper after pinning.
    (tmp_path / CSV_NAME).write_text("tampered", encoding="utf-8")
    with pytest.raises(HashMismatchError, match=CSV_NAME):
        FrozenBundle.open(tmp_path)


def test_missing_file_detected(tmp_path):
    (tmp_path / CSV_NAME).write_text(CSV, encoding="utf-8", newline="")
    (tmp_path / MW_NAME).write_text(json.dumps(MW), encoding="utf-8")
    write_manifest(tmp_path, [CSV_NAME, MW_NAME])
    (tmp_path / MW_NAME).unlink()
    with pytest.raises(FileNotFoundError):
        FrozenBundle.open(tmp_path)


def test_adapter_reference_crosscheck(bundle):
    records = boltz.load_records(bundle)
    errors = boltz.verify_reference(records, MW)
    assert errors["raw"] == pytest.approx(0.0)
    assert errors["cli_mw_corrected"] <= 1e-15


def test_report_cohorts_and_reference_mix(bundle):
    records = boltz.load_records(bundle)
    # Exclude A1 and A2 together so the retained T1 group still has >= 2 rows;
    # a single-row group has no correlation, exactly as the real data would.
    excluded = {
        "A1": {"target": "T1", "type": "stereochemistry"},
        "A2": {"target": "T1", "type": "different_molecular_graph"},
    }
    report = build_report(records, bundle=bundle, excluded_ids=excluded,
                          reference_mix={"T1": 2, "T2": 3})
    assert report["cohort"] == {
        "total": 5, "excluded": 2, "retained": 3,
        "per_target_total": {"T1": 2, "T2": 3},
        "per_target_retained": {"T2": 3},
    }
    raw = report["matrix"]["raw"]["pearson"]
    assert raw["n"] == {"T1": 2, "T2": 3}
    # T1 raw: truth (0,1) vs raw (-1,0) -> r = 1; T2 (below).
    t2 = report["matrix"]["raw"]["pearson"]["per_target"]["T2"]
    expected_t2 = _pearson([-1.0, 0.0, 1.0], [-2.0, -1.0, 0.5])
    assert t2 == pytest.approx(expected_t2)
    assert report["retained"]["raw"]["pearson"]["per_target"] == {"T2": pytest.approx(expected_t2)}
    # T1 dropped entirely: no weighted_at_reference_mix cell is emitted.
    assert "weighted_at_reference_mix" not in report["retained"]["raw"]["pearson"]


def _pearson(xs, ys):
    import statistics

    return statistics.correlation(xs, ys)


def test_report_deterministic_json(bundle):
    import json as jsonlib

    records = boltz.load_records(bundle)
    one = jsonlib.dumps(build_report(records, bundle=bundle), sort_keys=False)
    two = jsonlib.dumps(
        build_report(boltz.load_records(FrozenBundle.open(bundle.root)), bundle=bundle)
    )
    assert one == two


def test_groups_rejects_unknown_prediction(bundle):
    records = boltz.load_records(bundle)
    with pytest.raises(ValueError, match="lacks prediction"):
        boltz.groups(records, "nope")


def test_duplicate_ids_rejected():
    from foldbench.common import AdapterError, require_unique_ids

    r = Record(id="A", target="T", truth=0.0, predictions={"raw": 0.0})
    with pytest.raises(AdapterError, match="duplicate record id"):
        require_unique_ids([r, r])


def test_mw_correction_formula():
    # Upstream transform on a known point: a*raw + b*mw**c + d.
    value = mw_correct(-1.5098105669021606, 411.28300000000024)
    assert value == pytest.approx(-2.3805611387818498, abs=1e-15)
