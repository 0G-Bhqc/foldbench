"""CLI-level tests against the synthetic bundle."""

from __future__ import annotations

import json

import pytest

from foldbench.cli import main
from foldbench.data import write_manifest

CSV_NAME = "predictions-and-labels.csv"
MW_NAME = "MW_INPUT_CLARIFICATION.json"

CSV = """id,target,task,true_ic50_um,true_log10_ic50_um,mw,raw,mw_corrected,mw_only,model1,model2,probability_binary,prediction_file
A1,T1,PA,1.0,0.0,300.0,-1.0,-2.0,-5.0,-0.5,-1.5,0.9,x.json
A2,T1,PA,10.0,1.0,400.0,0.0,-1.0,-5.0,0.5,1.5,0.1,x.json
B1,T2,PA,0.1,-1.0,350.0,-2.0,-3.0,-5.0,-1.5,-2.5,0.8,y.json
B2,T2,A,1.0,0.0,450.0,-1.0,-2.0,-5.0,-0.5,-1.5,0.9,y.json
B3,T2,A,10.0,1.0,500.0,0.5,-0.5,-5.0,1.0,0.0,0.2,y.json
"""


@pytest.fixture()
def bundle_dir(tmp_path):
    (tmp_path / CSV_NAME).write_text(CSV, encoding="utf-8", newline="")
    mw = {"pairs": [
        {"id": "A1", "target": "T1", "processed_manifest_mw": 300.0, "raw": -1.0,
         "cli_mw_corrected_fp64": 0.0, "true_log10_ic50_um": 0.0},
        {"id": "A2", "target": "T1", "processed_manifest_mw": 400.0, "raw": 0.0,
         "cli_mw_corrected_fp64": 0.0, "true_log10_ic50_um": 1.0},
        {"id": "B1", "target": "T2", "processed_manifest_mw": 350.0, "raw": -2.0,
         "cli_mw_corrected_fp64": 0.0, "true_log10_ic50_um": -1.0},
        {"id": "B2", "target": "T2", "processed_manifest_mw": 450.0, "raw": -1.0,
         "cli_mw_corrected_fp64": 0.0, "true_log10_ic50_um": 0.0},
        {"id": "B3", "target": "T2", "processed_manifest_mw": 500.0, "raw": 0.5,
         "cli_mw_corrected_fp64": 0.0, "true_log10_ic50_um": 1.0},
    ]}
    (tmp_path / MW_NAME).write_text(json.dumps(mw), encoding="utf-8")
    write_manifest(tmp_path, [CSV_NAME, MW_NAME])
    return tmp_path


def test_verify_ok(bundle_dir, capsys):
    assert main(["verify", str(bundle_dir)]) == 0
    assert "OK 5 records" in capsys.readouterr().out


def test_verify_tampered(bundle_dir):
    (bundle_dir / CSV_NAME).write_text("x", encoding="utf-8")
    assert main(["verify", str(bundle_dir)]) == 2


def test_report_writes_json_and_html(bundle_dir, tmp_path):
    out_json = tmp_path / "report.json"
    out_html = tmp_path / "report.html"
    assert main(["report", str(bundle_dir), "--json", str(out_json), "--html", str(out_html)]) == 0
    report = json.loads(out_json.read_text(encoding="utf-8"))
    assert report["cohort"]["total"] == 5
    assert report["matrix"]["raw"]["pearson"]["n"] == {"T1": 2, "T2": 3}
    html = out_html.read_text(encoding="utf-8")
    assert "foldbench report" in html and "<table>" in html


def test_report_identity_flag(tmp_path, bundle_dir):
    # Exclude both T1 rows: a 1-row group has no correlation, mirroring the
    # real data's behavior for tiny groups.
    audit = [
        {"id": "A1", "target": "T1", "type": "stereochemistry"},
        {"id": "A2", "target": "T1", "type": "different_molecular_graph"},
    ]
    audit_path = tmp_path / "audit.json"
    audit_path.write_text(json.dumps(audit), encoding="utf-8")
    out = tmp_path / "report.json"
    assert main(["report", str(bundle_dir), "--identity", str(audit_path), "--json", str(out)]) == 0
    report = json.loads(out.read_text(encoding="utf-8"))
    assert report["cohort"]["retained"] == 3
    assert report["excluded_ids"] == {
        "A1": {"target": "T1", "type": "stereochemistry"},
        "A2": {"target": "T1", "type": "different_molecular_graph"},
    }


def test_manifest_command(tmp_path):
    f = tmp_path / "a.txt"
    f.write_text("hello", encoding="utf-8")
    assert main(["manifest", str(tmp_path), "a.txt"]) == 0
    manifest = json.loads((tmp_path / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["files"]["a.txt"] == "2cf24dba5fb0a30e26e83b2ac5b9e29e1b161e5c1fa7425e73043362938b9824"


def test_unknown_command_fails():
    with pytest.raises(SystemExit):
        main(["nope"])
