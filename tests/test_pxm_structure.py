"""Synthetic-bundle tests for the PXMeter structure adapter."""

from __future__ import annotations

import json

import pytest

from foldbench.adapters import pxm_structure as pxm
from foldbench.adapters.pxm_structure import GOOD_RMSD, PB_CHECKS
from foldbench.data import FrozenBundle, write_manifest

DETAILS_HEADER = (
    "id,name,eval_dataset,seed,sample,eval_type,ranker,entry_id,entity_id_1,"
    "entity_id_2,chain_id_1,chain_id_2,cluster_id,lig_rmsd,pocket_rmsd,"
    + ",".join(PB_CHECKS)
    + ",subset"
)


def detail_row(i, cluster, rmsd, pb_ok, model="M1", ranker="best", subset="All"):
    checks = ",".join("1" if pb_ok else "0" for _ in PB_CHECKS)
    return (
        f"c{i},{model},DS,101,{i % 5},RMSD,{ranker},e{i % 3},1,2,A,B,"
        f"{cluster},{rmsd},{rmsd * 2:.4f},{checks},{subset}"
    )


# Two clusters x 2 rows; cluster K1 has rmsd 1.0 and 3.0 (mean 2.0, SR 0.5),
# cluster K2 has 1.5 and 1.5 (mean 1.5, SR 1.0). Model averages:
# lig_avg_rmsd = (2.0 + 1.5) / 2 = 1.75; SR = (0.5 + 1.0) / 2 = 0.75.
# K1 row 1 pb_ok, row 2 pb_bad; K2 both ok -> pb SR = (0.5 + 1.0)/2 = 0.75.
# pb&good per row: K1: (ok&1.0<=2)=1, (bad)=0 -> 0.5; K2: 1,1 -> 1.0; mean 0.75.
SYNTHETIC = "\n".join(
    [
        DETAILS_HEADER,
        detail_row(0, "K1", 1.0, True),
        detail_row(1, "K1", 3.0, False),
        detail_row(2, "K2", 1.5, True),
        detail_row(3, "K2", 1.5, True),
    ]
)

RESULTS_HEADER = (
    "name,eval_dataset,entry_id_num,cluster_num,ranker,lig_avg_rmsd,lig_rmsd_sr,"
    "ci_lig_avg_rmsd,ci_lig_rmsd_sr," + ",".join(PB_CHECKS)
    + ",pb_all_valid_sr,pb_all_valid_and_good_rmsd_sr,subset\n"
)
RESULTS = (
    RESULTS_HEADER
    + f"M1,DS,4,2,best,1.75,0.75,\"(1,2)\",\"(0,1)\","
    + ",".join("0.75" for _ in PB_CHECKS)
    + ",0.75,0.75,All\n"
)


@pytest.fixture()
def bundle(tmp_path):
    (tmp_path / pxm.RMSD_DETAILS).write_text(SYNTHETIC, encoding="utf-8", newline="")
    (tmp_path / pxm.RMSD_RESULTS).write_text(RESULTS, encoding="utf-8", newline="")
    write_manifest(tmp_path, [pxm.RMSD_DETAILS, pxm.RMSD_RESULTS])
    return FrozenBundle.open(tmp_path)


def test_load_rows_and_summarize(bundle):
    rows = pxm.load_rows(bundle)
    assert len(rows) == 4
    assert rows[0].lig_rmsd == 1.0 and rows[0].pb_all_valid is True
    assert rows[1].pb_all_valid is False

    summary = pxm.summarize(rows, "M1")
    assert summary.n_clusters == 2
    assert summary.lig_avg_rmsd == pytest.approx(1.75)
    assert summary.lig_rmsd_sr == pytest.approx(0.75)
    assert summary.pb_all_valid_sr == pytest.approx(0.75)
    assert summary.pb_all_valid_and_good_rmsd_sr == pytest.approx(0.75)


def test_cluster_mean_not_row_mean(bundle):
    rows = pxm.load_rows(bundle)
    summary = pxm.summarize(rows, "M1")
    # Appending a 5.0 row to K1: cluster mean moves, row mean moves differently,
    # and the SR at cluster level is (1/3 + 1)/2, not the row-level fraction.
    extra = rows[0].__class__(**{**rows[0].__dict__, "lig_rmsd": 5.0, "cluster_id": "K1"})
    rows2 = list(rows) + [extra]
    s2 = pxm.summarize(rows2, "M1")
    assert s2.lig_avg_rmsd == pytest.approx((1.0 + 3.0 + 5.0) / 3 / 2 + 1.5 / 2)
    assert s2.lig_rmsd_sr == pytest.approx((1.0 / 3 + 1.0) / 2)
    row_sr = sum(r.lig_rmsd <= GOOD_RMSD for r in rows2) / len(rows2)  # 3/5
    assert s2.lig_rmsd_sr != pytest.approx(row_sr)


def test_unknown_model_raises_with_known_list(bundle):
    rows = pxm.load_rows(bundle)
    with pytest.raises(Exception, match="known models"):
        pxm.summarize(rows, "nope")


def test_compare_with_published_within_tolerance(bundle):
    rows = pxm.load_rows(bundle)
    summary = pxm.summarize(rows, "M1")
    published = {
        "lig_avg_rmsd": "1.75",
        "lig_rmsd_sr": "0.75",
        "pb_all_valid_sr": "0.75",
        "pb_all_valid_and_good_rmsd_sr": "0.75",
        "cluster_num": "2",
    }
    published.update({name: "0.75" for name in PB_CHECKS})
    errors = pxm.compare_with_published(summary, published)
    assert len(errors) == 4 + len(PB_CHECKS) + 1
    assert max(errors.values()) == pytest.approx(0.0)


def test_per_check_rate_is_cluster_mean(bundle):
    rows = pxm.load_rows(bundle)
    summary = pxm.summarize(rows, "M1")
    assert summary.pb_check_sr["sanitization"] == pytest.approx(0.75)
    assert set(summary.pb_check_sr) == set(PB_CHECKS)


def test_compare_flags_bad_per_check_rate(bundle):
    rows = pxm.load_rows(bundle)
    summary = pxm.summarize(rows, "M1")
    published = {
        "lig_avg_rmsd": "1.75",
        "lig_rmsd_sr": "0.75",
        "pb_all_valid_sr": "0.75",
        "pb_all_valid_and_good_rmsd_sr": "0.75",
        "cluster_num": "2",
    }
    published.update({name: "0.75" for name in PB_CHECKS})
    published["internal_steric_clash"] = "0.50"
    from foldbench.common import AdapterError

    with pytest.raises(AdapterError, match="deviates"):
        pxm.compare_with_published(summary, published)


def test_compare_with_published_flags_deviation():
    summary = pxm.PxmSummary(
        model="M1", ranker="best", subset="All", n_clusters=2,
        lig_avg_rmsd=2.0, lig_rmsd_sr=0.75,
        pb_all_valid_sr=0.75, pb_all_valid_and_good_rmsd_sr=0.75,
    )
    published = {
        "lig_avg_rmsd": "1.75", "lig_rmsd_sr": "0.75",
        "pb_all_valid_sr": "0.75", "pb_all_valid_and_good_rmsd_sr": "0.75",
        "cluster_num": "2",
    }
    from foldbench.common import AdapterError

    with pytest.raises(AdapterError, match="deviates"):
        pxm.compare_with_published(summary, published)


def test_cli_pxm_end_to_end(bundle, capsys):
    from foldbench.cli import main

    assert main(["pxm", str(bundle.root)]) == 0
    out = capsys.readouterr().out
    assert "reconciled 1 (model, ranker) pairs" in out
    assert '"lig_avg_rmsd": 1.75' in out
    assert '"good_rmsd_threshold": 2.0' in out


def test_cli_pxm_json_output(bundle, tmp_path):
    from foldbench.cli import main

    out = tmp_path / "pxm.json"
    assert main(["pxm", str(bundle.root), "--json", str(out)]) == 0
    payload = json.loads(out.read_text(encoding="utf-8"))
    assert payload["reconciliation"]["pairs_checked"] == 1
    assert payload["reconciliation"]["numbers_checked"] == 4 + len(PB_CHECKS) + 1
    assert payload["reconciliation"]["max_abs_deviation"] == pytest.approx(0.0)
    assert payload["rows"][0]["pb_check_sr"]["sanitization"] == pytest.approx(0.75)


def test_details_hash_mismatch_detected(tmp_path):
    (tmp_path / pxm.RMSD_DETAILS).write_text(SYNTHETIC, encoding="utf-8", newline="")
    (tmp_path / pxm.RMSD_RESULTS).write_text(RESULTS, encoding="utf-8", newline="")
    write_manifest(tmp_path, [pxm.RMSD_DETAILS, pxm.RMSD_RESULTS])
    (tmp_path / pxm.RMSD_DETAILS).write_text("tampered", encoding="utf-8")
    with pytest.raises(Exception, match="SHA-256 mismatch"):
        FrozenBundle.open(tmp_path)
