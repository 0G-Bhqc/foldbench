"""Synthetic-bundle tests for the PXMeter DockQ and LDDT tracks."""

from __future__ import annotations

import json

import pytest

from foldbench.adapters import pxm_structure as pxm
from foldbench.common import AdapterError
from foldbench.data import FrozenBundle, write_manifest

DOCKQ_HEADER = (
    "id,name,eval_dataset,seed,sample,ranker,eval_type,entry_id,entity_id_1,"
    "entity_id_2,chain_id_1,chain_id_2,cluster_id,dockq,subset"
)
LDDT_HEADER = (
    "id,name,eval_dataset,seed,sample,ranker,eval_type,entry_id,entity_id_1,"
    "entity_id_2,chain_id_1,chain_id_2,cluster_id,lddt,subset"
)
DOCKQ_RESULTS_HEADER = (
    "name,eval_dataset,eval_type,entry_id_num,cluster_num,ranker,"
    "avg_dockq_avg_sr,avg_dockq_sr_avg_sr,ci_avg_dockq_avg_sr,"
    "ci_avg_dockq_sr_avg_sr,subset\n"
)
LDDT_RESULTS_HEADER = (
    "name,eval_dataset,eval_type,entry_id_num,cluster_num,ranker,lddt,"
    "ci_lddt,subset\n"
)


def dockq_detail(i, cluster, value, model="M1", eval_type="Protein-Protein"):
    return f"c{i},{model},DS,101,{i % 5},best,{eval_type},e{i % 3},1,2,A,B,{cluster},{value},All"


def lddt_detail(i, cluster, value, model="M1", eval_type="Intra-Protein"):
    return f"c{i},{model},DS,101,{i % 5},best,{eval_type},e{i % 3},1,2,A,B,{cluster},{value},All"


# DockQ: K1 rows 0.10 and 0.50 (cluster mean 0.30, so the cluster passes the
# 0.23 threshold) while its rows are one pass and one fail; K2 has two fails.
# Cluster-level SR = (1 + 0) / 2 = 0.5; row-level SR = (0.5 + 0) / 2 = 0.25.
DOCKQ_DETAILS = "\n".join(
    [DOCKQ_HEADER]
    + [
        dockq_detail(0, "K1", 0.10),
        dockq_detail(1, "K1", 0.50),
        dockq_detail(2, "K2", 0.10),
        dockq_detail(3, "K2", 0.10),
    ]
)
DOCKQ_RESULTS = (
    DOCKQ_RESULTS_HEADER
    + 'M1,DS,Protein-Protein,4,2,best,0.5,0.25,"(0,1)","(0,1)",All\n'
)

# LDDT: K1 has three 0.8 rows, K2 one 0.4 row. Cluster mean = 0.6; the plain
# row mean would be 0.7, so this distinguishes the two aggregations.
LDDT_DETAILS = "\n".join(
    [LDDT_HEADER]
    + [
        lddt_detail(0, "K1", 0.8),
        lddt_detail(1, "K1", 0.8),
        lddt_detail(2, "K1", 0.8),
        lddt_detail(3, "K2", 0.4),
    ]
)
LDDT_RESULTS = LDDT_RESULTS_HEADER + 'M1,DS,Intra-Protein,4,2,best,0.6,"(0,1)",All\n'


def write_bundle(tmp_path, files):
    for name, text in files.items():
        (tmp_path / name).write_text(text, encoding="utf-8", newline="")
    write_manifest(tmp_path, list(files))
    return FrozenBundle.open(tmp_path)


@pytest.fixture()
def dockq_bundle(tmp_path):
    return write_bundle(
        tmp_path, {pxm.DOCKQ_DETAILS: DOCKQ_DETAILS, pxm.DOCKQ_RESULTS: DOCKQ_RESULTS}
    )


@pytest.fixture()
def lddt_bundle(tmp_path):
    return write_bundle(
        tmp_path, {pxm.LDDT_DETAILS: LDDT_DETAILS, pxm.LDDT_RESULTS: LDDT_RESULTS}
    )


def test_dockq_cluster_level_vs_row_level_success(dockq_bundle):
    rows = pxm.load_dockq_rows(dockq_bundle)
    summary = pxm.summarize_dockq(rows, "M1", "DS", "Protein-Protein")
    assert summary.n_clusters == 2
    assert summary.cluster_sr == pytest.approx(0.5)
    assert summary.row_sr == pytest.approx(0.25)
    assert summary.cluster_sr != pytest.approx(summary.row_sr)

    published = {
        "avg_dockq_avg_sr": "0.5",
        "avg_dockq_sr_avg_sr": "0.25",
        "cluster_num": "2",
    }
    assert max(pxm.compare_dockq_with_published(summary, published).values()) == pytest.approx(0.0)


def test_dockq_index_matches_row_scan(dockq_bundle):
    rows = pxm.load_dockq_rows(dockq_bundle)
    index = pxm.index_dockq_rows(rows)
    from_rows = pxm.summarize_dockq(rows, "M1", "DS", "Protein-Protein")
    from_index = pxm.summarize_dockq_index(index, "M1", "DS", "Protein-Protein")
    assert from_index == from_rows


def test_dockq_key_separates_eval_dataset_type_and_subset():
    rows = [
        pxm.DockQRow("M", "DS", "Protein-Protein", "best", "All", "K", 0.5),
        pxm.DockQRow("M", "DS", "Protein-Protein", "best", "All", "K", 0.5),
        pxm.DockQRow("M", "AF3-AB", "Protein-Protein", "best", "All", "K", 0.1),
        pxm.DockQRow("M", "DS", "DNA-Protein", "best", "All", "K", 0.1),
        pxm.DockQRow("M", "DS", "Protein-Protein", "best", "Antibody=True", "K", 0.1),
    ]
    pp = pxm.summarize_dockq(rows, "M", "DS", "Protein-Protein")
    af3 = pxm.summarize_dockq(rows, "M", "AF3-AB", "Protein-Protein")
    dna = pxm.summarize_dockq(rows, "M", "DS", "DNA-Protein")
    antibody = pxm.summarize_dockq(rows, "M", "DS", "Protein-Protein", subset="Antibody=True")
    assert (pp.cluster_sr, pp.row_sr) == (1.0, 1.0)
    assert (af3.cluster_sr, af3.row_sr) == (0.0, 0.0)
    assert (dna.cluster_sr, dna.row_sr) == (0.0, 0.0)
    assert (antibody.cluster_sr, antibody.row_sr) == (0.0, 0.0)


def test_dockq_compare_flags_deviation():
    summary = pxm.DockQSummary(
        model="M1",
        eval_dataset="DS",
        eval_type="Protein-Protein",
        ranker="best",
        subset="All",
        n_clusters=2,
        cluster_sr=0.5,
        row_sr=0.5,
    )
    published = {
        "avg_dockq_avg_sr": "0.5",
        "avg_dockq_sr_avg_sr": "0.25",
        "cluster_num": "2",
    }
    with pytest.raises(AdapterError, match="deviates"):
        pxm.compare_dockq_with_published(summary, published)


def test_lddt_cluster_mean_not_row_mean(lddt_bundle):
    rows = pxm.load_lddt_rows(lddt_bundle)
    summary = pxm.summarize_lddt(rows, "M1", "DS", "Intra-Protein")
    assert summary.n_clusters == 2
    assert summary.lddt == pytest.approx(0.6)
    row_mean = (0.8 + 0.8 + 0.8 + 0.4) / 4
    assert summary.lddt != pytest.approx(row_mean)

    published = {"lddt": "0.6", "cluster_num": "2"}
    assert max(pxm.compare_lddt_with_published(summary, published).values()) == pytest.approx(0.0)


def test_lddt_index_matches_row_scan(lddt_bundle):
    rows = pxm.load_lddt_rows(lddt_bundle)
    index = pxm.index_lddt_rows(rows)
    from_rows = pxm.summarize_lddt(rows, "M1", "DS", "Intra-Protein")
    from_index = pxm.summarize_lddt_index(index, "M1", "DS", "Intra-Protein")
    assert from_index == from_rows


def test_unknown_group_raises_with_known_keys(dockq_bundle):
    rows = pxm.load_dockq_rows(dockq_bundle)
    with pytest.raises(AdapterError, match="known keys"):
        pxm.summarize_dockq(rows, "M1", "DS", "DNA-Protein")


def test_cli_all_tracks_end_to_end(dockq_bundle, capsys):
    # Add the LDDT files to the same directory and re-pin the manifest.
    (dockq_bundle.root / pxm.LDDT_DETAILS).write_text(LDDT_DETAILS, encoding="utf-8", newline="")
    (dockq_bundle.root / pxm.LDDT_RESULTS).write_text(LDDT_RESULTS, encoding="utf-8", newline="")
    write_manifest(
        dockq_bundle.root,
        [pxm.DOCKQ_DETAILS, pxm.DOCKQ_RESULTS, pxm.LDDT_DETAILS, pxm.LDDT_RESULTS],
    )
    from foldbench.cli import main

    assert main(["pxm", str(dockq_bundle.root), "--track", "all"]) == 0
    out = capsys.readouterr().out
    assert "reconciled 2 published rows across dockq, lddt" in out


def test_cli_all_tracks_json(dockq_bundle, tmp_path):
    (dockq_bundle.root / pxm.LDDT_DETAILS).write_text(LDDT_DETAILS, encoding="utf-8", newline="")
    (dockq_bundle.root / pxm.LDDT_RESULTS).write_text(LDDT_RESULTS, encoding="utf-8", newline="")
    write_manifest(
        dockq_bundle.root,
        [pxm.DOCKQ_DETAILS, pxm.DOCKQ_RESULTS, pxm.LDDT_DETAILS, pxm.LDDT_RESULTS],
    )
    from foldbench.cli import main

    out = tmp_path / "all.json"
    assert main(["pxm", str(dockq_bundle.root), "--track", "all", "--json", str(out)]) == 0
    payload = json.loads(out.read_text(encoding="utf-8"))
    assert payload["track"] == "all"
    assert set(payload["tracks"]) == {"dockq", "lddt"}
    assert payload["reconciliation"]["pairs_checked"] == 2
    assert payload["reconciliation"]["numbers_checked"] == 5
    assert payload["reconciliation"]["by_track"]["dockq"]["pairs_checked"] == 1
    assert payload["tracks"]["dockq"]["rows"][0]["avg_dockq_avg_sr"] == pytest.approx(0.5)
    assert payload["tracks"]["lddt"]["rows"][0]["lddt"] == pytest.approx(0.6)


def test_cli_missing_track_returns_error(dockq_bundle):
    from foldbench.cli import main

    assert main(["pxm", str(dockq_bundle.root), "--track", "lddt"]) == 2
