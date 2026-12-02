"""Synthetic-bundle tests for the runs-n-poses per-pose adapter."""

from __future__ import annotations

import pytest

from foldbench.adapters import runs_n_poses as rnp
from foldbench.data import FrozenBundle, write_manifest

HEADER = (
    ",target,method,seed,sample,ranking_score,prot_lig_chain_iptm_average_lddt_pli,"
    "prot_lig_chain_iptm_min_lddt_pli,prot_lig_chain_iptm_max_lddt_pli,"
    "lig_prot_chain_iptm_average_lddt_pli,lig_prot_chain_iptm_min_lddt_pli,"
    "lig_prot_chain_iptm_max_lddt_pli,lddt_pli,model_ligand_chain_lddt_pli,"
    "model_ligand_chain_ccd_code,model_ligand_smiles,ligand_ccd_code,"
    "prot_lig_chain_iptm_average_rmsd,prot_lig_chain_iptm_min_rmsd,"
    "prot_lig_chain_iptm_max_rmsd,lig_prot_chain_iptm_average_rmsd,"
    "lig_prot_chain_iptm_min_rmsd,lig_prot_chain_iptm_max_rmsd,rmsd,lddt_lp,"
    "bb_rmsd,model_ligand_chain_rmsd,ligand_instance_chain,ligand_is_proper\n"
)


def pose_row(idx, target, seed, sample, rank, rmsd, lig="1.H"):
    return (
        f"{idx},{target},protenix,{seed},{sample},{rank},0.9,0.9,0.9,0.9,0.9,0.9,"
        f"0.95,0.95,B,CCO,B,0.9,0.9,0.9,0.9,0.9,0.9,{rmsd},0.95,0.3,0.8,{lig},True"
    )


# pose P1 (t1, 1.H): three rows; rank-best is rmsd 1.5 (rank 0.9),
# oracle min is 0.9, first is 3.0.
# pose P2 (t2, 2.X): single row rmsd 4.0 -> fails under every rule.
# pose P3 (t3, 3.Y): all rmsd blank -> missing, never scored.
SYNTHETIC = "\n".join([
    HEADER,
    pose_row(0, "t1", 101, 0, 0.5, 3.0),
    pose_row(1, "t1", 101, 1, 0.8, 1.5),
    pose_row(2, "t1", 102, 0, 0.7, 0.9),
    pose_row(3, "t2", 101, 0, 0.9, 4.0),
    pose_row(4, "t3", 101, 0, 0.9, ""),
]) + "\n"


@pytest.fixture
def bundle(tmp_path):
    path = tmp_path / "Protenix-v1.csv"
    path.write_text(SYNTHETIC, encoding="utf-8")
    write_manifest(tmp_path, ["Protenix-v1.csv"])
    return FrozenBundle.open(tmp_path)


def test_rank_selection(bundle):
    s = rnp.summarize(bundle, "Protenix-v1.csv", "rank")
    assert s.poses == 3
    assert s.scored == 2
    assert s.missing == 1
    assert s.success_rate == pytest.approx(50.0)  # P1 1.5<2 passes, P2 fails


def test_oracle_selection(bundle):
    s = rnp.summarize(bundle, "Protenix-v1.csv", "min_rmsd")
    assert s.success_rate == pytest.approx(50.0)  # P1 -> 0.9 passes
    assert s.mean_rmsd == pytest.approx((0.9 + 4.0) / 2)


def test_first_selection(bundle):
    s = rnp.summarize(bundle, "Protenix-v1.csv", "first")
    assert s.success_rate == pytest.approx(0.0)  # P1 -> first row 3.0 fails


def test_spread_reports_all_rules(bundle):
    out = rnp.summarize_selection_spread(bundle, "Protenix-v1.csv")
    assert set(out["rules"]) == {"rank", "min_rmsd", "first"}
    # rank 50%, oracle 50%, first 0% -> gap 0 here
    assert out["rank_to_oracle_gap"] == pytest.approx(0.0)


def test_missing_csv_raises(tmp_path):
    write_manifest(tmp_path, [])
    empty = FrozenBundle.open(tmp_path)
    with pytest.raises(ValueError, match="missing runs-n-poses CSV"):
        rnp.summarize(empty, "Protenix-v1.csv")


# ---------- hardening: NaN rows, blank ranking_score, tie determinism ----------

def _make_bundle(tmp_path, text):
    path = tmp_path / "Protenix-v1.csv"
    path.write_text(text, encoding="utf-8")
    write_manifest(tmp_path, ["Protenix-v1.csv"])
    return FrozenBundle.open(tmp_path)


def test_nan_rmsd_rows_excluded(tmp_path):
    text = "\n".join([
        HEADER,
        pose_row(0, "t1", 101, 0, 0.9, "nan"),
        pose_row(1, "t1", 101, 1, 0.8, 1.0),
        pose_row(2, "t2", 101, 0, 0.9, 4.0),
    ]) + "\n"
    b = _make_bundle(tmp_path, text)
    s = rnp.summarize(b, "Protenix-v1.csv", "rank")
    # pose t1 still scored via the 1.0 row; nan row excluded
    assert s.scored == 2
    assert s.success_rate == pytest.approx(50.0)


def test_blank_ranking_score_raises(tmp_path):
    text = "\n".join([
        HEADER,
        pose_row(0, "t1", 101, 0, "", 1.0),
    ]) + "\n"
    b = _make_bundle(tmp_path, text)
    with pytest.raises(ValueError, match="blank ranking_score"):
        rnp.summarize(b, "Protenix-v1.csv", "rank")


def test_rank_tie_earliest_row_wins(tmp_path):
    text = "\n".join([
        HEADER,
        pose_row(0, "t1", 101, 0, 0.9, 3.0),
        pose_row(1, "t1", 102, 0, 0.9, 1.0),
    ]) + "\n"
    b = _make_bundle(tmp_path, text)
    s = rnp.summarize(b, "Protenix-v1.csv", "rank")
    assert s.success_rate == pytest.approx(0.0)  # first row (3.0) wins the tie
    assert s.mean_rmsd == pytest.approx(3.0)
