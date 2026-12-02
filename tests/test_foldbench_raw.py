"""Synthetic-bundle tests for the external FoldBench raw adapter."""

from __future__ import annotations

import json

import pytest

from foldbench.adapters import foldbench_raw as fbr
from foldbench.data import FrozenBundle, write_manifest

OST_HEADER = (
    "pdb_id,interface_chain_id_1,interface_chain_id_2,interface_chain_type_1,"
    "interface_chain_type_2,seed,sample,ranking_score,dockq_score,irmsd,"
    "lrmsd,len_dockq,lddt,tm_score,gdt_ts,rmsd\n"
)
LIG_HEADER = (
    "pdb_id,native_chain_id_1,native_chain_id_2,native_chain_type_1,"
    "native_chain_type_2,ligand_id,seed,sample,ranking_score,rmsd,lddt-lp,lddt-pli\n"
)


def ost_row(pdb, c1, c2, seed, sample, rank, dockq):
    return (
        f"{pdb},{c1},{c2},protein,protein,{seed},{sample},{rank},{dockq},"
        f"0.5,0.6,10,0.7,0.8,0.9,1.0"
    )


def lig_row(pdb, c1, c2, seed, sample, rank, rmsd, lddt_pli):
    return f"{pdb},{c1},{c2},protein,ligand,(LIG),{seed},{sample},{rank},{rmsd},0.9,{lddt_pli}"


# protein-protein: interface I1 (7abc-assembly1, A, B) has rows:
#   seed 101 sample 0: rank 0.9, dockq 0.10 -> rank-best, fails
#   seed 102 sample 1: rank 0.8, dockq 0.40 -> would pass under best_max
# interface I2 (7def-assembly1, A, C): single row dockq 0.10 -> fails
# PP rank-best SR = 0/2 = 0%.
SYNTH_PP = "\n".join([
    OST_HEADER,
    ost_row("7abc-assembly1", "A", "B", 101, 0, 0.9, 0.10),
    ost_row("7abc-assembly1", "A", "B", 102, 1, 0.8, 0.40),
    ost_row("7def-assembly1", "A", "C", 101, 0, 0.7, 0.10),
])

# ligand: interface (7ghi-assembly1, A, L) rows:
#   rank 0.9: rmsd 1.0, lddt-pli 0.85 -> passes (rmsd<2 & lddt-pli>0.8)
#   rank 0.7: rmsd 0.5, lddt-pli 0.60 -> rank-best wins, lddt-pli too low
# plus one interface with all-blank metrics (9zzz) counted as failure.
SYNTH_LIG = "\n".join([
    LIG_HEADER,
    lig_row("7ghi-assembly1", "A", "L", 101, 0, 0.9, 1.0, 0.85),
    lig_row("7ghi-assembly1", "A", "L", 101, 1, 0.7, 0.5, 0.60),
    lig_row("9zzz-assembly1", "A", "L", 101, 0, 0.9, "", ""),
])


@pytest.fixture
def bundle(tmp_path):
    files = {
        "raw/Protenix-v1/interface_protein_protein_ost.csv": SYNTH_PP + "\n",
        "raw/Protenix-v1/interface_protein_ligand_ost.csv": SYNTH_LIG + "\n",
    }
    for name, text in files.items():
        path = tmp_path / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")
    write_manifest(tmp_path, sorted(files))
    return FrozenBundle.open(tmp_path)


def test_rank_best_is_highest_ranking_score(bundle):
    s = fbr.summarize_family(
        bundle, "interface_protein_protein", "Protenix-v1",
        count_missing_as_failure=False,
    )
    # rank-best picks dockq 0.10 over 0.40 despite the worse outcome
    assert s.interfaces == 2
    assert s.scored == 2
    assert s.success_rate == pytest.approx(0.0)
    assert s.mean_metric == pytest.approx(0.10)


def test_best_max_ranker(bundle):
    s = fbr.summarize_family(
        bundle, "interface_protein_protein", "Protenix-v1",
        ranker="best_max", count_missing_as_failure=False,
    )
    assert s.success_rate == pytest.approx(50.0)
    assert s.mean_metric == pytest.approx(0.25)  # (0.40 + 0.10) / 2


def test_missing_counts_as_failure_by_default(bundle):
    s = fbr.summarize_family(bundle, "interface_protein_ligand", "Protenix-v1")
    # 1 passing interface (rank-best 1.0/0.85), plus the all-blank one as failure
    assert s.interfaces == 2
    assert s.scored == 1
    assert s.missing == 1
    assert s.success_rate == pytest.approx(50.0)


def test_missing_dropped_matches_upstream_denominator(bundle):
    s = fbr.summarize_family(
        bundle, "interface_protein_ligand", "Protenix-v1",
        count_missing_as_failure=False,
    )
    assert s.success_rate == pytest.approx(100.0)


def test_ligand_combined_criterion(bundle):
    # the 0.5 rmsd row has lddt-pli 0.60 -> fails the combined criterion even
    # though rmsd alone would pass; rank-best must win over best-rmsd
    s = fbr.summarize_family(
        bundle, "interface_protein_ligand", "Protenix-v1",
        ranker="best_min", count_missing_as_failure=False,
    )
    # best_min picks rmsd 0.5 -> lddt-pli 0.60 -> still fails
    assert s.success_rate == pytest.approx(0.0)


def test_summarize_model_inventory(bundle):
    out = fbr.summarize_model(bundle, "Protenix-v1")
    assert set(out["families"]) == {
        "interface_protein_protein", "interface_protein_ligand",
    }


def test_unknown_model_dir_raises(bundle):
    with pytest.raises(ValueError, match="no FoldBench raw families"):
        fbr.summarize_model(bundle, "Absent-v9")


def test_missing_file_raises(tmp_path):
    write_manifest(tmp_path, [])
    empty = FrozenBundle.open(tmp_path)
    with pytest.raises(ValueError, match="no FoldBench raw families"):
        fbr.summarize_model(empty, "Protenix-v1")


# ---------- hardening: NaN/inf junk, blank ranking_score, tie determinism,
# exact file matching ----------

def _make_bundle(tmp_path, files):
    for name, text in files.items():
        path = tmp_path / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")
    write_manifest(tmp_path, sorted(files))
    return FrozenBundle.open(tmp_path)


def test_nan_rows_are_treated_as_blank(tmp_path):
    csv_text = "\n".join([
        OST_HEADER,
        ost_row("7abc-assembly1", "A", "B", 101, 0, 0.9, 0.10),
        ost_row("7abc-assembly1", "A", "B", 102, 1, 0.8, "nan"),  # junk metric
        ost_row("7def-assembly1", "A", "C", 101, 0, 0.7, 0.40),
    ]) + "\n"
    b = _make_bundle(tmp_path, {
        "raw/Protenix-v1/interface_protein_protein_ost.csv": csv_text,
    })
    s = fbr.summarize_family(b, "interface_protein_protein", "Protenix-v1",
                             count_missing_as_failure=False)
    # the nan row is excluded; interface 1 still scored via the 0.10 row
    assert s.scored == 2
    assert s.success_rate == pytest.approx(50.0)


def test_blank_ranking_score_raises(tmp_path):
    csv_text = "\n".join([
        OST_HEADER,
        ost_row("7abc-assembly1", "A", "B", 101, 0, "", 0.40),
    ]) + "\n"
    b = _make_bundle(tmp_path, {
        "raw/Protenix-v1/interface_protein_protein_ost.csv": csv_text,
    })
    with pytest.raises(ValueError, match="blank ranking_score"):
        fbr.summarize_family(b, "interface_protein_protein", "Protenix-v1")


def test_tie_broken_by_file_order_deterministically(tmp_path):
    # two rows with identical ranking_score and different metrics: the
    # earliest row must win under 'rank', regardless of dict ordering
    csv_text = "\n".join([
        OST_HEADER,
        ost_row("7abc-assembly1", "A", "B", 101, 0, 0.9, 0.10),
        ost_row("7abc-assembly1", "A", "B", 102, 1, 0.9, 0.40),
    ]) + "\n"
    b = _make_bundle(tmp_path, {
        "raw/Protenix-v1/interface_protein_protein_ost.csv": csv_text,
    })
    s = fbr.summarize_family(b, "interface_protein_protein", "Protenix-v1",
                             count_missing_as_failure=False)
    assert s.mean_metric == pytest.approx(0.10)


def test_exact_file_matching_no_prefix_confusion(tmp_path):
    # interface_protein_dna_ost.csv present but the family reads dockqv2 —
    # a stray *_ost.csv must not register the DNA family
    csv_text = "\n".join([
        OST_HEADER,
        ost_row("7abc-assembly1", "A", "B", 101, 0, 0.9, 0.10),
    ]) + "\n"
    b = _make_bundle(tmp_path, {
        "raw/Protenix-v1/interface_protein_dna_ost.csv": csv_text,
    })
    out = fbr.summarize_model(b, "Protenix-v1")
    # the DNA family needs interface_protein_dna_dockqv2.csv: absent -> skipped
    assert "interface_protein_dna" not in out["families"]
    assert out["families"] == {}


def test_successes_fastpath_matches_full_path(bundle):
    # regression: successes must never include missing units (they are
    # denominator failures under count_missing_as_failure, not successes)
    for keep in (True, False):
        s = fbr.summarize_family(
            bundle, "interface_protein_ligand", "Protenix-v1",
            count_missing_as_failure=keep,
        )
        succ = fbr.summarize_family(
            bundle, "interface_protein_ligand", "Protenix-v1",
            count_missing_as_failure=keep, successes=True,
        )
        denom = fbr.summarize_family(
            bundle, "interface_protein_ligand", "Protenix-v1",
            count_missing_as_failure=keep, denominator=True,
        )
        assert succ + (denom - succ) == denom  # trivially true, but pins types
        expected_rate = 100.0 * succ / denom if denom else None
        assert s.success_rate == pytest.approx(expected_rate)
    # concrete numbers: 1 passing scored interface, 1 missing, drop-missing denom
    assert fbr.summarize_family(
        bundle, "interface_protein_ligand", "Protenix-v1", successes=True,
    ) == 1
    assert fbr.summarize_family(
        bundle, "interface_protein_ligand", "Protenix-v1", denominator=True,
    ) == 2
