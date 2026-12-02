"""Optional frozen-package regression tests for the M3 raw adapters.

Skipped unless the environment points at an extracted package:

    FOLDBENCH_RAW_BUNDLE=<dir containing raw/ and manifest.json>
    FOLDBENCH_RNP_BUNDLE=<dir containing Protenix-v1.csv etc. and manifest.json>

The packages are pinned in artifacts/foldbench/m3-raw-layer-20261202/
(foldbench-benchmark.tar.gz SHA-256 5a4ba54f…, runs-n-poses.tar.gz
bc635679…); extract them and build manifests per docs/datasets.md.  The
pinned expectations below were verified on 2026-12-02 with the v0.3.1
adapters; they fail loudly if a refactor changes any published number.
"""

from __future__ import annotations

import os

import pytest

from foldbench.adapters import foldbench_raw as fbr
from foldbench.adapters import runs_n_poses as rnp
from foldbench.data import FrozenBundle

RAW_ROOT = os.environ.get("FOLDBENCH_RAW_BUNDLE", "")
RNP_ROOT = os.environ.get("FOLDBENCH_RNP_BUNDLE", "")

needs_raw = pytest.mark.skipif(
    not RAW_ROOT, reason="FOLDBENCH_RAW_BUNDLE not set (see docs/datasets.md)"
)
needs_rnp = pytest.mark.skipif(
    not RNP_ROOT, reason="FOLDBENCH_RNP_BUNDLE not set (see docs/datasets.md)"
)


# --- foldbench-benchmark raw package ---------------------------------------
# Drop-missing convention (upstream dropna semantics), rank ranker.

FBR_EXPECTATIONS = {
    # family: (success_rate, interfaces, scored, missing)
    "interface_protein_protein": (75.54, 279, 278, 1),
    "interface_antibody_antigen": (53.29, 172, 167, 5),
    "interface_protein_ligand": (63.93, 558, 549, 9),
}


@needs_raw
@pytest.mark.parametrize("family", sorted(FBR_EXPECTATIONS))
def test_fbr_drop_missing_v1(family):
    bundle = FrozenBundle.open(RAW_ROOT)
    s = fbr.summarize_family(
        bundle, family, "Protenix-v1", count_missing_as_failure=False
    )
    rate, interfaces, scored, missing = FBR_EXPECTATIONS[family]
    assert s.success_rate == pytest.approx(rate, abs=1e-2)
    assert s.interfaces == interfaces
    assert s.scored == scored
    assert s.missing == missing


@needs_raw
@pytest.mark.parametrize("family", sorted(FBR_EXPECTATIONS))
def test_fbr_count_missing_v1(family):
    bundle = FrozenBundle.open(RAW_ROOT)
    s = fbr.summarize_family(bundle, family, "Protenix-v1")
    rate = {"interface_protein_protein": 75.27,
            "interface_antibody_antigen": 51.74,
            "interface_protein_ligand": 62.90}[family]
    assert s.success_rate == pytest.approx(rate, abs=1e-2)


@needs_raw
def test_fbr_monomer_lddt_v1():
    bundle = FrozenBundle.open(RAW_ROOT)
    s = fbr.summarize_family(bundle, "monomer_protein", "Protenix-v1")
    assert s.success_rate is None
    assert s.mean_metric == pytest.approx(0.8881, abs=1e-4)
    assert s.interfaces == 334


@needs_raw
def test_fbr_row_counts_v1():
    bundle = FrozenBundle.open(RAW_ROOT)
    # inventory pinned from the frozen package (2026-12-02)
    expected = {
        "interface_protein_protein_ost.csv": 27900,
        "interface_antibody_antigen_ost.csv": 17200,
        "interface_protein_ligand_ost.csv": 55800,
        "interface_protein_dna_dockqv2.csv": 31900,
        "interface_protein_rna_dockqv2.csv": 7000,
        "monomer_protein_ost.csv": 33400,
        "monomer_dna_ost.csv": 1400,
        "monomer_rna_ost.csv": 1500,
    }
    for name, rows in expected.items():
        path = f"raw/Protenix-v1/{name}"
        assert path in bundle.files
        assert len(bundle.csv_rows(path)) == rows


# --- runs-n-poses package ---------------------------------------------------

RNP_EXPECTATIONS = {
    "Protenix-v1.csv": {"rank": 67.75, "min_rmsd": 77.77, "first": 66.63,
                        "scored": 3851, "gap": 10.02},
    "Protenix-v0_5_0.csv": {"rank": 64.78, "min_rmsd": 75.30, "first": 64.29,
                            "scored": 3850, "gap": 10.52},
}


@needs_rnp
@pytest.mark.parametrize("csv_name", sorted(RNP_EXPECTATIONS))
def test_rnp_selection_spread(csv_name):
    bundle = FrozenBundle.open(RNP_ROOT)
    out = rnp.summarize_selection_spread(bundle, csv_name)
    want = RNP_EXPECTATIONS[csv_name]
    for rule in ("rank", "min_rmsd", "first"):
        assert out["rules"][rule]["success_rate"] == pytest.approx(
            want[rule], abs=1e-2
        ), f"{csv_name}/{rule}"
    assert out["rules"]["rank"]["scored"] == want["scored"]
    assert out["rank_to_oracle_gap"] == pytest.approx(want["gap"], abs=1e-2)
