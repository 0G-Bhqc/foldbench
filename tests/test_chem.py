"""Chemical identity classification on small hand-built structures."""

from __future__ import annotations

import pytest

from foldbench.chem import classify, identity_keys

pytest.importorskip("rdkit")


def test_identical_structure_matches():
    smi = "CCO"
    assert classify(smi, [smi, "CCC"]) == "match"


def test_any_candidate_matching_counts():
    assert classify("CCO", ["CCC", "CCO"]) == "match"


def test_stereo_only_difference():
    # A carbon center is only stereogenic with four distinct substituents.
    flat = "CC(O)(F)Cl"
    chiral = "C[C@](O)(F)Cl"
    assert classify(flat, [chiral]) == "stereochemistry"
    assert classify(chiral, [flat]) == "stereochemistry"


def test_different_graph():
    assert classify("CCO", ["CCC"]) == "different_molecular_graph"
    assert classify("c1ccccc1", ["C1CCCCC1"]) == "different_molecular_graph"


def test_enantiomers_are_stereo_only():
    assert classify("C[C@](O)(F)Cl", ["C[C@@](O)(F)Cl"]) == "stereochemistry"


def test_identity_keys_return_pair():
    exact, flat = identity_keys("C[C@](O)(F)Cl")
    assert exact != flat
    assert "@" not in flat


def test_unparseable_raises():
    with pytest.raises(ValueError, match="unparseable"):
        classify("not-a-molecule", ["CCO"])
