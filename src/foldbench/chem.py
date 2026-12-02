"""Chemical identity checks between the evaluated compound and the official TSV.

Optional at runtime (requires ``rdkit``); the rest of foldbench works without
it.  Classification is deliberately the M0 rule: compare canonical SMILES with
stereochemistry first; if no candidate matches, drop stereochemistry and
compare molecular graphs again; isotopes stay.  A compound is ``match`` if any
affinity-task candidate row matches exactly.
"""

from __future__ import annotations

from typing import Sequence

try:  # pragma: no cover - exercised implicitly by optional tests
    from rdkit import Chem
except ImportError as exc:  # pragma: no cover
    raise ImportError(
        "foldbench identity checks require the optional 'chem' extra: "
        "pip install 'foldbench[chem]'"
    ) from exc

MATCH = "match"
STEREO = "stereochemistry"
DIFFERENT = "different_molecular_graph"


def identity_keys(smiles: str) -> tuple[str, str]:
    """Canonical SMILES with stereo, and the same after removing stereo."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"unparseable structure: {smiles!r}")
    exact = Chem.MolToSmiles(mol)
    Chem.RemoveStereochemistry(mol)
    return exact, Chem.MolToSmiles(mol)


def classify(structure: str, candidates: Sequence[str]) -> str:
    """Classify one structure against affinity-task candidate SMILES."""
    keys = [identity_keys(c) for c in candidates]
    exact, graph = identity_keys(structure)
    if any(exact == e for e, _ in keys):
        return MATCH
    if any(graph == g for _, g in keys):
        return STEREO
    return DIFFERENT
