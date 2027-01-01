"""Adapters for each supported model.  Import lazily; adapters are optional."""

from __future__ import annotations

from typing import Callable, Sequence

from ..common import Record
from ..data import FrozenBundle

try:  # adapters shipped since v0.1
    from . import boltz_community636 as boltz
    from . import pxm_structure as pxm
except ImportError:  # pragma: no cover - rdkit-free environments
    boltz = None  # type: ignore[assignment]
    pxm = None  # type: ignore[assignment]

REGISTRY: dict[str, Callable[[FrozenBundle], Sequence[Record]]] = {}

if boltz is not None:
    REGISTRY["boltz-community636"] = boltz.load_records

# The PXMeter structure track works on its own row/summary types, not on
# affinity Records; reach it directly via pxm_structure.
if pxm is not None:
    REGISTRY["pxm-structure"] = pxm.load_rows  # type: ignore[assignment]


def get(name: str) -> Callable[[FrozenBundle], Sequence[Record]]:
    try:
        return REGISTRY[name]
    except KeyError:
        known = ", ".join(sorted(REGISTRY)) or "none"
        raise KeyError(f"unknown adapter {name!r}; available: {known}") from None


def reference_mix(name: str) -> dict[str, int] | None:
    """Optional fixed target-weight mix for an adapter's sensitivity report."""
    if boltz is not None and name == "boltz-community636":
        return dict(boltz.REFERENCE_MIX)
    return None


def models(bundle: FrozenBundle, details: str = "RMSD_details.csv") -> list[str]:
    """Models present in a PXMeter structure bundle (sorted)."""
    return sorted({row["name"] for row in bundle.csv_rows(details)})
