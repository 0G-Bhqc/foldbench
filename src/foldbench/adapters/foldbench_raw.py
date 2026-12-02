"""FoldBench raw-data adapter: rescore the external FoldBench evaluation CSVs.

Consumes the ``raw/<model>/*.csv`` per-prediction files from the external
`FoldBench <https://github.com/BEAM-Labs/FoldBench>`_ benchmark package (the
Protenix release ships them as ``foldbench.tar.gz``; unrelated to this project
despite the shared name).  foldbench pins every file by SHA-256 and verifies
before parsing.

Unlike the PXMeter track there are **no published summary numbers in the
package** to reconcile against — ``results/intersection_*/`` tables carry
per-prediction values for the interfaces both Protenix versions predicted, not
aggregates.  The upstream leaderboard lives in the FoldBench README and comes
from the maintainers' own pipeline (`task_score_summary.py`), whose numbers
foldbench does *not* reproduce bit-for-bit; see the attribution note below.

Convention (mirrors upstream ``task_score_summary.py`` with ``--metric_type
rank``, made explicit):

- Group rows by interface ``(pdb_id, chain_id_1, chain_id_2)`` (monomers: by
  ``pdb_id``).  Rows whose scored metric is blank are dropped *before* the
  best-row selection, matching upstream's ``dropna``.
- Best row per interface = highest ``ranking_score`` (the ``rank`` ranker).
  ``best`` rankers (metric-max / metric-min) are reported side by side because
  the choice moves the headline number.
- Interface success rate: protein-protein / antibody-antigen / protein-DNA /
  protein-RNA use DockQ >= 0.23 (DNA/RNA from the ``*_dockqv2.csv`` files; the
  ``*_ost.csv`` DockQ columns for those two families are empty in the v1
  package); protein-ligand uses RMSD < 2.0 AND LDDT-PLI > 0.8; monomers report
  mean LDDT (no pass/fail).
- Averages are unweighted means over interfaces.

Attribution note (2026-12-02): recomputing this convention over the frozen
package yields SRs a few points above the upstream README leaderboard (e.g.
Protenix-v1 protein-protein 75.54% vs 68.18% in the README).  The gap is not a
numerical error on either side: the upstream pipeline (a) drops interfaces
whose predictions failed or crashed from the denominator (their issue #23)
while this adapter counts them as failures, and (b) the README's
"released after 2023-01" cohort cannot be reconstructed from the package alone
(the CSVs carry no release dates).  foldbench therefore reports its own
explicit-convention numbers and the *delta* to the README, not a claim of
reproduction.
"""

from __future__ import annotations

import csv
import statistics
from collections import defaultdict
from dataclasses import dataclass
from typing import Callable, Mapping, Sequence

from ..common import AdapterError
from ..data import FrozenBundle

DOCKQ_THRESHOLD = 0.23
GOOD_RMSD = 2.0
LDDT_PLI_THRESHOLD = 0.8

RAW_DIR_DEFAULT = "raw"

# family -> (csv suffix, metric column, grouping columns, success predicate)
INTERFACE_FAMILIES: Mapping[str, dict] = {
    "interface_protein_protein": {
        "suffix": "ost", "metric": "dockq_score",
        "success": lambda v: v >= DOCKQ_THRESHOLD,
    },
    "interface_antibody_antigen": {
        "suffix": "ost", "metric": "dockq_score",
        "success": lambda v: v >= DOCKQ_THRESHOLD,
    },
    "interface_protein_dna": {
        "suffix": "dockqv2", "metric": "dockq_score",
        "success": lambda v: v >= DOCKQ_THRESHOLD,
    },
    "interface_protein_rna": {
        "suffix": "dockqv2", "metric": "dockq_score",
        "success": lambda v: v >= DOCKQ_THRESHOLD,
    },
    "interface_protein_ligand": {
        "suffix": "ost", "metric": "rmsd",
        "success": lambda v: None,  # combined rmsd + lddt-pli, handled specially
    },
}
MONOMER_FAMILIES: Mapping[str, dict] = {
    "monomer_protein": {"suffix": "ost", "metric": "lddt"},
    "monomer_dna": {"suffix": "ost", "metric": "lddt"},
    "monomer_rna": {"suffix": "ost", "metric": "lddt"},
}

def spec_for(family: str) -> dict:
    spec = INTERFACE_FAMILIES.get(family) or MONOMER_FAMILIES.get(family)
    if spec is None:
        raise AdapterError(f"unknown family {family!r}")
    return spec

# Column names for the two interface partners differ between families.
def _partner_columns(row: Mapping[str, str]) -> tuple[str, str]:
    if "interface_chain_id_1" in row:
        return row["interface_chain_id_1"], row["interface_chain_id_2"]
    return row["native_chain_id_1"], row["native_chain_id_2"]


@dataclass(frozen=True)
class RawSummary:
    """Interface-level summary for one (model, family, ranker)."""

    interfaces: int
    scored: int  # interfaces with at least one non-blank metric row
    success_rate: float | None  # percent; None for monomers
    mean_metric: float | None
    missing: int  # interfaces with no non-blank metric row (upstream drops these)


def family_file(family: str, model_dir: str, suffix: str) -> str:
    return f"{model_dir}/{family}_{suffix}.csv"


def load_family_rows(
    bundle: FrozenBundle,
    family: str,
    model_dir: str,
    raw_dir: str = RAW_DIR_DEFAULT,
) -> Sequence[Mapping[str, str]]:
    spec = spec_for(family)
    name = f"{raw_dir}/{family_file(family, model_dir, spec['suffix'])}"
    if name not in bundle.files:
        raise AdapterError(f"missing raw file {name!r} in bundle")
    return bundle.csv_rows(name)


def _best_by(
    rows: Sequence[Mapping[str, str]],
    key: Callable[[Mapping[str, str]], tuple],
    metric: str,
    ranker: str,
) -> list[Mapping[str, str]]:
    groups: defaultdict[tuple, list[Mapping[str, str]]] = defaultdict(list)
    for row in rows:
        groups[key(row)].append(row)
    out = []
    for group_rows in groups.values():
        scored = [r for r in group_rows if r.get(metric, "") != ""]
        if not scored:
            out.append(None)  # interface with no scored prediction
            continue
        if ranker == "rank":
            out.append(max(scored, key=lambda r: float(r["ranking_score"])))
        elif ranker == "best_max":
            out.append(max(scored, key=lambda r: float(r[metric])))
        elif ranker == "best_min":
            out.append(min(scored, key=lambda r: float(r[metric])))
        else:  # pragma: no cover - argparse restricts choices
            raise AdapterError(f"unknown ranker {ranker!r}")
    return out


def summarize_family(
    bundle: FrozenBundle,
    family: str,
    model_dir: str,
    ranker: str = "rank",
    count_missing_as_failure: bool = True,
    raw_dir: str = RAW_DIR_DEFAULT,
) -> RawSummary:
    """Rescore one family under the explicit convention.

    ``count_missing_as_failure=True`` counts interfaces with no scored
    prediction as failures (denominator keeps them); upstream drops them
    instead, which is the main documented divergence (their issue #23).
    """
    rows = load_family_rows(bundle, family, model_dir, raw_dir)
    key = (
        (lambda r: (r["pdb_id"],) + _partner_columns(r))
        if family in INTERFACE_FAMILIES
        else (lambda r: (r["pdb_id"],))
    )
    spec = spec_for(family)
    metric = spec["metric"]
    best = _best_by(rows, key, metric, ranker)
    scored = [r for r in best if r is not None]
    missing = len(best) - len(scored)
    if family == "interface_protein_ligand":
        ok = sum(
            1 for r in scored
            if float(r["rmsd"]) < GOOD_RMSD
            and r.get("lddt-pli", "") != ""
            and float(r["lddt-pli"]) > LDDT_PLI_THRESHOLD
        )
        mean_metric = statistics.mean(float(r["rmsd"]) for r in scored)
    elif family in INTERFACE_FAMILIES:
        ok = sum(1 for r in scored if float(r[metric]) >= DOCKQ_THRESHOLD)
        mean_metric = statistics.mean(float(r[metric]) for r in scored)
    else:  # monomer: mean LDDT, no pass/fail
        ok = None
        success_rate = None
        mean_metric = statistics.mean(float(r[metric]) for r in scored)
    if ok is not None:
        failures = len(scored) - ok + (missing if count_missing_as_failure else 0)
        success_rate = 100.0 * ok / (ok + failures) if (ok + failures) else None
    return RawSummary(
        interfaces=len(best),
        scored=len(scored),
        success_rate=success_rate,
        mean_metric=mean_metric,
        missing=missing,
    )


def summarize_model(
    bundle: FrozenBundle,
    model_dir: str,
    ranker: str = "rank",
    raw_dir: str = RAW_DIR_DEFAULT,
) -> dict:
    """Rescore every family present for one model directory."""
    model_files = {
        name for name in bundle.files
        if name.startswith(f"{raw_dir}/{model_dir}/")
    }
    if not model_files:
        raise AdapterError(
            f"no FoldBench raw families found under {raw_dir}/{model_dir}/"
        )
    present = [name for name in INTERFACE_FAMILIES
               if any(f.split("/")[-1].startswith(f"{name}_") for f in model_files)]
    present += [name for name in MONOMER_FAMILIES
                if any(f.split("/")[-1].startswith(f"{name}_") for f in model_files)]
    out: dict = {"families": {}}
    for family in sorted(present):
        summary = summarize_family(bundle, family, model_dir, ranker, raw_dir=raw_dir)
        out["families"][family] = {
            "interfaces": summary.interfaces,
            "scored": summary.scored,
            "missing": summary.missing,
            "success_rate": summary.success_rate,
            "mean_metric": summary.mean_metric,
            "metric": spec_for(family)["metric"],
        }
    return out
