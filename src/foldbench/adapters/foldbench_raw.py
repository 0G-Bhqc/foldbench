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
  mean LDDT (no pass/fail) with ``success_rate=None`` — for monomers the
  relevant denominator question is *coverage* (``scored``/``interfaces``),
  not a missing-as-failure rate, so ``count_missing_as_failure`` does not
  apply to them.
- Averages are unweighted means over interfaces.

Attribution note (2026-12-02, corrected same day): under the drop-missing
convention the frozen package yields Protenix-v1 PP 75.54% / Ab-Ag 53.29% /
Lig 63.93% vs the upstream README's 68.18 / 34.13 / 50.70 — deltas of
+7.1 / +17.6 / +12.2 pp that remain **unattributed**. The
failed/missing-prediction denominator (their issue #23) moves the upstream
number up, the wrong direction to explain this gap, and pdb-level
aggregation, ranker choice and threshold variants were all tested and ruled
out; the README's "released after 2023-01" cohort is not reconstructable
from the package (no release dates in the CSVs).  foldbench therefore
reports its own explicit-convention numbers and the *delta*, and names what
stays unexplained — not a claim of reproduction.
"""

from __future__ import annotations

import csv
import json
import statistics
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Mapping, Sequence

from .. import __version__

from ..common import AdapterError, parse_finite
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


_parse_float = parse_finite  # shared numeric parsing (common.parse_finite)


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
        scored = [
            r for r in group_rows
            if r.get(metric, "") != "" and r.get(metric, "").strip().lower() not in ("nan", "inf", "-inf")
        ]
        if not scored:
            out.append(None)  # interface with no scored prediction
            continue
        if ranker == "rank":
            if any(r.get("ranking_score", "").strip() == "" for r in scored):
                raise AdapterError(
                    "blank ranking_score in a scored row; cannot pick a best row"
                )
            # sort by (value, tiebreak key) so ties resolve deterministically
            # by row order in the frozen file, independent of dict ordering
            out.append(max(
                enumerate(scored),
                key=lambda pair: (float(pair[1]["ranking_score"]), -pair[0]),
            )[1])
        elif ranker == "best_max":
            out.append(max(
                enumerate(scored),
                key=lambda pair: (float(pair[1][metric]), -pair[0]),
            )[1])
        elif ranker == "best_min":
            out.append(min(
                enumerate(scored),
                key=lambda pair: (float(pair[1][metric]), pair[0]),
            )[1])
        else:  # pragma: no cover - argparse restricts choices
            raise AdapterError(f"unknown ranker {ranker!r}")
    return out


def family_keys(
    bundle: FrozenBundle,
    family: str,
    model_dir: str,
    raw_dir: str = RAW_DIR_DEFAULT,
) -> set[tuple]:
    """Unit keys (interfaces or monomer PDBs) present in a family file."""
    rows = load_family_rows(bundle, family, model_dir, raw_dir)
    key = (
        (lambda r: (r["pdb_id"],) + _partner_columns(r))
        if family in INTERFACE_FAMILIES
        else (lambda r: (r["pdb_id"],))
    )
    return {key(r) for r in rows}


def summarize_family(
    bundle: FrozenBundle,
    family: str,
    model_dir: str,
    ranker: str = "rank",
    count_missing_as_failure: bool = True,
    raw_dir: str = RAW_DIR_DEFAULT,
    only_keys: set[tuple] | None = None,
    successes: bool = False,
    denominator: bool = False,
) -> RawSummary | int:
    """Rescore one family, or return just successes/denominator counts.

    ``only_keys`` restricts the analysis to the given unit keys (the
    cross-model common set for comparison reports).  With ``successes`` or
    ``denominator`` set, the raw integer is returned instead of RawSummary:
    successes counts passing units under the same missing-as-failure rule,
    denominator is the comparison denominator (scored units plus missing
    units when ``count_missing_as_failure``).
    """
    rows = load_family_rows(bundle, family, model_dir, raw_dir)
    key = (
        (lambda r: (r["pdb_id"],) + _partner_columns(r))
        if family in INTERFACE_FAMILIES
        else (lambda r: (r["pdb_id"],))
    )
    if only_keys is not None:
        rows = [r for r in rows if key(r) in only_keys]
    spec = spec_for(family)
    metric = spec["metric"]
    best = _best_by(rows, key, metric, ranker)
    scored = [r for r in best if r is not None]
    missing = len(best) - len(scored)
    if successes or denominator:
        if successes:
            # Missing units count toward the denominator as failures (when
            # count_missing_as_failure); they are never successes.
            if family == "interface_protein_ligand":
                return sum(
                    1 for r in scored
                    if _parse_float(r["rmsd"], "rmsd") < GOOD_RMSD
                    and r.get("lddt-pli", "") != ""
                    and _parse_float(r["lddt-pli"], "lddt-pli") > LDDT_PLI_THRESHOLD
                )
            if family in INTERFACE_FAMILIES:
                return sum(
                    1 for r in scored
                    if _parse_float(r[metric], metric) >= DOCKQ_THRESHOLD
                )
            raise AdapterError(
                f"successes not defined for monomer family {family!r}"
            )
        return len(scored) + (missing if count_missing_as_failure else 0)
    if family == "interface_protein_ligand":
        ok = sum(
            1 for r in scored
            if _parse_float(r["rmsd"], "rmsd") < GOOD_RMSD
            and r.get("lddt-pli", "") != ""
            and _parse_float(r["lddt-pli"], "lddt-pli") > LDDT_PLI_THRESHOLD
        )
        mean_metric = statistics.mean(_parse_float(r["rmsd"], "rmsd") for r in scored)
    elif family in INTERFACE_FAMILIES:
        ok = sum(1 for r in scored if _parse_float(r[metric], metric) >= DOCKQ_THRESHOLD)
        mean_metric = statistics.mean(_parse_float(r[metric], metric) for r in scored)
    else:  # monomer: mean LDDT, no pass/fail
        ok = None
        success_rate = None
        mean_metric = statistics.mean(_parse_float(r[metric], metric) for r in scored)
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
    # exact file names, not prefix matches: interface_protein_dna must not
    # also match interface_protein_dna_dockqv2, and every required file for
    # a family must be present (or the family is skipped entirely).
    def family_file_present(family: str) -> bool:
        spec = spec_for(family)
        wanted = f"{family}_{spec['suffix']}.csv"
        return any(f.split("/")[-1] == wanted for f in model_files)

    present = [name for name in INTERFACE_FAMILIES if family_file_present(name)]
    present += [name for name in MONOMER_FAMILIES if family_file_present(name)]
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


def run_foldbench_raw(
    bundle_dir: Path | str,
    *,
    manifest: str = "manifest.json",
    model_dir: str = "Protenix-v1",
    ranker: str = "rank",
    json_out: Path | None = None,
) -> int:
    """Rescore the external FoldBench raw per-prediction CSVs."""
    bundle = FrozenBundle.open(bundle_dir, manifest=manifest)
    payload: dict = {
        "foldbench_version": __version__,
        "adapter": "foldbench-raw",
        "model_dir": model_dir,
        "ranker": ranker,
        "bundle": dict(sorted(bundle.files.items())),
        "summary": summarize_model(bundle, model_dir, ranker),
    }
    text = json.dumps(payload, indent=2, allow_nan=False)
    if json_out:
        Path(json_out).write_text(text, encoding="utf-8")
        print(f"wrote {json_out}")
    else:
        print(text)
    parts = []
    for name, row in payload["summary"]["families"].items():
        if row["success_rate"] is not None:
            parts.append(f"{name}={row['success_rate']:.2f}% ({row['scored']}/{row['interfaces']})")
        else:
            parts.append(f"{name}: mean {row['metric']}={row['mean_metric']:.4f} (n={row['interfaces']})")
    print("; ".join(parts))
    return 0
