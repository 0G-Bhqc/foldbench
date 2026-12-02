"""PXMeter benchmark-package adapter: rescore frozen per-sample metrics.

Consumes the per-prediction ``*_details.csv`` files from a PXMeter benchmark
package (e.g. Protenix's ``PXM-22to25-Ligand.tar.gz``) and recomputes the
published summary numbers from them under an explicit, documented convention.
The package is fetched by the user (see docs/datasets.md); foldbench pins every
file by SHA-256 and verifies before parsing.

Convention (verified against PXM-22to25-Ligand on 2026-12-01; the RMSD track
reconciles 3,036 published numbers — 4 summaries, 17 per-check PoseBusters
rates and the cluster count over 138 rows — worst deviation 4.9e-05; the
published CSVs round to 4 decimals):

- Group detail rows by ``cluster_id``; compute the metric's per-row value
  (mean for averages, 0/1 indicator for success rates), average within the
  cluster, then average clusters unweighted.
- Success-rate threshold for ligand RMSD "good" is <= 2.0 Angstrom, applied
  per row before the cluster mean.
- ``pb_all_valid`` = all 17 PoseBusters check columns equal 1 for the row.
  Each per-check published column is itself a 0/1 row indicator averaged within
  the cluster and then across clusters; foldbench reconciles all 17.
- Published ``ci_*`` columns are bootstrap intervals from the upstream
  pipeline; foldbench does not recompute them here.

The same package also carries DockQ and LDDT tracks, verified on 2026-12-01
(204 and 473 published rows, worst deviation 4.9e-05):

- DockQ groups by ``cluster_id`` within ``(model, eval_type, ranker, subset)``.
  ``avg_dockq_avg_sr`` is the fraction of clusters whose *mean* DockQ is at
  least 0.23 (a cluster-level success indicator), while
  ``avg_dockq_sr_avg_sr`` applies the 0.23 threshold per row, averages within
  each cluster, then averages clusters. The two conventions can disagree
  sharply and are reported side by side.
- LDDT groups by ``cluster_id``, averages within the cluster, then averages
  clusters unweighted. ``eval_type`` (Intra-Protein, Protein-Ligand, ...) and
  ``subset`` are part of the row key.
"""

from __future__ import annotations

import csv
import statistics
from dataclasses import dataclass, field
from typing import Mapping, Sequence

from ..common import AdapterError
from ..data import FrozenBundle

# The 17 PoseBusters plausibility checks in the details CSVs, in file order.
PB_CHECKS = (
    "sanitization",
    "molecular_formula",
    "molecular_bonds",
    "tetrahedral_chirality",
    "double_bond_stereochemistry",
    "bond_lengths",
    "bond_angles",
    "aromatic_ring_flatness",
    "double_bond_flatness",
    "internal_steric_clash",
    "internal_energy",
    "minimum_distance_to_protein",
    "minimum_distance_to_organic_cofactors",
    "minimum_distance_to_inorganic_cofactors",
    "volume_overlap_with_protein",
    "volume_overlap_with_organic_cofactors",
    "volume_overlap_with_inorganic_cofactors",
)

# "Good pose" threshold for ligand RMSD, in Angstroms (upstream PXMeter
# convention; part of the frozen convention, not a tunable).
GOOD_RMSD = 2.0

RMSD_DETAILS = "RMSD_details.csv"
RMSD_RESULTS = "RMSD_results.csv"

DOCKQ_DETAILS = "DockQ_details.csv"
DOCKQ_RESULTS = "DockQ_results.csv"
LDDT_DETAILS = "LDDT_details.csv"
LDDT_RESULTS = "LDDT_results.csv"

# Upstream DockQ "acceptable" interface threshold. The two published success
# rates apply it at different levels; see load_dockq_rows/summarize_dockq.
DOCKQ_GOOD = 0.23


@dataclass(frozen=True)
class PxmRow:
    """One detail row, keyed by (model, ranker, cluster, subset)."""

    model: str
    eval_dataset: str
    ranker: str
    subset: str
    cluster_id: str
    lig_rmsd: float
    checks: tuple[bool, ...]

    @property
    def pb_all_valid(self) -> bool:
        """All 17 PoseBusters checks pass for this row."""
        return all(self.checks)


@dataclass(frozen=True)
class PxmSummary:
    """Cluster-mean aggregates under the convention documented above."""

    model: str
    ranker: str
    subset: str
    n_clusters: int
    lig_avg_rmsd: float
    lig_rmsd_sr: float
    pb_all_valid_sr: float
    pb_all_valid_and_good_rmsd_sr: float
    pb_check_sr: Mapping[str, float] = field(default_factory=dict)


def pb_ok(row: Mapping[str, str]) -> bool:
    return all(float(row[f]) == 1.0 for f in PB_CHECKS)


def load_rows(bundle: FrozenBundle, details: str = RMSD_DETAILS) -> Sequence[PxmRow]:
    """Parse the frozen details CSV into typed rows."""
    rows: list[PxmRow] = []
    for raw in bundle.csv_rows(details):
        try:
            rows.append(
                PxmRow(
                    model=raw["name"],
                    eval_dataset=raw["eval_dataset"],
                    ranker=raw["ranker"],
                    subset=raw["subset"],
                    cluster_id=raw["cluster_id"],
                    lig_rmsd=float(raw["lig_rmsd"]),
                    checks=tuple(float(raw[f]) == 1.0 for f in PB_CHECKS),
                )
            )
        except KeyError as exc:
            raise AdapterError(f"unexpected column layout in {details}: missing {exc}") from exc
    if not rows:
        raise AdapterError(f"{details} contains no rows")
    return rows


def _cluster_mean(values: Sequence[float]) -> float:
    return statistics.fmean(values)


DockQIndex = Mapping[tuple[str, str, str, str, str], Mapping[str, Sequence[float]]]
LddtIndex = Mapping[tuple[str, str, str, str, str], Mapping[str, Sequence[float]]]


def summarize(
    rows: Sequence[PxmRow],
    model: str,
    ranker: str = "best",
    subset: str = "All",
    eval_dataset: str | None = None,
) -> PxmSummary:
    """Recompute the published summary line for one (model, ranker, subset).

    ``eval_dataset`` is an optional filter; pass it when a results table mixes
    datasets (PXM-Legacy does: RecentPDB and AF3-AB).
    """
    clusters: dict[str, list[PxmRow]] = {}
    for row in rows:
        if (
            row.model == model
            and row.ranker == ranker
            and row.subset == subset
            and (eval_dataset is None or row.eval_dataset == eval_dataset)
        ):
            clusters.setdefault(row.cluster_id, []).append(row)
    if not clusters:
        known = sorted({r.model for r in rows})
        raise AdapterError(f"no rows for model={model!r} ranker={ranker!r} subset={subset!r}; known models: {known}")
    groups = list(clusters.values())
    check_sr = {
        name: statistics.fmean(
            _cluster_mean([float(r.checks[i]) for r in group]) for group in groups
        )
        for i, name in enumerate(PB_CHECKS)
    }
    return PxmSummary(
        model=model,
        ranker=ranker,
        subset=subset,
        n_clusters=len(groups),
        lig_avg_rmsd=statistics.fmean(_cluster_mean([r.lig_rmsd for r in g]) for g in groups),
        lig_rmsd_sr=statistics.fmean(_cluster_mean([float(r.lig_rmsd <= GOOD_RMSD) for r in g]) for g in groups),
        pb_all_valid_sr=statistics.fmean(_cluster_mean([float(r.pb_all_valid) for r in g]) for g in groups),
        pb_all_valid_and_good_rmsd_sr=statistics.fmean(
            _cluster_mean([float(r.pb_all_valid and r.lig_rmsd <= GOOD_RMSD) for r in g])
            for g in groups
        ),
        pb_check_sr=check_sr,
    )


def compare_with_published(
    summary: PxmSummary,
    published: Mapping[str, str],
    tol: float = 1e-3,
) -> dict[str, float]:
    """Deviations of a recomputed summary against its published row.

    The published CSVs round to 4 decimals, so the default tolerance is 1e-3,
    not the 1e-12 of the affinity track: this is a convention match, not a
    bit-level reproduction.
    """
    errors = {
        "lig_avg_rmsd": abs(summary.lig_avg_rmsd - float(published["lig_avg_rmsd"])),
        "lig_rmsd_sr": abs(summary.lig_rmsd_sr - float(published["lig_rmsd_sr"])),
        "pb_all_valid_sr": abs(summary.pb_all_valid_sr - float(published["pb_all_valid_sr"])),
        "pb_all_valid_and_good_rmsd_sr": abs(
            summary.pb_all_valid_and_good_rmsd_sr
            - float(published["pb_all_valid_and_good_rmsd_sr"])
        ),
        "n_clusters": abs(summary.n_clusters - int(published["cluster_num"])),
    }
    for name in PB_CHECKS:
        if name in published:
            errors[name] = abs(summary.pb_check_sr[name] - float(published[name]))
    if not all(e <= tol for e in errors.values()):
        raise AdapterError(
            f"summary deviates from published row beyond {tol}: {errors}"
        )
    return errors


@dataclass(frozen=True)
class DockQRow:
    """One DockQ detail row, keyed by (model, eval_type, ranker, subset)."""

    model: str
    eval_dataset: str
    eval_type: str
    ranker: str
    subset: str
    cluster_id: str
    dockq: float


@dataclass(frozen=True)
class DockQSummary:
    """The two published DockQ success rates for one evaluation group.

    ``cluster_sr`` matches ``avg_dockq_avg_sr``: threshold the cluster's mean
    DockQ, then average over clusters. ``row_sr`` matches
    ``avg_dockq_sr_avg_sr``: threshold each row, average within the cluster,
    then average clusters.
    """

    model: str
    eval_dataset: str
    eval_type: str
    ranker: str
    subset: str
    n_clusters: int
    cluster_sr: float
    row_sr: float


@dataclass(frozen=True)
class LddtRow:
    """One LDDT detail row, keyed by (model, eval_type, ranker, subset)."""

    model: str
    eval_dataset: str
    eval_type: str
    ranker: str
    subset: str
    cluster_id: str
    lddt: float


@dataclass(frozen=True)
class LddtSummary:
    """Cluster-mean LDDT, averaged unweighted over clusters."""

    model: str
    eval_dataset: str
    eval_type: str
    ranker: str
    subset: str
    n_clusters: int
    lddt: float


def load_dockq_rows(
    bundle: FrozenBundle, details: str = DOCKQ_DETAILS
) -> Sequence[DockQRow]:
    """Parse a frozen DockQ details CSV into typed rows."""
    rows: list[DockQRow] = []
    for raw in bundle.csv_rows(details):
        try:
            rows.append(
                DockQRow(
                    model=raw["name"],
                    eval_dataset=raw["eval_dataset"],
                    eval_type=raw["eval_type"],
                    ranker=raw["ranker"],
                    subset=raw["subset"],
                    cluster_id=raw["cluster_id"],
                    dockq=float(raw["dockq"]),
                )
            )
        except KeyError as exc:
            raise AdapterError(f"unexpected column layout in {details}: missing {exc}") from exc
    if not rows:
        raise AdapterError(f"{details} contains no rows")
    return rows


def index_dockq_rows(rows: Sequence[DockQRow]) -> DockQIndex:
    """Group DockQ rows once: key -> cluster_id -> values.

    The published tables have hundreds of top-level rows but details tables can
    hold ~10^6 rows; building this index once keeps reconciliation linear.
    """
    index: dict[tuple[str, str, str, str, str], dict[str, list[float]]] = {}
    for row in rows:
        index.setdefault(
            (row.model, row.eval_dataset, row.eval_type, row.ranker, row.subset), {}
        ).setdefault(row.cluster_id, []).append(row.dockq)
    return index


def summarize_dockq_index(
    index: DockQIndex,
    model: str,
    eval_dataset: str,
    eval_type: str,
    ranker: str = "best",
    subset: str = "All",
) -> DockQSummary:
    """Recompute both published DockQ success-rate columns from an index."""
    clusters = index.get((model, eval_dataset, eval_type, ranker, subset))
    if not clusters:
        known = sorted(index)
        raise AdapterError(
            f"no rows for model={model!r} eval_dataset={eval_dataset!r} "
            f"eval_type={eval_type!r} ranker={ranker!r} subset={subset!r}; "
            f"known keys: {known}"
        )
    groups = list(clusters.values())
    cluster_means = [_cluster_mean(group) for group in groups]
    return DockQSummary(
        model=model,
        eval_dataset=eval_dataset,
        eval_type=eval_type,
        ranker=ranker,
        subset=subset,
        n_clusters=len(groups),
        cluster_sr=statistics.fmean(
            float(mean >= DOCKQ_GOOD) for mean in cluster_means
        ),
        row_sr=statistics.fmean(
            _cluster_mean([float(value >= DOCKQ_GOOD) for value in group])
            for group in groups
        ),
    )


def summarize_dockq(
    rows: Sequence[DockQRow],
    model: str,
    eval_dataset: str,
    eval_type: str,
    ranker: str = "best",
    subset: str = "All",
) -> DockQSummary:
    """Recompute both published DockQ success-rate columns."""
    return summarize_dockq_index(
        index_dockq_rows(rows), model, eval_dataset, eval_type, ranker, subset
    )


def compare_dockq_with_published(
    summary: DockQSummary,
    published: Mapping[str, str],
    tol: float = 1e-3,
) -> dict[str, float]:
    """Deviations of a DockQ summary against its published result row."""
    errors = {
        "avg_dockq_avg_sr": abs(summary.cluster_sr - float(published["avg_dockq_avg_sr"])),
        "avg_dockq_sr_avg_sr": abs(summary.row_sr - float(published["avg_dockq_sr_avg_sr"])),
        "n_clusters": abs(summary.n_clusters - int(published["cluster_num"])),
    }
    if not all(e <= tol for e in errors.values()):
        raise AdapterError(
            f"summary deviates from published row beyond {tol}: {errors}"
        )
    return errors


def load_lddt_rows(
    bundle: FrozenBundle, details: str = LDDT_DETAILS
) -> Sequence[LddtRow]:
    """Parse a frozen LDDT details CSV into typed rows."""
    rows: list[LddtRow] = []
    for raw in bundle.csv_rows(details):
        try:
            rows.append(
                LddtRow(
                    model=raw["name"],
                    eval_dataset=raw["eval_dataset"],
                    eval_type=raw["eval_type"],
                    ranker=raw["ranker"],
                    subset=raw["subset"],
                    cluster_id=raw["cluster_id"],
                    lddt=float(raw["lddt"]),
                )
            )
        except KeyError as exc:
            raise AdapterError(f"unexpected column layout in {details}: missing {exc}") from exc
    if not rows:
        raise AdapterError(f"{details} contains no rows")
    return rows


def index_lddt_rows(rows: Sequence[LddtRow]) -> LddtIndex:
    """Group LDDT rows once: key -> cluster_id -> values."""
    index: dict[tuple[str, str, str, str, str], dict[str, list[float]]] = {}
    for row in rows:
        index.setdefault(
            (row.model, row.eval_dataset, row.eval_type, row.ranker, row.subset), {}
        ).setdefault(row.cluster_id, []).append(row.lddt)
    return index


def summarize_lddt_index(
    index: LddtIndex,
    model: str,
    eval_dataset: str,
    eval_type: str,
    ranker: str = "best",
    subset: str = "All",
) -> LddtSummary:
    """Recompute the published LDDT summary for one group from an index."""
    clusters = index.get((model, eval_dataset, eval_type, ranker, subset))
    if not clusters:
        known = sorted(index)
        raise AdapterError(
            f"no rows for model={model!r} eval_dataset={eval_dataset!r} "
            f"eval_type={eval_type!r} ranker={ranker!r} subset={subset!r}; "
            f"known keys: {known}"
        )
    groups = list(clusters.values())
    return LddtSummary(
        model=model,
        eval_dataset=eval_dataset,
        eval_type=eval_type,
        ranker=ranker,
        subset=subset,
        n_clusters=len(groups),
        lddt=statistics.fmean(_cluster_mean(group) for group in groups),
    )


def summarize_lddt(
    rows: Sequence[LddtRow],
    model: str,
    eval_dataset: str,
    eval_type: str,
    ranker: str = "best",
    subset: str = "All",
) -> LddtSummary:
    """Recompute the published LDDT summary for one evaluation group."""
    return summarize_lddt_index(
        index_lddt_rows(rows), model, eval_dataset, eval_type, ranker, subset
    )


def compare_lddt_with_published(
    summary: LddtSummary,
    published: Mapping[str, str],
    tol: float = 1e-3,
) -> dict[str, float]:
    """Deviations of an LDDT summary against its published result row."""
    errors = {
        "lddt": abs(summary.lddt - float(published["lddt"])),
        "n_clusters": abs(summary.n_clusters - int(published["cluster_num"])),
    }
    if not all(e <= tol for e in errors.values()):
        raise AdapterError(
            f"summary deviates from published row beyond {tol}: {errors}"
        )
    return errors
