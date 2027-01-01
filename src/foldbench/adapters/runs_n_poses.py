"""runs-n-poses raw adapter: per-pose protein-ligand metrics, pose-selection sensitivity.

Consumes the per-pose CSVs from Protenix's ``runs-n-poses.tar.gz`` (one file
per model, ~108k rows each: one row per (target, seed, sample, ligand
instance)).  Like the external FoldBench package, it publishes **no summary
numbers**; foldbench reports its own explicit-convention summaries and — the
point of this track — how much the headline moves with the pose-selection
rule, which the raw data makes directly measurable:

- Pose = ``(target, ligand_instance_chain)``; one row per ligand instance.
- Selection rules reported side by side: ``rank`` (highest ranking_score,
  ties resolved deterministically by earliest file order), ``min_rmsd``
  (in-package oracle: lowest RMSD among the *published candidate poses* —
  a hindsight bound, not a deployable ranker), ``first`` (the first row
  with a valid RMSD in file order — a file-serialization convention, not a
  guaranteed fixed seed/sample).
- Pose success: RMSD < 2.0 Å. Poses whose every row has a blank RMSD are
  excluded from the denominator and counted in ``missing`` (reported, not
  silently dropped).

The rank-to-oracle gap quantifies how many "successes" exist only under
oracle selection; on the frozen Protenix-v1 package it is ~10 percentage
points (67.75% rank vs 77.77% oracle over 3,851 scored poses).
"""

from __future__ import annotations

import json
import statistics
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Mapping, Sequence

from .. import __version__

from ..common import AdapterError
from ..data import FrozenBundle

GOOD_RMSD = 2.0

SELECTIONS: Mapping[str, str] = {
    "rank": "highest ranking_score",
    "min_rmsd": "oracle: lowest RMSD pose",
    "first": "first row in file order",
}


@dataclass(frozen=True)
class PoseSummary:
    poses: int
    scored: int  # poses with at least one non-blank RMSD row
    success_rate: float  # percent, over scored poses (missing poses excluded, reported separately)
    missing: int
    mean_rmsd: float | None


def load_rows(
    bundle: FrozenBundle,
    csv_name: str,
) -> Sequence[Mapping[str, str]]:
    if csv_name not in bundle.files:
        raise AdapterError(f"missing runs-n-poses CSV {csv_name!r} in bundle")
    return bundle.csv_rows(csv_name)


def _select(rows: Sequence[Mapping[str, str]], rule: str) -> Mapping[str, str]:
    if rule == "rank":
        # deterministic tie-break: earliest row wins on equal ranking_score
        return max(
            enumerate(rows),
            key=lambda pair: (float(pair[1]["ranking_score"]), -pair[0]),
        )[1]
    if rule == "min_rmsd":
        return min(
            enumerate(rows),
            key=lambda pair: (float(pair[1]["rmsd"]), pair[0]),
        )[1]
    if rule == "first":
        return rows[0]
    raise AdapterError(f"unknown selection rule {rule!r}")


def pose_keys(
    bundle: FrozenBundle,
    csv_name: str,
) -> set[tuple]:
    """Pose keys (target, ligand instance) present in a per-pose CSV."""
    rows = load_rows(bundle, csv_name)
    return {(r["target"], r["ligand_instance_chain"]) for r in rows}


def summarize(
    bundle: FrozenBundle,
    csv_name: str,
    rule: str = "rank",
    only_keys: set[tuple] | None = None,
    successes: bool = False,
    denominator: bool = False,
) -> PoseSummary | int:
    """Summarize per-pose metrics, or return successes/denominator counts.

    ``only_keys`` restricts the analysis to the given pose keys (the
    cross-model common set for comparison reports).  With ``successes`` or
    ``denominator`` set, a raw integer is returned instead of PoseSummary;
    poses with no valid RMSD are excluded from both (reported via
    ``missing`` in the full summary).
    """
    rows = load_rows(bundle, csv_name)
    if only_keys is not None:
        rows = [
            r for r in rows
            if (r["target"], r["ligand_instance_chain"]) in only_keys
        ]
    poses: defaultdict[tuple, list[Mapping[str, str]]] = defaultdict(list)
    for row in rows:
        poses[(row["target"], row["ligand_instance_chain"])].append(row)
    scored_rows = []
    missing = 0
    for group in poses.values():
        valid = [
            r for r in group
            if r.get("rmsd", "") != ""
            and r.get("rmsd", "").strip().lower() not in ("nan", "inf", "-inf")
        ]
        if not valid:
            missing += 1
            continue
        if rule == "rank" and any(
            r.get("ranking_score", "").strip() == "" for r in valid
        ):
            raise AdapterError(
                "blank ranking_score in a scored pose row; cannot pick a best pose"
            )
        scored_rows.append(_select(valid, rule))
    if successes:
        return sum(1 for r in scored_rows if float(r["rmsd"]) < GOOD_RMSD)
    if denominator:
        return len(scored_rows)
    if not scored_rows:
        return PoseSummary(len(poses), 0, 0.0, missing, None)
    ok = sum(
        1 for r in scored_rows
        if float(r["rmsd"]) < GOOD_RMSD
    )
    return PoseSummary(
        poses=len(poses),
        scored=len(scored_rows),
        success_rate=100.0 * ok / len(scored_rows),
        missing=missing,
        mean_rmsd=statistics.mean(float(r["rmsd"]) for r in scored_rows),
    )


def summarize_selection_spread(
    bundle: FrozenBundle,
    csv_name: str,
) -> dict:
    """All three selection rules side by side — the sensitivity story."""
    out: dict = {"rules": {}}
    for rule in SELECTIONS:
        s = summarize(bundle, csv_name, rule)
        out["rules"][rule] = {
            "description": SELECTIONS[rule],
            "scored": s.scored,
            "success_rate": s.success_rate,
            "mean_rmsd": s.mean_rmsd,
        }
    rank_rate = out["rules"]["rank"]["success_rate"]
    oracle_rate = out["rules"]["min_rmsd"]["success_rate"]
    out["rank_to_oracle_gap"] = oracle_rate - rank_rate
    return out


def run_runs_n_poses(
    bundle_dir: Path | str,
    *,
    manifest: str = "manifest.json",
    csv_name: str = "Protenix-v1.csv",
    json_out: Path | None = None,
) -> int:
    """Summarize per-pose runs-n-poses metrics with selection sensitivity."""
    bundle = FrozenBundle.open(bundle_dir, manifest=manifest)
    spread = summarize_selection_spread(bundle, csv_name)
    payload: dict = {
        "foldbench_version": __version__,
        "adapter": "runs-n-poses",
        "csv": csv_name,
        "bundle": dict(sorted(bundle.files.items())),
        "selection_spread": spread,
    }
    text = json.dumps(payload, indent=2, allow_nan=False)
    if json_out:
        Path(json_out).write_text(text, encoding="utf-8")
        print(f"wrote {json_out}")
    else:
        print(text)
    r = spread["rules"]
    print(
        f"pose SR: rank={r['rank']['success_rate']:.2f}% "
        f"oracle(min_rmsd)={r['min_rmsd']['success_rate']:.2f}% "
        f"first={r['first']['success_rate']:.2f}% "
        f"(n={r['rank']['scored']}); rank-to-oracle gap "
        f"{spread['rank_to_oracle_gap']:.2f} pp"
    )
    return 0
