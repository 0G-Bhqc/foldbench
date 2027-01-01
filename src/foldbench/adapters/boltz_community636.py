"""Boltz-2 adapter for the frozen CASP16 #636 community predictions.

Consumes the pair of files published by the community reconstruction
(``predictions-and-labels.csv`` + ``MW_INPUT_CLARIFICATION.json`` pinned in the
foldbench manifest), not the model itself.  The molecular-weight correction
below is the Boltz-2 post-hoc transform documented upstream
(``boltz/src/boltz/model/models/boltz2.py`` at commit b1ebfc46); applying it
after the fact in FP64 reproduces the CLI's own corrected output to <1e-15.
"""

from __future__ import annotations

import math
from typing import Any, Iterable, Mapping, Sequence

from ..common import AdapterError, Record, index_by
from ..data import FrozenBundle

# Upstream Boltz-2 affinity_mw_correction coefficients (fit on the model's own
# calibration set); frozen here so the adapter cannot drift with the repo.
MW_CORRECTION = (1.03525938, -0.59992683, 0.3, 2.83288489)
# Target counts of the original full cohort (17 + 123) for weighted sensitivity.
REFERENCE_MIX = {"L1000": 17, "L3000": 123}


def mw_correct(raw: float, mass: float) -> float:
    """Boltz-2 post-hoc MW correction: a*raw + b*mass**c + d."""
    slope, intercept, exponent, offset = MW_CORRECTION
    return slope * raw + intercept * mass**exponent + offset


CSV_NAME = "predictions-and-labels.csv"
MW_NAME = "MW_INPUT_CLARIFICATION.json"


def load_records(bundle: FrozenBundle) -> Sequence[Record]:
    """Load the frozen community predictions as records.

    Predictions carry both the raw double-head ensemble value, the MW-corrected
    values under both published mass definitions, and the two single heads,
    mirroring the M0 audit fields.  ``weights`` carries the two masses.
    """
    rows = bundle.csv_rows(CSV_NAME)
    try:
        mw_pairs = index_by(bundle.json(MW_NAME)["pairs"], "id")
    except KeyError as exc:
        raise AdapterError(f"unexpected {MW_NAME} layout: {exc}") from exc
    records: list[Record] = []
    for row in rows:
        key = row["id"]
        if key not in mw_pairs:
            raise AdapterError(f"no MW entry for {key}")
        mw = mw_pairs[key]
        raw = float(row["raw"])
        records.append(
            Record(
                id=key,
                target=row["target"],
                truth=float(row["true_log10_ic50_um"]),
                predictions={
                    "raw": raw,
                    "mw_corrected_csv": float(row["mw_corrected"]),
                    "mw_corrected_cli": mw_correct(raw, float(mw["processed_manifest_mw"])),
                    "model1": float(row["model1"]),
                    "model2": float(row["model2"]),
                },
                weights={
                    "mw_csv": float(row["mw"]),
                    "mw_cli": float(mw["processed_manifest_mw"]),
                },
                notes={
                    "task": row["task"],
                    "prediction_file": row.get("prediction_file", ""),
                },
            )
        )
    return records


def verify_reference(
    records: Sequence[Record], reference: Mapping[str, Any], tol: float = 1e-12
) -> dict[str, float]:
    """Cross-check record-level values against the published MW JSON.

    Returns per-field maximum absolute deviations; a caller asserts they are
    within ``tol``.  This is a property of the frozen data, not a foldbench
    quality gate.
    """
    mw_pairs = index_by(reference["pairs"], "id")
    errors: dict[str, list[float]] = {"raw": [], "cli_mw_corrected": [], "truth": []}
    for record in records:
        pair = mw_pairs[record.id]
        errors["raw"].append(abs(record.predictions["raw"] - float(pair["raw"])))
        errors["cli_mw_corrected"].append(
            abs(record.predictions["mw_corrected_cli"] - float(pair["cli_mw_corrected_fp64"]))
        )
        errors["truth"].append(abs(record.truth - float(pair["true_log10_ic50_um"])))
    return {name: max(values) for name, values in errors.items() if values}


def groups(records: Iterable[Record], prediction: str) -> dict[str, tuple[list[float], list[float]]]:
    """Group truth/prediction pairs per target for metric evaluation."""
    grouped: dict[str, tuple[list[float], list[float]]] = {}
    for record in sorted(records, key=lambda r: r.id):
        if prediction not in record.predictions:
            raise AdapterError(f"record {record.id} lacks prediction '{prediction}'")
        xs, ys = grouped.setdefault(record.target, ([], []))
        xs.append(record.truth)
        ys.append(record.predictions[prediction])
    return grouped
