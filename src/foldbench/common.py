"""Model adapters: parse published prediction artifacts into a common record.

An adapter never reruns a model.  It reads frozen output files, normalizes the
prediction fields foldbench consumes, and reports the provenance of every
field it derived.  ``common.Record`` is the shared currency; per-model adapters
translate, they do not interpret scores.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Callable, Mapping, Sequence


@dataclass(frozen=True)
class Record:
    """One evaluated compound: identity keys, truth, and named predictions."""

    id: str
    target: str
    truth: float
    predictions: Mapping[str, float]
    weights: Mapping[str, float] = field(default_factory=dict)
    notes: Mapping[str, Any] = field(default_factory=dict)


Adapter = Callable[[Any], Sequence[Record]]


class AdapterError(ValueError):
    pass


def index_by(rows: Sequence[Mapping[str, Any]], key: str) -> dict[str, Mapping[str, Any]]:
    result = {row[key]: row for row in rows}
    if len(result) != len(rows):
        duplicates = [k for k in result if sum(1 for r in rows if r[key] == k) > 1]
        raise AdapterError(f"duplicate {key}: {duplicates}")
    return result


def require_unique_ids(records: Sequence[Record]) -> None:
    seen: dict[str, Record] = {}
    for record in records:
        if record.id in seen:
            raise AdapterError(f"duplicate record id: {record.id}")
        seen[record.id] = record


def parse_finite(value: str | None, name: str) -> float:
    """Parse a numeric field, rejecting blanks and non-finite junk with a
    clear error.  Shared currency for every adapter's metric columns."""
    text = value.strip() if value else ""
    if not text:
        raise AdapterError(f"empty numeric field {name!r}")
    try:
        number = float(text)
    except ValueError:
        raise AdapterError(f"non-numeric value {value!r} in field {name!r}") from None
    if number != number or number in (float("inf"), float("-inf")):
        raise AdapterError(f"non-finite value {value!r} in field {name!r}")
    return number
