"""Metric conventions: explicit, minimal, dependency-free.

All statistics are computed in pure Python (stdlib ``statistics``/``math``) so
that results depend only on CPython semantics.  ``pearson`` and ``spearman``
expose the exact formulas used; aggregation conventions are named, never
implicit.
"""

from __future__ import annotations

import math
import random
import statistics
from dataclasses import dataclass
from typing import Callable, Iterable, Mapping, Sequence


def pearson(xs: Sequence[float], ys: Sequence[float]) -> float:
    """Pearson correlation on the paired sample; stdlib precision."""
    if len(xs) != len(ys):
        raise ValueError("pearson: length mismatch")
    return statistics.correlation(xs, ys)


def spearman(xs: Sequence[float], ys: Sequence[float]) -> float:
    """Spearman rank correlation (Pearson on ranks, average ranks for ties)."""
    if len(xs) != len(ys):
        raise ValueError("spearman: length mismatch")
    return statistics.correlation(_ranks(xs), _ranks(ys))


def _ranks(xs: Sequence[float]) -> list[float]:
    order = sorted(range(len(xs)), key=lambda i: xs[i])
    ranks = [0.0] * len(xs)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and xs[order[j + 1]] == xs[order[i]]:
            j += 1
        average = (i + j) / 2.0 + 1.0  # 1-based average rank for the tie block
        for k in range(i, j + 1):
            ranks[order[k]] = average
        i = j + 1
    return ranks


@dataclass(frozen=True)
class GroupedMetric:
    """One metric evaluated per target plus two named aggregations.

    ``uniform`` is the unweighted mean over targets; ``weighted`` weights each
    target by its sample count (compound-count weighting).  Neither value
    equals a correlation of the pooled rows.
    """

    n: Mapping[str, int]
    per_target: Mapping[str, float]
    uniform: float
    weighted: float


def grouped_metric(
    groups: Mapping[str, tuple[Sequence[float], Sequence[float]]],
    metric: str,
    weights: Mapping[str, int] | None = None,
) -> GroupedMetric:
    """Evaluate ``metric`` ('pearson' | 'spearman') per group and aggregate.

    ``weights`` defaults to group sizes; pass fixed counts to compute a
    weighted aggregate at a reference mix (e.g. the original 17:123 split).
    """
    fn = {"pearson": pearson, "spearman": spearman}[metric]
    per_target = {name: fn(xs, ys) for name, (xs, ys) in groups.items()}
    if not per_target:
        raise ValueError("grouped_metric: no groups")
    if weights is None:
        weights = {name: len(xs) for name, (xs, _) in groups.items()}
    unknown = set(per_target) - set(weights)
    if unknown:
        raise ValueError(f"grouped_metric: missing weights for {sorted(unknown)}")
    total = sum(weights.values())
    return GroupedMetric(
        n=dict(weights),
        per_target=per_target,
        uniform=statistics.fmean(per_target.values()),
        weighted=math.fsum(per_target[t] * weights[t] for t in per_target) / total,
    )


def mean_absolute_error(xs: Sequence[float], ys: Sequence[float]) -> float:
    return statistics.fmean(abs(a - b) for a, b in zip(xs, ys, strict=True))


def check_finite(values: Iterable[float]) -> list[float]:
    out = list(values)
    if not all(math.isfinite(v) for v in out):
        raise ValueError("non-finite metric value")
    return out


def bootstrap_ci(
    xs: Sequence[float],
    ys: Sequence[float],
    statistic: Callable[[Sequence[float], Sequence[float]], float],
    *,
    rng: random.Random,
    iterations: int = 2000,
    level: float = 0.95,
) -> dict[str, float]:
    """Percentile bootstrap CI for a paired-sample statistic.

    Resamples rows with replacement (fixed ``rng`` => reproducible).  This is a
    *ranking-stability* diagnostic, not an inferential claim: the rows are one
    frozen cohort, not a sample from a population foldbench asserts exists.
    """
    if len(xs) != len(ys):
        raise ValueError("bootstrap_ci: length mismatch")
    if len(xs) < 2 or iterations < 2:
        raise ValueError("bootstrap_ci: need >=2 rows and >=2 iterations")
    n = len(xs)
    stats = []
    for _ in range(iterations):
        idx = [rng.randrange(n) for _ in range(n)]
        stats.append(statistic([xs[i] for i in idx], [ys[i] for i in idx]))
    # statistics.correlation raises StatisticsError on degenerate resamples
    # (constant vector); those resamples carry no information, skip them.
    usable = [s for s in stats if math.isfinite(s)]
    if len(usable) < iterations / 2:
        raise ValueError("bootstrap_ci: too many degenerate resamples")
    stats = sorted(usable)
    alpha = (1.0 - level) / 2.0
    def quantile(sorted_values: list[float], q: float) -> float:
        position = q * (len(sorted_values) - 1)
        low = math.floor(position)
        high = math.ceil(position)
        if low == high:
            return sorted_values[low]
        return sorted_values[low] + (position - low) * (sorted_values[high] - sorted_values[low])
    return {
        "point": statistic(xs, ys),
        "low": quantile(stats, alpha),
        "high": quantile(stats, 1.0 - alpha),
        "level": level,
        "iterations": float(iterations),
        "usable": float(len(usable)),
    }
