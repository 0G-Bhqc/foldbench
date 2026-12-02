"""Unit tests on synthetic small samples: conventions, ties, aggregation."""

from __future__ import annotations

import math

import pytest

from foldbench.metrics import grouped_metric, pearson, spearman


def test_pearson_exact_line():
    xs = [1.0, 2.0, 3.0, 4.0]
    assert pearson(xs, [2 * x + 1 for x in xs]) == pytest.approx(1.0)


def test_pearson_anticorrelated():
    xs = [1.0, 2.0, 3.0, 4.0]
    assert pearson(xs, [-x for x in xs]) == pytest.approx(-1.0)


def test_pearson_constant_raises():
    with pytest.raises(statistics_error()):
        pearson([1.0, 1.0, 1.0], [1.0, 2.0, 3.0])


def statistics_error():
    import statistics

    return statistics.StatisticsError


def test_spearman_perfect_on_comonotone():
    xs = [0.5, -1.0, 3.0, 2.0]      # ranks: 2, 1, 4, 3
    ys = [11.0, 10.0, 12.5, 12.0]   # same rank pattern
    assert spearman(xs, ys) == pytest.approx(1.0)
    # Non-comonotone pair: Spearman is Pearson-on-ranks, not Pearson-on-values.
    ys2 = [10.0, 11.0, 12.0, 12.5]
    assert spearman(xs, ys2) == pytest.approx(0.6)
    assert pearson(xs, ys2) == pytest.approx(0.6550058244024651)


def test_spearman_ties_average_ranks():
    # Perfectly monotone with heavy ties -> rho exactly 1.
    xs = [1.0, 1.0, 2.0, 2.0, 3.0]
    ys = [5.0, 5.0, 6.0, 6.0, 7.0]
    assert spearman(xs, ys) == pytest.approx(1.0)


def test_grouped_uniform_and_weighted():
    groups = {
        "A": ([1.0, 2.0, 3.0], [2.0, 4.0, 6.0]),        # r = 1
        "B": ([1.0, 2.0], [2.0, 1.0]),                  # r = -1
    }
    result = grouped_metric(groups, "pearson")
    assert result.n == {"A": 3, "B": 2}
    assert result.per_target == {"A": 1.0, "B": -1.0}
    assert result.uniform == pytest.approx(0.0)
    assert result.weighted == pytest.approx((1 * 3 + -1 * 2) / 5)


def test_grouped_reference_mix_weights():
    groups = {"A": ([1.0, 2.0], [2.0, 4.0]), "B": ([1.0, 2.0, 3.0], [3.0, 2.0, 1.0])}
    natural = grouped_metric(groups, "pearson")
    at_mix = grouped_metric(groups, "pearson", weights={"A": 17, "B": 123})
    assert natural.weighted == pytest.approx((1.0 * 2 + -1.0 * 3) / 5)
    assert at_mix.weighted == pytest.approx((1.0 * 17 + -1.0 * 123) / 140)
    assert at_mix.n == {"A": 17, "B": 123}


def test_grouped_missing_weight_raises():
    groups = {"A": ([1.0, 2.0], [2.0, 4.0])}
    with pytest.raises(ValueError, match="missing weights"):
        grouped_metric(groups, "pearson", weights={"B": 1})


def test_grouped_empty_raises():
    with pytest.raises(ValueError):
        grouped_metric({}, "pearson")


def test_finite_guard():
    from foldbench.metrics import check_finite

    assert check_finite([1.0, 0.0]) == [1.0, 0.0]
    with pytest.raises(ValueError, match="non-finite"):
        check_finite([float("nan")])


def test_pooled_is_not_aggregate():
    # Concatenating rows and correlating once differs from both aggregations.
    xs_a, ys_a = [1.0, 2.0, 3.0], [3.0, 2.0, 1.0]
    xs_b, ys_b = [1.0, 2.0, 3.0, 4.0], [4.0, 3.0, 2.0, 1.0]
    pooled = pearson(xs_a + xs_b, ys_a + ys_b)
    grouped = grouped_metric({"A": (xs_a, ys_a), "B": (xs_b, ys_b)}, "pearson")
    assert pooled != grouped.uniform
    assert pooled != grouped.weighted
    assert all(math.isfinite(v) for v in (pooled, grouped.uniform, grouped.weighted))
