"""Bootstrap ranking-stability intervals: determinism, coverage, degeneracy."""

from __future__ import annotations

import math
import random

import pytest

from foldbench.metrics import bootstrap_ci, pearson


def strong_linear(n=40, slope=2.0, noise=0.05, seed=7):
    rng = random.Random(seed)
    xs = [rng.uniform(-1, 1) for _ in range(n)]
    ys = [slope * x + rng.uniform(-noise, noise) for x in xs]
    return xs, ys


def weak(n=40, seed=11):
    rng = random.Random(seed)
    xs = [rng.uniform(-1, 1) for _ in range(n)]
    ys = [rng.uniform(-1, 1) for _ in range(n)]
    return xs, ys


def test_ci_contains_point_for_strong_signal():
    xs, ys = strong_linear()
    interval = bootstrap_ci(xs, ys, pearson, rng=random.Random(20261130))
    assert interval["low"] < interval["point"] < interval["high"]
    assert interval["point"] == pytest.approx(pearson(xs, ys))
    # A near-perfect correlation stays far from zero.
    assert interval["low"] > 0.8


def test_ci_straddles_zero_for_noise():
    xs, ys = weak()
    interval = bootstrap_ci(xs, ys, pearson, rng=random.Random(20261130))
    assert interval["low"] < 0.0 < interval["high"]


def test_deterministic_given_seed():
    xs, ys = strong_linear()
    one = bootstrap_ci(xs, ys, pearson, rng=random.Random(5))
    two = bootstrap_ci(xs, ys, pearson, rng=random.Random(5))
    assert one == two


def test_different_seeds_give_close_intervals():
    xs, ys = strong_linear(n=200)
    one = bootstrap_ci(xs, ys, pearson, rng=random.Random(1))
    two = bootstrap_ci(xs, ys, pearson, rng=random.Random(2))
    assert one["low"] == pytest.approx(two["low"], abs=0.05)
    assert one["high"] == pytest.approx(two["high"], abs=0.05)


def test_level_narrows_interval():
    xs, ys = strong_linear()
    wide = bootstrap_ci(xs, ys, pearson, rng=random.Random(3), level=0.99)
    narrow = bootstrap_ci(xs, ys, pearson, rng=random.Random(3), level=0.50)
    assert wide["high"] - wide["low"] > narrow["high"] - narrow["low"]


def test_too_few_rows_rejected():
    with pytest.raises(ValueError, match="need >=2 rows"):
        bootstrap_ci([1.0], [2.0], pearson, rng=random.Random(0))


def test_report_bootstrap_section(tmp_path):
    import json

    from foldbench.adapters import boltz_community636 as boltz
    from foldbench.data import FrozenBundle, write_manifest
    from foldbench.report import build_report

    csv_text = (
        "id,target,task,true_ic50_um,true_log10_ic50_um,mw,raw,mw_corrected,mw_only,"
        "model1,model2,probability_binary,prediction_file\n" + "".join(
        f"R{i},T1,PA,{i},{i}.0,300.0,{-1.0 + 0.05 * i},{-2.0 + 0.05 * i},-5.0,"
        f"{-0.5 + 0.05 * i},{-1.5 + 0.05 * i},0.5,x.json\n" for i in range(12))
    )
    mw = {"pairs": [
        {"id": f"R{i}", "target": "T1", "processed_manifest_mw": 300.0,
         "raw": -1.0 + 0.05 * i, "cli_mw_corrected_fp64": 0.0,
         "true_log10_ic50_um": float(i)} for i in range(12)
    ]}
    (tmp_path / boltz.CSV_NAME).write_text(csv_text, encoding="utf-8", newline="")
    (tmp_path / boltz.MW_NAME).write_text(json.dumps(mw), encoding="utf-8")
    write_manifest(tmp_path, [boltz.CSV_NAME, boltz.MW_NAME])

    records = boltz.load_records(FrozenBundle.open(tmp_path))
    report = build_report(
        records, bootstrap=True, iterations=200, seed=42,
        predictions=("raw",), metrics=("pearson",),
    )
    boot = report["bootstrap"]["raw"]["full"]["T1"]
    assert boot["n"] == 12
    assert boot["iterations"] == 200.0
    assert boot["low"] <= boot["point"] <= boot["high"]
    assert all(math.isfinite(boot[k]) for k in ("low", "high", "point"))
    # Determinism: same seed -> identical JSON.
    again = build_report(records, bootstrap=True, iterations=200, seed=42,
                         predictions=("raw",), metrics=("pearson",))
    assert json.dumps(report, sort_keys=True) == json.dumps(again, sort_keys=True)
