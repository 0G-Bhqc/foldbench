"""Golden-fixture tests for the convention-comparison report.

The report must never become a leaderboard: every rate carries successes
and denominator, blocks are separated by convention kind, external numbers
always carry a comparability status, and no winner is declared.
"""

from __future__ import annotations

import json

import pytest

from foldbench import compare
from foldbench.compare import (
    NOT_COMPARABLE,
    PARTIALLY_COMPARABLE,
    RECONCILED,
    Rate,
    build_report,
    cross_model_block,
    denominator_block,
    external_block,
    render_html,
    selection_block,
)


def rate(successes, denominator, convention="test convention"):
    return Rate(successes, denominator, convention)


def test_rate_carries_successes_and_denominator():
    r = rate(3, 10)
    d = r.to_dict()
    assert d["successes"] == 3 and d["denominator"] == 10
    assert d["rate_percent"] == 30.0
    assert "convention" in d


def test_rate_zero_denominator_is_none_not_zero():
    assert rate(0, 0).rate is None
    assert "rate_percent" not in rate(0, 0).to_dict()


def test_selection_block_states_sensitivity_not_ranking():
    block = selection_block([
        {"label": "rank", "rate": rate(60, 100)},
        {"label": "oracle", "rate": rate(70, 100)},
    ])
    assert block["kind"] == "selection"
    assert block["spread_pp"] == 10.0
    assert "not a model ranking" in block["note"]


def test_denominator_block_reports_coverage():
    block = denominator_block([
        {"label": "counted as failures",
         "rate": Rate(60, 100, "failures", coverage=95, units=100)},
        {"label": "excluded",
         "rate": Rate(60, 95, "excluded", coverage=95, units=100)},
    ])
    assert block["kind"] == "denominator"
    assert block["rates"]["counted as failures"]["coverage"] == 95


def test_external_block_requires_known_status():
    with pytest.raises(ValueError, match="unknown comparability status"):
        external_block([{"source": "x", "value": 50.0, "unit": "percent",
                         "status": "reproduced", "detail": ""}])


def test_external_block_all_three_statuses():
    entries = [
        {"source": "a", "value": 1.0, "unit": "percent",
         "status": RECONCILED, "detail": "d"},
        {"source": "b", "value": 2.0, "unit": "percent",
         "status": PARTIALLY_COMPARABLE, "detail": "d"},
        {"source": "c", "value": 3.0, "unit": "percent",
         "status": NOT_COMPARABLE, "detail": "d"},
    ]
    block = external_block(entries)
    statuses = [r["status"] for r in block["references"]]
    assert statuses == [RECONCILED, PARTIALLY_COMPARABLE, NOT_COMPARABLE]


def test_cross_model_block_states_common_units_no_winner():
    block = cross_model_block(
        ["m1", "m2"],
        {"m1": rate(50, 100), "m2": rate(70, 100)},
        common_units=85, unit_name="poses",
    )
    assert block["common_units"] == 85
    blob = json.dumps(block)
    assert "winner" in block["note"]
    # the higher rate is present but never labeled a winner
    assert "winner" not in blob.replace("without a winner", "").replace("no winner", "")


def test_build_report_rejects_duplicate_blocks():
    with pytest.raises(ValueError, match="duplicate block kinds"):
        build_report([
            selection_block([{"label": "a", "rate": rate(1, 2)}]),
            selection_block([{"label": "b", "rate": rate(1, 2)}]),
        ])


# ---------- golden fixture: end-to-end JSON + HTML ----------

GOLDEN = {
    "blocks": [
        {
            "kind": "selection",
            "rates": {"rank": {"successes": 2610, "denominator": 3851,
                                "rate_percent": 67.75},
                      "oracle": {"successes": 2995, "denominator": 3851,
                                  "rate_percent": 77.77}},
        },
        {
            "kind": "external",
            "references": [
                {"source": "upstream README", "value": 68.18,
                 "unit": "percent", "status": NOT_COMPARABLE,
                 "detail": "cohort not reconstructable"},
            ],
        },
        {
            "kind": "cross_model",
            "common_units": 3800,
            "rates": {"A": {"successes": 2570, "denominator": 3800,
                             "rate_percent": 67.63},
                      "B": {"successes": 2605, "denominator": 3800,
                             "rate_percent": 68.55}},
        },
    ],
}


def test_golden_report_json_structure():
    blocks = []
    sel = selection_block([
        {"label": "rank", "rate": Rate(2610, 3851, "rank")},
        {"label": "oracle", "rate": Rate(2995, 3851, "oracle")},
    ])
    blocks.append(sel)
    blocks.append(external_block(GOLDEN["blocks"][1]["references"]))
    blocks.append(cross_model_block(
        ["A", "B"],
        {"A": Rate(2570, 3800, "rank over common pose set"),
         "B": Rate(2605, 3800, "rank over common pose set")},
        3800, "poses",
    ))
    report = build_report(blocks)
    assert report["report_kind"] == "convention-comparison"
    assert [b["kind"] for b in report["blocks"]] == [
        "selection", "external", "cross_model",
    ]
    # every rate dict in the report has successes and denominator
    def walk(node):
        if isinstance(node, dict):
            if "successes" in node:
                assert "denominator" in node and "convention" in node
            for v in node.values():
                walk(v)
        elif isinstance(node, list):
            for v in node:
                walk(v)
    walk(report)
    # JSON-serializable with no NaN
    json.dumps(report, allow_nan=False)


def test_golden_html_no_winner_column():
    blocks = [
        cross_model_block(
            ["A", "B"],
            {"A": Rate(1, 2, "c"), "B": Rate(99, 100, "c")},
            2, "poses",
        ),
        external_block([{"source": "s", "value": 1.0, "unit": "percent",
                         "status": NOT_COMPARABLE, "detail": "d"}]),
    ]
    html = render_html(build_report(blocks))
    assert "winner" not in html.lower().split("without a winner")[0]
    assert NOT_COMPARABLE in html  # status badge rendered
    assert "99" in html and "1/2" in html  # B's higher rate shown, unlabeled


def test_render_html_status_badge_classes():
    blocks = [external_block([
        {"source": "a", "value": 1, "unit": "u",
         "status": RECONCILED, "detail": "d"},
        {"source": "b", "value": 2, "unit": "u",
         "status": PARTIALLY_COMPARABLE, "detail": "d"},
    ])]
    html = render_html(build_report(blocks))
    assert f"class='{RECONCILED}'" in html
    assert f"class='{PARTIALLY_COMPARABLE}'" in html
