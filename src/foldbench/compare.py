"""Convention-comparison report: same units, three explicitly separated blocks.

foldbench does not publish a leaderboard.  This module builds a JSON (and
HTML) report whose every rate carries its successes, denominator and the
convention that produced it, split into three blocks that must never be
mixed into a single ranking:

1. ``selection`` — same package, same units, different pose/interface
   selection rule (e.g. rank vs in-package oracle vs first-row).
2. ``denominator`` — same selection, different treatment of units with no
   valid metric (counted as failures vs excluded), plus the coverage that
   drives the difference.
3. ``external`` — published numbers from outside the frozen package, each
   with a comparability status: ``reconciled`` (a published artifact was
   matched number-by-number), ``partially_comparable`` (same benchmark
   family but a convention difference is documented), or
   ``not_comparable`` (the upstream cohort/pipeline cannot be reconstructed
   from the frozen inputs).

Cross-model comparisons are computed only over the common unit key set and
always state that set's size; no winner is declared anywhere in the output.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Mapping, Sequence

from . import __version__

# Comparability status vocabulary (closed set; rendered verbatim in reports).
RECONCILED = "reconciled"
PARTIALLY_COMPARABLE = "partially_comparable"
NOT_COMPARABLE = "not_comparable"
STATUSES = (RECONCILED, PARTIALLY_COMPARABLE, NOT_COMPARABLE)


@dataclass(frozen=True)
class Rate:
    """One reported rate: successes over an explicit denominator."""

    successes: int
    denominator: int
    convention: str
    coverage: int | None = None  # units with at least one valid metric
    units: int | None = None  # total units considered

    @property
    def rate(self) -> float | None:
        if not self.denominator:
            return None
        return 100.0 * self.successes / self.denominator

    def to_dict(self) -> dict:
        out = {
            "successes": self.successes,
            "denominator": self.denominator,
            "convention": self.convention,
        }
        if self.rate is not None:
            out["rate_percent"] = round(self.rate, 4)
        if self.coverage is not None:
            out["coverage"] = self.coverage
        if self.units is not None:
            out["units"] = self.units
        return out


def selection_block(entries: Sequence[Mapping[str, Any]]) -> dict:
    """Block 1: same units, different selection rules.

    ``entries`` items: {label, rate: Rate}.  The block states that all
    entries come from the same frozen units and that the spread measures
    selection sensitivity, not model quality.
    """
    rates = {e["label"]: e["rate"].to_dict() for e in entries}
    spread = None
    values = [e["rate"].rate for e in entries if e["rate"].rate is not None]
    if len(values) >= 2:
        spread = round(max(values) - min(values), 4)
    return {
        "kind": "selection",
        "note": (
            "Same frozen units under different selection conventions. "
            "The spread is selection sensitivity, not a model ranking."
        ),
        "rates": rates,
        "spread_pp": spread,
    }


def denominator_block(entries: Sequence[Mapping[str, Any]]) -> dict:
    """Block 2: same selection, different missing-unit treatment."""
    rates = {e["label"]: e["rate"].to_dict() for e in entries}
    return {
        "kind": "denominator",
        "note": (
            "Same selection convention, different handling of units with no "
            "valid metric. Coverage (units with at least one valid metric) "
            "is reported next to every rate."
        ),
        "rates": rates,
    }


def external_block(entries: Sequence[Mapping[str, Any]]) -> dict:
    """Block 3: externally published numbers with comparability status.

    ``entries`` items: {source, value, unit, status, detail}.  ``status``
    must be one of STATUSES; ``value`` is carried verbatim (never renamed
    into foldbench's own rates) and is what the status applies to.
    """
    for e in entries:
        if e["status"] not in STATUSES:
            raise ValueError(
                f"unknown comparability status {e['status']!r}; "
                f"expected one of {STATUSES}"
            )
    return {
        "kind": "external",
        "note": (
            "Numbers published outside the frozen package. The status says "
            "whether foldbench can check them: 'reconciled' = matched "
            "against a published artifact under a declared convention; "
            "'partially_comparable' = same benchmark family, documented "
            "convention difference; 'not_comparable' = the upstream cohort "
            "or pipeline cannot be reconstructed from frozen inputs. These "
            "are never merged with foldbench's own rates into one ranking."
        ),
        "references": [
            {
                "source": e["source"],
                "value": e["value"],
                "unit": e["unit"],
                "status": e["status"],
                "detail": e["detail"],
            }
            for e in entries
        ],
    }


def cross_model_block(
    models: Sequence[str],
    per_model: Mapping[str, Rate],
    common_units: int,
    unit_name: str,
) -> dict:
    """Cross-model rates over the common unit set — no winner is declared."""
    return {
        "kind": "cross_model",
        "note": (
            "Rates computed only over the common unit key set; models are "
            "shown side by side without a winner. Units where a model has "
            "no valid metric are handled by that model's stated convention."
        ),
        "common_units": common_units,
        "unit": unit_name,
        "rates": {m: per_model[m].to_dict() for m in models},
    }


def build_report(blocks: Sequence[Mapping[str, Any]]) -> dict:
    """Assemble the final report payload with version and ordering."""
    kinds = [b["kind"] for b in blocks]
    if len(kinds) != len(set(kinds)):
        raise ValueError(f"duplicate block kinds: {kinds}")
    return {
        "foldbench_version": __version__,
        "report_kind": "convention-comparison",
        "blocks": list(blocks),
    }


def render_html(report: Mapping[str, Any]) -> str:
    """Minimal self-contained HTML: one table per block, status badges for
    external references, no winner column anywhere."""
    parts = [
        "<!DOCTYPE html><html><head><meta charset='utf-8'>",
        "<title>foldbench convention comparison</title>",
        "<style>body{font-family:system-ui;margin:2rem}",
        "table{border-collapse:collapse;margin:1rem 0}",
        "td,th{border:1px solid #999;padding:.3rem .6rem;text-align:left}",
        ".note{color:#555;max-width:60rem}",
        f".{RECONCILED}{{background:#d4edda}}",
        f".{PARTIALLY_COMPARABLE}{{background:#fff3cd}}",
        f".{NOT_COMPARABLE}{{background:#f8d7da}}</style></head><body>",
        "<h1>foldbench &mdash; convention comparison</h1>",
        f"<p class='note'>foldbench {report['foldbench_version']} &mdash; "
        "not a leaderboard. Every rate lists successes/denominator; the "
        "blocks are separated by convention and must not be merged.</p>",
    ]
    for block in report["blocks"]:
        parts.append(f"<h2>{block['kind']}</h2>")
        parts.append(f"<p class='note'>{block['note']}</p>")
        if block["kind"] == "external":
            rows = "".join(
                f"<tr><td>{r['source']}</td><td>{r['value']} {r['unit']}</td>"
                f"<td class='{r['status']}'>{r['status']}</td>"
                f"<td>{r['detail']}</td></tr>"
                for r in block["references"]
            )
            parts.append(
                "<table><thead><tr><th>source</th><th>value</th>"
                "<th>status</th><th>detail</th></tr></thead>"
                f"<tbody>{rows}</tbody></table>"
            )
        else:
            rates = block.get("rates", {})
            rows = ""
            for label, r in rates.items():
                rate = r.get("rate_percent")
                rate_s = f"{rate:.2f}%" if rate is not None else "n/a"
                rows += (
                    f"<tr><td>{label}</td>"
                    f"<td>{r['successes']}/{r['denominator']}</td>"
                    f"<td>{rate_s}</td><td>{r['convention']}</td></tr>"
                )
            extra = ""
            if "spread_pp" in block and block["spread_pp"] is not None:
                extra = f"<p>selection spread: {block['spread_pp']:.2f} pp</p>"
            if "common_units" in block:
                extra = (
                    f"<p>common units: {block['common_units']} "
                    f"({block['unit']})</p>"
                )
            parts.append(
                "<table><thead><tr><th>entry</th><th>successes/denominator</th>"
                "<th>rate</th><th>convention</th></tr></thead>"
                f"<tbody>{rows}</tbody></table>{extra}"
            )
    parts.append("</body></html>")
    return "".join(parts)


def run_compare(
    bundle_dir: Path | str,
    *,
    manifest: str = "manifest.json",
    rnp_csv: str | None = None,
    rnp_csv2: str | None = None,
    rnp_label1: str | None = None,
    rnp_label2: str | None = None,
    fbr_family: str | None = None,
    fbr_model_dir: str = "Protenix-v1",
    ext_readme: float | None = None,
    json_out: Path | None = None,
    html_out: Path | None = None,
) -> int:
    """Build the three-block convention-comparison report (no leaderboard)."""
    from .adapters import foldbench_raw as fbr
    from .adapters import runs_n_poses as rnp
    from .data import FrozenBundle

    blocks: list[dict] = []
    bundle = FrozenBundle.open(bundle_dir, manifest=manifest)

    if rnp_csv:
        full = {
            rule: rnp.summarize(bundle, rnp_csv, rule)
            for rule in ("rank", "min_rmsd", "first")
        }
        rates = []
        for rule, label in [
            ("rank", "rank (highest ranking_score)"),
            ("min_rmsd", "in-package oracle (min RMSD)"),
            ("first", "first valid row in file order"),
        ]:
            s = full[rule]
            rates.append({
                "label": label,
                "rate": Rate(
                    rnp.summarize(bundle, rnp_csv, rule, successes=True),
                    rnp.summarize(bundle, rnp_csv, rule, denominator=True),
                    label, coverage=s.scored, units=s.poses,
                ),
            })
        blocks.append(selection_block(rates))

        if rnp_csv2:
            common = rnp.pose_keys(bundle, rnp_csv) & rnp.pose_keys(bundle, rnp_csv2)
            per_model = {}
            for model, csv_name in [
                (rnp_label1 or rnp_csv, rnp_csv),
                (rnp_label2 or rnp_csv2, rnp_csv2),
            ]:
                s = rnp.summarize(bundle, csv_name, "rank", only_keys=common)
                per_model[model] = Rate(
                    rnp.summarize(bundle, csv_name, "rank", only_keys=common, successes=True),
                    rnp.summarize(bundle, csv_name, "rank", only_keys=common, denominator=True),
                    "rank over common pose set",
                    coverage=s.scored, units=s.poses,
                )
            blocks.append(cross_model_block(list(per_model), per_model, len(common), "poses"))

    if fbr_family:
        rates = []
        for keep, label in [
            (False, "missing units excluded (upstream dropna semantics)"),
            (True, "missing units counted as failures"),
        ]:
            succ = fbr.summarize_family(
                bundle, fbr_family, fbr_model_dir,
                count_missing_as_failure=keep, successes=True,
            )
            denom = fbr.summarize_family(
                bundle, fbr_family, fbr_model_dir,
                count_missing_as_failure=keep, denominator=True,
            )
            full = fbr.summarize_family(
                bundle, fbr_family, fbr_model_dir, count_missing_as_failure=keep
            )
            rates.append({
                "label": label,
                "rate": Rate(succ, denom, label, coverage=full.scored, units=full.interfaces),
            })
        blocks.append(denominator_block(rates))

    if ext_readme is not None:
        entries = [{
            "source": "FoldBench README leaderboard (Protenix row, "
                      "'targets released after 2023-01')",
            "value": ext_readme,
            "unit": "percent",
            "status": NOT_COMPARABLE,
            "detail": "Upstream cohort definition, clustering denominator and "
                      "evaluation-run version are not reconstructable from "
                      "the frozen package; the foldbench-vs-README gap is "
                      "unattributed (see docs/datasets.md).",
        }]
        blocks.append(external_block(entries))

    if not blocks:
        raise ValueError("nothing to compare: pass --rnp-csv and/or --fbr-family")

    report = build_report(blocks)
    text = json.dumps(report, indent=2, allow_nan=False)
    if json_out:
        Path(json_out).write_text(text, encoding="utf-8")
        print(f"wrote {json_out}")
    else:
        print(text)
    if html_out:
        Path(html_out).write_text(render_html(report), encoding="utf-8")
        print(f"wrote {html_out}")
    print(
        "blocks: " + ", ".join(b["kind"] for b in blocks)
        + " — no winner is declared anywhere in this report"
    )
    return 0
