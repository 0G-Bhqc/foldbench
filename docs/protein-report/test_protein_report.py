#!/usr/bin/env python3
"""Offline tests for the foldbench structure-report audit (task D).

Standard-library ``unittest`` only, so they run with an isolated interpreter and
no third-party dependency:

    python -I -B projects/foldbench/docs/protein-report/test_protein_report.py

They are also collected by pytest (``unittest.TestCase`` classes).  Every test
uses either the clearly marked SYNTHETIC bundle shipped next to this file or a
temporary directory; nothing writes to the frozen packages, the existing
golden fixtures, or the source tree.
"""

from __future__ import annotations

import contextlib
import io
import json
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
FOLDBENCH_ROOT = HERE.parents[1]  # docs/protein-report -> docs -> foldbench
SRC = FOLDBENCH_ROOT / "src"
for _path in (str(SRC), str(HERE)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

import offline_example as ex  # noqa: E402
from foldbench.adapters import foldbench_raw as fbr  # noqa: E402
from foldbench.adapters import runs_n_poses as rnp  # noqa: E402
from foldbench.cli import main as cli_main  # noqa: E402
from foldbench.common import AdapterError  # noqa: E402
from foldbench.compare import (  # noqa: E402
    NOT_COMPARABLE,
    PARTIALLY_COMPARABLE,
    RECONCILED,
    STATUSES,
    Rate,
    build_report,
    cross_model_block,
    denominator_block,
    external_block,
    render_html,
    selection_block,
)
from foldbench.data import (  # noqa: E402
    FrozenBundle,
    HashMismatchError,
    write_manifest,
)

BUNDLE = ex.BUNDLE_DIR
SEL = "SYNTHETIC selection probe"
DEN = "SYNTHETIC denominator probe"


def _silent_cli(argv: list[str]) -> tuple[int, str, str]:
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = cli_main(argv)
    return code, out.getvalue(), err.getvalue()


def _walk(node):
    if isinstance(node, dict):
        yield node
        for value in node.values():
            yield from _walk(value)
    elif isinstance(node, list):
        for value in node:
            yield from _walk(value)


class ZeroDenominatorTests(unittest.TestCase):
    def test_rate_zero_denominator_is_undefined_not_zero(self):
        r = Rate(0, 0, "SYNTHETIC zero-denominator probe")
        self.assertIsNone(r.rate)
        d = r.to_dict()
        self.assertEqual(d["successes"], 0)
        self.assertEqual(d["denominator"], 0)
        self.assertNotIn("rate_percent", d)
        json.dumps(d, allow_nan=False)

    def test_zero_denominator_html_renders_n_a(self):
        block = selection_block([
            {"label": "SYNTHETIC zero-denominator probe", "rate": Rate(0, 0, "c")},
        ])
        self.assertIsNone(block["spread_pp"])
        html = render_html(build_report([block]))
        self.assertIn("0/0", html)
        self.assertIn("n/a", html)
        self.assertNotIn("0.00%", html)

    def test_all_blank_synthetic_poses_yield_undefined_rate_end_to_end(self):
        # A synthetic CSV whose only pose has blank RMSD: the adapter reports
        # scored=0, and the compare layer must keep the rate undefined rather
        # than serialise a 0.00% number (the adapter's own 0.0 sentinel must not
        # leak through Rate).
        header = (
            ",target,method,seed,sample,ranking_score,prot_lig_chain_iptm_average_lddt_pli,"
            "prot_lig_chain_iptm_min_lddt_pli,prot_lig_chain_iptm_max_lddt_pli,"
            "lig_prot_chain_iptm_average_lddt_pli,lig_prot_chain_iptm_min_lddt_pli,"
            "lig_prot_chain_iptm_max_lddt_pli,lddt_pli,model_ligand_chain_lddt_pli,"
            "model_ligand_chain_ccd_code,model_ligand_smiles,ligand_ccd_code,"
            "prot_lig_chain_iptm_average_rmsd,prot_lig_chain_iptm_min_rmsd,"
            "prot_lig_chain_iptm_max_rmsd,lig_prot_chain_iptm_average_rmsd,"
            "lig_prot_chain_iptm_min_rmsd,lig_prot_chain_iptm_max_rmsd,rmsd,lddt_lp,"
            "bb_rmsd,model_ligand_chain_rmsd,ligand_instance_chain,ligand_is_proper\n"
        )
        row = (
            "0,SYNTHETIC-EMPTY,protenix,101,0,0.9,0.9,0.9,0.9,0.9,0.9,0.9,0.95,"
            "0.95,B,CCO,B,0.9,0.9,0.9,0.9,0.9,0.9,,0.95,0.3,0.8,1.H,True\n"
        )
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            (tmp_path / "Protenix-v1.csv").write_text(header + row, encoding="utf-8")
            write_manifest(tmp_path, ["Protenix-v1.csv"])
            bundle = FrozenBundle.open(tmp_path)
            full = rnp.summarize(bundle, "Protenix-v1.csv", "rank")
            self.assertEqual(full.scored, 0)
            self.assertEqual(full.missing, 1)
            rate = ex._rnp_rate(
                bundle, "Protenix-v1.csv", "rank", "SYNTHETIC empty probe",
            )
            self.assertEqual((rate.successes, rate.denominator), (0, 0))
            self.assertIsNone(rate.rate)
            self.assertNotIn("rate_percent", rate.to_dict())
            block = selection_block([
                {"label": "SYNTHETIC empty probe", "rate": rate},
            ])
            self.assertIsNone(block["spread_pp"])
            report = build_report([block])
            json.dumps(report, allow_nan=False)
            html = render_html(report)
            self.assertIn("0/0", html)
            self.assertIn("n/a", html)


class ClosedVocabularyTests(unittest.TestCase):
    def test_statuses_are_the_closed_three_value_set(self):
        self.assertEqual(
            tuple(STATUSES),
            ("reconciled", "partially_comparable", "not_comparable"),
        )

    def test_unknown_comparability_status_is_rejected(self):
        for bad in ("reproduced", "ranked", "", None, "RECONCILED", "unknown"):
            with self.subTest(status=bad):
                with self.assertRaisesRegex(ValueError, "unknown comparability status"):
                    external_block([{
                        "source": "SYNTHETIC unknown-status probe",
                        "value": 1.0,
                        "unit": "percent",
                        "status": bad,
                        "detail": "must be rejected",
                    }])

    def test_unknown_selection_rule_and_family_are_rejected(self):
        bundle = FrozenBundle.open(BUNDLE)
        with self.assertRaisesRegex(AdapterError, "unknown selection rule"):
            rnp.summarize(bundle, "Protenix-v1.csv", "median")
        with self.assertRaisesRegex(AdapterError, "unknown family"):
            fbr.summarize_family(bundle, "interface_unknown", "Protenix-v1")


class DuplicateBlockTests(unittest.TestCase):
    def test_duplicate_block_kinds_are_rejected(self):
        with self.assertRaisesRegex(ValueError, "duplicate block kinds"):
            build_report([
                selection_block([{"label": "SYNTHETIC a", "rate": Rate(1, 2, "c")}]),
                selection_block([{"label": "SYNTHETIC b", "rate": Rate(1, 2, "c")}]),
            ])
        with self.assertRaisesRegex(ValueError, "duplicate block kinds"):
            build_report([
                external_block([{
                    "source": "SYNTHETIC a", "value": 1.0, "unit": "percent",
                    "status": RECONCILED, "detail": "d",
                }]),
                external_block([{
                    "source": "SYNTHETIC b", "value": 2.0, "unit": "percent",
                    "status": NOT_COMPARABLE, "detail": "d",
                }]),
            ])

    def test_distinct_block_kinds_keep_order(self):
        report = build_report([
            selection_block([{"label": "a", "rate": Rate(1, 2, "c")}]),
            denominator_block([{"label": "b", "rate": Rate(1, 2, "c", coverage=1, units=2)}]),
            external_block([{
                "source": "SYNTHETIC c", "value": 1.0, "unit": "percent",
                "status": RECONCILED, "detail": "d",
            }]),
            cross_model_block(
                ["SYNTHETIC m1", "SYNTHETIC m2"],
                {"SYNTHETIC m1": Rate(1, 2, "c"), "SYNTHETIC m2": Rate(1, 2, "c")},
                2, "poses",
            ),
        ])
        self.assertEqual(
            [b["kind"] for b in report["blocks"]],
            ["selection", "denominator", "external", "cross_model"],
        )


class IncomparableCaseTests(unittest.TestCase):
    def test_not_comparable_stays_in_external_block_verbatim(self):
        block = external_block([
            {"source": "SYNTHETIC A", "value": 70.0, "unit": "percent",
             "status": RECONCILED, "detail": "d1"},
            {"source": "SYNTHETIC B", "value": 72.5, "unit": "percent",
             "status": PARTIALLY_COMPARABLE, "detail": "d2"},
            {"source": "SYNTHETIC C", "value": 80.0, "unit": "percent",
             "status": NOT_COMPARABLE, "detail": "d3"},
        ])
        self.assertEqual([r["status"] for r in block["references"]], list(STATUSES))
        self.assertEqual([r["value"] for r in block["references"]], [70.0, 72.5, 80.0])
        for ref in block["references"]:
            self.assertEqual(
                set(ref), {"source", "value", "unit", "status", "detail"},
            )
            self.assertFalse(
                {"successes", "denominator", "rate_percent", "convention"} & set(ref)
            )

    def test_external_references_never_appear_in_rates(self):
        report = build_report([
            selection_block([{"label": "SYNTHETIC own rate", "rate": Rate(2, 4, "c")}]),
            external_block([{
                "source": "SYNTHETIC incomparable", "value": 80.0, "unit": "percent",
                "status": NOT_COMPARABLE, "detail": "cohort not reconstructable",
            }]),
        ])
        self.assertNotIn("rates", report["blocks"][1])
        rate_nodes = [n for n in _walk(report) if "successes" in n]
        self.assertEqual(len(rate_nodes), 1)
        self.assertEqual(rate_nodes[0]["successes"], 2)
        self.assertNotIn(80.0, [n.get("rate_percent") for n in rate_nodes])


class SyntheticReportTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.report = ex.build_synthetic_report(BUNDLE)
        cls.blocks = {b["kind"]: b for b in cls.report["blocks"]}

    def test_manifest_hashes_are_verified_by_frozen_bundle(self):
        bundle = FrozenBundle.open(BUNDLE)
        self.assertEqual(
            sorted(bundle.files),
            [
                "Protenix-v0_5_0.csv",
                "Protenix-v1.csv",
                "raw/Protenix-v1/interface_protein_protein_ost.csv",
            ],
        )
        meta = json.loads((HERE / "generated" / "synthetic-run-meta.json").read_text(encoding="utf-8"))
        self.assertTrue(meta["synthetic"])
        self.assertEqual(meta["input_sha256"], dict(sorted(bundle.files.items())))

    def test_tampered_copy_fails_hash_check(self):
        with tempfile.TemporaryDirectory() as tmp:
            copy_dir = Path(tmp) / "bundle"
            shutil.copytree(BUNDLE, copy_dir)
            target = copy_dir / "Protenix-v1.csv"
            target.write_text(
                target.read_text(encoding="utf-8") + "\n", encoding="utf-8"
            )
            with self.assertRaises(HashMismatchError):
                FrozenBundle.open(copy_dir)

    def test_selection_block_values_and_sensitivity_note(self):
        block = self.blocks["selection"]
        self.assertEqual(block["kind"], "selection")
        self.assertEqual(block["spread_pp"], 66.6667)
        self.assertIn("not a model ranking", block["note"])
        expect = {
            "SYNTHETIC rank (highest ranking_score)": (2, 3, 66.6667),
            "SYNTHETIC in-package oracle (min RMSD)": (3, 3, 100.0),
            "SYNTHETIC first valid row in file order": (1, 3, 33.3333),
        }
        self.assertEqual(set(block["rates"]), set(expect))
        for label, (succ, denom, pct) in expect.items():
            rate = block["rates"][label]
            self.assertEqual((rate["successes"], rate["denominator"]), (succ, denom))
            self.assertEqual(rate["rate_percent"], pct)
            self.assertEqual((rate["coverage"], rate["units"]), (3, 4))
            self.assertIn("SYNTHETIC", rate["convention"])

    def test_denominator_block_values_and_coverage(self):
        block = self.blocks["denominator"]
        self.assertEqual(block["kind"], "denominator")
        drop = block["rates"]["SYNTHETIC missing units excluded (drop-missing)"]
        fail = block["rates"]["SYNTHETIC missing units counted as failures"]
        self.assertEqual((drop["successes"], drop["denominator"]), (1, 2))
        self.assertEqual(drop["rate_percent"], 50.0)
        self.assertEqual((drop["coverage"], drop["units"]), (2, 3))
        self.assertEqual((fail["successes"], fail["denominator"]), (1, 3))
        self.assertEqual(fail["rate_percent"], 33.3333)
        self.assertEqual((fail["coverage"], fail["units"]), (2, 3))

    def test_cross_model_block_uses_common_units_only(self):
        block = self.blocks["cross_model"]
        self.assertEqual(block["common_units"], 3)
        self.assertEqual(block["unit"], "poses")
        self.assertIn("without a winner", block["note"])
        self.assertEqual(
            set(block["rates"]),
            {"SYNTHETIC Protenix-v1", "SYNTHETIC Protenix-v0.5.0"},
        )
        for rate in block["rates"].values():
            self.assertEqual((rate["successes"], rate["denominator"]), (1, 2))
            self.assertEqual(rate["rate_percent"], 50.0)
            self.assertEqual((rate["coverage"], rate["units"]), (2, 3))
            self.assertIn("common pose keys only", rate["convention"])
        bundle = FrozenBundle.open(BUNDLE)
        common = (
            rnp.pose_keys(bundle, "Protenix-v1.csv")
            & rnp.pose_keys(bundle, "Protenix-v0_5_0.csv")
        )
        self.assertEqual(len(common), 3)
        self.assertNotIn(("SYNTHETIC-T4", "4.Z"), common)
        full = rnp.summarize(bundle, "Protenix-v1.csv", "rank")
        self.assertEqual(full.scored, 3)  # T4 counted outside the common set
        restricted = rnp.summarize(
            bundle, "Protenix-v1.csv", "rank", only_keys=common,
        )
        self.assertEqual(restricted.scored, 2)

    def test_external_block_statuses_and_synthetic_label(self):
        refs = self.blocks["external"]["references"]
        self.assertEqual(
            [r["status"] for r in refs],
            [RECONCILED, PARTIALLY_COMPARABLE, NOT_COMPARABLE],
        )
        self.assertEqual([r["value"] for r in refs], [70.0, 72.5, 80.0])
        for ref in refs:
            self.assertTrue(ref["source"].startswith("SYNTHETIC"))

    def test_no_winner_or_leaderboard_language_leaks(self):
        blob = json.dumps(self.report, allow_nan=False).lower()
        for phrase in (
            "without a winner", "no winner", "not a leaderboard",
            "not a model ranking",
        ):
            blob = blob.replace(phrase, "")
        self.assertNotIn("winner", blob)
        self.assertNotIn("leaderboard", blob)
        for node in _walk(self.report):
            self.assertNotIn("winner", node)
            self.assertNotIn("best_model", node)
        html = render_html(self.report).lower()
        html = html.replace("without a winner", "").replace("no winner", "")
        self.assertNotIn("winner", html)
        self.assertNotIn("<th>rank</th>", html)

    def test_offline_example_outputs_are_byte_identical_across_runs(self):
        with tempfile.TemporaryDirectory() as tmp:
            a, b = Path(tmp) / "a", Path(tmp) / "b"
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(ex.main(["--out-dir", str(a)]), 0)
                self.assertEqual(ex.main(["--out-dir", str(b)]), 0)
            names = [
                "synthetic-report.json", "synthetic-report.html",
                "synthetic-run-meta.json", "edge-checks.json",
            ]
            for name in names:
                self.assertEqual(
                    (a / name).read_bytes(), (b / name).read_bytes(), name,
                )

    def test_committed_generated_artifacts_match_fresh_run(self):
        with tempfile.TemporaryDirectory() as tmp:
            fresh = Path(tmp) / "fresh"
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(ex.main(["--out-dir", str(fresh)]), 0)
            generated = HERE / "generated"
            for name in (
                "synthetic-report.json", "synthetic-report.html",
                "synthetic-run-meta.json", "edge-checks.json",
            ):
                self.assertTrue((generated / name).is_file(), name)
                self.assertEqual(
                    (generated / name).read_bytes(), (fresh / name).read_bytes(), name,
                )


class CliCompareTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.bundle = FrozenBundle.open(BUNDLE)

    def test_cli_compare_on_synthetic_bundle(self):
        with tempfile.TemporaryDirectory() as tmp:
            out_json = Path(tmp) / "report.json"
            out_html = Path(tmp) / "report.html"
            code, out, err = _silent_cli([
                "compare", str(BUNDLE),
                "--rnp-csv", "Protenix-v1.csv",
                "--rnp-csv2", "Protenix-v0_5_0.csv",
                "--rnp-label1", "SYNTHETIC-v1",
                "--rnp-label2", "SYNTHETIC-v0.5.0",
                "--fbr-family", "interface_protein_protein",
                "--fbr-model-dir", "Protenix-v1",
                "--json", str(out_json),
                "--html", str(out_html),
            ])
            self.assertEqual(code, 0, err)
            self.assertIn("no winner is declared", out)
            report = json.loads(out_json.read_text(encoding="utf-8"))
            self.assertEqual(
                [b["kind"] for b in report["blocks"]],
                ["selection", "cross_model", "denominator"],
            )
            cm = report["blocks"][1]
            self.assertEqual(cm["common_units"], 3)
            self.assertEqual(cm["unit"], "poses")
            self.assertEqual(
                [(r["successes"], r["denominator"]) for r in cm["rates"].values()],
                [(1, 2), (1, 2)],
            )
            den = report["blocks"][2]["rates"]
            self.assertEqual(
                [(r["successes"], r["denominator"], r["coverage"], r["units"])
                 for r in den.values()],
                [(1, 2, 2, 3), (1, 3, 2, 3)],
            )
            html = out_html.read_text(encoding="utf-8")
            self.assertNotIn("<th>rank</th>", html.lower())
            self.assertIn("common units: 3 (poses)", html)

    def test_cli_compare_without_inputs_is_an_error(self):
        code, out, err = _silent_cli(["compare", str(BUNDLE)])
        self.assertEqual(code, 2)
        self.assertIn("nothing to compare", err)
        self.assertEqual(out, "")

    def test_cli_compare_unknown_family_is_an_error(self):
        code, out, err = _silent_cli([
            "compare", str(BUNDLE),
            "--fbr-family", "interface_unknown",
        ])
        self.assertEqual(code, 2)
        self.assertIn("unknown family", err)


if __name__ == "__main__":
    unittest.main(verbosity=2)
