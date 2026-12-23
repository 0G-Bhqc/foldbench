#!/usr/bin/env python3
"""Offline checks for the FoldBench family inventory and target-queue boundary.

Standard-library ``unittest`` only; reads the checked-in extracted frozen
packages under ``local-frozen/extracted/`` (read-only) and never writes outside
a temporary directory:

    python -I -B -X utf8 projects/foldbench/docs/protein-report/test_family_queue_audit.py
"""

from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
FOLDBENCH_ROOT = HERE.parents[1]
for _path in (str(FOLDBENCH_ROOT / "src"), str(HERE)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

import audit_families_and_queue as audit_mod  # noqa: E402
from foldbench.adapters import foldbench_raw as fbr  # noqa: E402
from foldbench.common import AdapterError  # noqa: E402
from foldbench.data import FrozenBundle  # noqa: E402

EXTRACTED = HERE / "local-frozen" / "extracted"
AUDIT_JSON = HERE / ".ri-evidence" / "family-queue-audit.json"
AUDIT_NOTE = HERE / "family-and-target-queue-audit.md"

EXPECTED_INTERFACE = [
    "interface_protein_protein",
    "interface_antibody_antigen",
    "interface_protein_dna",
    "interface_protein_rna",
    "interface_protein_ligand",
]
EXPECTED_MONOMER = ["monomer_protein", "monomer_dna", "monomer_rna"]
EXPECTED_COUNTS_V1 = {
    "interface_protein_protein": 279,
    "interface_antibody_antigen": 172,
    "interface_protein_ligand": 558,
    "interface_protein_rna": 70,
    "interface_protein_dna": 319,
    "monomer_protein": 334,
    "monomer_dna": 14,
    "monomer_rna": 15,
}
EXPECTED_DNA_OST_ONLY = [
    "7uyn-assembly1|A|B",
    "7uyn-assembly1|A|C",
    "7uyo-assembly1|A|C",
    "7uyp-assembly1|A|B",
    "7uyp-assembly1|A|C",
    "8cs0-assembly1|A|B",
    "8cs0-assembly1|A|C",
    "8pw0-assembly1|A|B",
    "8q43-assembly1|A|C",
    "8rpx-assembly1|A|F",
    "8sv3-assembly1|A|D",
]


class AdapterDeclarationTests(unittest.TestCase):
    def test_eight_adapter_families_declared(self):
        self.assertEqual(list(fbr.INTERFACE_FAMILIES), EXPECTED_INTERFACE)
        self.assertEqual(list(fbr.MONOMER_FAMILIES), EXPECTED_MONOMER)
        self.assertEqual(
            len(fbr.INTERFACE_FAMILIES) + len(fbr.MONOMER_FAMILIES), 8,
        )

    def test_protein_peptide_is_not_a_registered_family(self):
        with self.assertRaisesRegex(AdapterError, "unknown family"):
            fbr.spec_for("interface_protein_peptide")
        self.assertNotIn("interface_protein_peptide", fbr.INTERFACE_FAMILIES)

    def test_registry_entries_are_not_the_foldbench_raw_families(self):
        import foldbench.adapters.registry as registry

        self.assertEqual(
            sorted(registry.REGISTRY), ["boltz-community636", "pxm-structure"],
        )
        self.assertNotIn("foldbench-raw", registry.REGISTRY)
        self.assertNotIn("runs-n-poses", registry.REGISTRY)

    @unittest.skipUnless((EXTRACTED / "foldbench").is_dir(), "local-frozen absent")
    def test_summarize_model_reports_exactly_eight_families(self):
        bundle = FrozenBundle.open(EXTRACTED / "foldbench")
        for model in ("Protenix-v1", "Protenix-v0_5_0"):
            out = fbr.summarize_model(bundle, model)
            self.assertEqual(
                sorted(out["families"]),
                sorted(EXPECTED_INTERFACE + EXPECTED_MONOMER),
                model,
            )
            self.assertNotIn("interface_protein_peptide", out["families"])


@unittest.skipUnless(EXTRACTED.is_dir(), "local-frozen absent")
class FrozenInventoryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.audit = audit_mod.build_audit(EXTRACTED)
        cls.committed = json.loads(AUDIT_JSON.read_text(encoding="utf-8"))

    def test_audit_json_matches_fresh_computation(self):
        self.assertEqual(self.audit, self.committed)

    def test_ten_csvs_per_model_and_eight_registered(self):
        for model in ("Protenix-v1", "Protenix-v0_5_0"):
            inv = self.audit["frozen_package"]["model_inventory"][model]
            self.assertEqual(inv["csv_file_count"], 10, model)
            self.assertEqual(inv["registered_family_count"], 8, model)
            self.assertEqual(
                inv["extra_unregistered_files"],
                [
                    "interface_protein_dna_ost.csv",
                    "interface_protein_rna_ost.csv",
                ],
            )
        self.assertTrue(self.audit["frozen_package"]["cross_model_key_sets"])

    def test_pinned_family_key_counts_and_row_grid(self):
        files = self.audit["frozen_package"]["model_inventory"]["Protenix-v1"]["files"]
        suffix = {
            "interface_protein_protein": "ost",
            "interface_antibody_antigen": "ost",
            "interface_protein_ligand": "ost",
            "interface_protein_rna": "dockqv2",
            "interface_protein_dna": "dockqv2",
            "monomer_protein": "ost",
            "monomer_dna": "ost",
            "monomer_rna": "ost",
        }
        for family, count in EXPECTED_COUNTS_V1.items():
            stats = files[f"{family}_{suffix[family]}.csv"]
            self.assertEqual(stats["family"], family)
            self.assertTrue(stats["registered_family"])
            self.assertEqual(stats["unique_keys"], count, family)
            self.assertEqual(stats["rows_per_key"], 100, family)
            self.assertEqual(len(stats["seeds"]), 20, family)
            self.assertEqual(stats["samples"], ["0", "1", "2", "3", "4"], family)
        for family, cross in self.audit["frozen_package"]["cross_model_key_sets"].items():
            self.assertTrue(cross["identical_key_sets"], family)

    def test_dna_ost_vs_dockqv2_and_rna_ost_files(self):
        alt = self.audit["frozen_package"]["alternate_dna_rna_files"]
        for model in ("Protenix-v1", "Protenix-v0_5_0"):
            dna = alt[model]["interface_protein_dna"]
            self.assertEqual(dna["primary_unique_keys"], 319)
            self.assertEqual(dna["alternate_unique_keys"], 330)
            self.assertFalse(dna["same_key_set"])
            self.assertEqual(dna["only_in_alternate_count"], 11)
            self.assertEqual(dna["only_in_alternate_keys"], EXPECTED_DNA_OST_ONLY)
            self.assertEqual(dna["only_in_primary_count"], 0)
            rna = alt[model]["interface_protein_rna"]
            self.assertTrue(rna["same_key_set"])
            self.assertEqual(rna["primary_unique_keys"], 70)
        v1 = alt["Protenix-v1"]
        v05 = alt["Protenix-v0_5_0"]
        self.assertEqual(v1["interface_protein_dna"]["alternate_dockq_score_nonempty_rows"], 0)
        self.assertEqual(v1["interface_protein_rna"]["alternate_dockq_score_nonempty_rows"], 0)
        self.assertEqual(v05["interface_protein_dna"]["alternate_dockq_score_nonempty_rows"], 955)
        self.assertEqual(v05["interface_protein_rna"]["alternate_dockq_score_nonempty_rows"], 418)

    def test_nine_upstream_tasks_versus_eight_adapter_families(self):
        tasks = {t["task"]: t for t in self.audit["upstream_tasks"]}
        self.assertEqual(len(tasks), 9)
        self.assertEqual(tasks["protein-peptide"]["readme_count"], 51)
        self.assertEqual(tasks["protein-peptide"]["paper_count"], 51)
        self.assertFalse(tasks["protein-peptide"]["present_in_frozen_package"])
        self.assertIsNone(tasks["protein-peptide"]["frozen_adapter_unique_keys"])
        self.assertEqual(tasks["protein monomer"]["readme_count"], 330)
        self.assertEqual(tasks["protein monomer"]["paper_count"], 334)
        self.assertEqual(tasks["protein monomer"]["frozen_adapter_unique_keys"], 334)
        self.assertEqual(
            self.audit["frozen_package"]["protein_peptide_paths_in_package"], [],
        )
        summary = self.audit["reconstruction_summary"]
        self.assertEqual(summary["adapter_family_count"], 8)
        self.assertEqual(summary["upstream_task_type_count"], 9)
        self.assertEqual(summary["adapter_family_unique_key_total"], 1761)
        self.assertEqual(summary["adapter_plus_dna_ost_keys"], 1772)
        self.assertEqual(summary["upstream_paper_task_count_sum"], 1823)
        self.assertEqual(summary["paper_sum_minus_adapter_plus_dna_ost"], 51)

    def test_intersection_tables_and_containment(self):
        for dirname in ("intersection_all", "intersection_af3"):
            tables = self.audit["results_intersections"]["tables"][dirname]
            self.assertEqual(len(tables), 8)
            for family, stats in tables.items():
                self.assertEqual(set(stats["models"]), {"Protenix-v1", "Protenix-v0.5.0"}, family)
        for family, rel in self.audit["results_intersections"]["relations_all_vs_af3"].items():
            self.assertTrue(rel["all_pdb_subset_of_af3"], family)
            self.assertTrue(rel["all_keys_subset_of_af3"], family)
            self.assertEqual(rel["pdb_only_in_all"], [], family)

    def test_date_columns_absent_and_cannot_reconstruct_queue(self):
        scan = self.audit["header_date_column_scan"]
        self.assertEqual(scan["csv_files_scanned"], 84)
        self.assertEqual(scan["date_like_columns_found"], [])
        items = " ".join(item["item"] for item in self.audit["cannot_reconstruct"])
        for needle in (
            "release/deposition dates", "protein-peptide",
            "intersection_all", "evaluation-run version",
        ):
            self.assertIn(needle, items)
        self.assertIn(
            "different, larger target universe",
            " ".join(self.audit["reconstructable_from_frozen_packages"]),
        )
        rnp = self.audit["runs_n_poses"]
        self.assertTrue(
            all(v["overlap_pdb_prefix_with_foldbench_v1_ligand"] == 0
                for v in rnp.values())
        )

    def test_audit_script_output_is_deterministic(self):
        import contextlib
        import io

        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "audit.json"
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(audit_mod.main(["--out", str(out)]), 0)
            self.assertEqual(
                out.read_bytes(), AUDIT_JSON.read_bytes(),
            )


@unittest.skipUnless(EXTRACTED.is_dir(), "local-frozen absent")
class AuditNoteTests(unittest.TestCase):
    def test_note_marks_documentation_gaps_without_fabricating_ids(self):
        text = AUDIT_NOTE.read_text(encoding="utf-8")
        self.assertIn("Protein–Peptide", text)
        self.assertIn("资料缺口", text)
        self.assertIn("319", text)
        self.assertIn("330", text)
        self.assertIn("1823", text)
        for pdb in ("7uyn", "7uyo", "7uyp", "8cs0", "8pw0", "8q43", "8rpx", "8sv3"):
            self.assertIn(pdb, text)


if __name__ == "__main__":
    unittest.main(verbosity=2)
