#!/usr/bin/env python3
"""Audit the FoldBench adapter-family inventory and target-queue boundary.

Reads only the checked-in foldbench source declarations and the extracted
frozen packages under ``local-frozen/extracted/``; writes a deterministic JSON
summary under ``.ri-evidence/family-queue-audit.json`` (no package file or
source file is modified).  Standard library only:

    python -I -B -X utf8 projects/foldbench/docs/protein-report/audit_families_and_queue.py

The script records two separate things:
1. What the frozen ``foldbench`` package and the adapter declarations actually
   contain (8 registered families = 5 interface + 3 monomer; 10 CSVs per model;
   9 upstream tasks include protein-peptide which is absent from the package).
2. Which parts of the historical target queue can be rebuilt from in-repo
   frozen files (unit keys, row grids, intersection subsets) and which cannot
   (per-target release dates / README 2023-01 and 2024-01 cohorts, the 51
   protein-peptide target identities, missing/excluded upstream targets).
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
FOLDBENCH_ROOT = HERE.parents[1]  # protein-report -> docs -> foldbench
SRC = FOLDBENCH_ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from foldbench.adapters import foldbench_raw as fbr  # noqa: E402
from foldbench.adapters import registry as adapter_registry  # noqa: E402

EXTRACTED = HERE / "local-frozen" / "extracted"
DEFAULT_OUT = HERE / ".ri-evidence" / "family-queue-audit.json"
MODELS = ("Protenix-v1", "Protenix-v0_5_0")

# Read-only upstream references checked on 2026-12-22.  Counts below are
# transcribed only from the public README target listing / paper abstract and
# Methods; they are not inferred from frozen package data.
SOURCES = {
    "upstream_readme": {
        "url": "https://raw.githubusercontent.com/BEAM-Labs/FoldBench/main/README.md",
        "checked": "2026-12-22",
        "task_listing": "9 families: 6 interface types + 3 monomer types",
        "leaderboard_cohorts": [
            "Results on targets released after 2023-01 (full set)",
            "Results on targets released after 2024-01",
        ],
    },
    "upstream_paper": {
        "doi": "10.1038/s41467-025-67127-3",
        "url": "https://www.nature.com/articles/s41467-025-67127-3",
        "checked": "2026-12-22",
        "abstract": "1522 biological assemblies spanning nine prediction tasks",
        "methods": (
            "PDB entries deposited after 2023-01-13 and before 2024-11-01; "
            "334 protein monomers, 15 RNA monomers, 14 DNA monomers; "
            "6 interface types incl. 51 protein-peptide interfaces"
        ),
    },
    "local_frozen_manifest": "local-frozen/manifest.json",
}

UPSTREAM_TASKS = [
    # task, kind, readme count, paper count, registered adapter family (None = absent)
    ("protein-protein", "interface", 279, 279, "interface_protein_protein"),
    ("antibody-antigen", "interface", 172, 172, "interface_antibody_antigen"),
    ("protein-ligand", "interface", 558, 558, "interface_protein_ligand"),
    ("protein-RNA", "interface", 70, 70, "interface_protein_rna"),
    ("protein-DNA", "interface", 330, 330, "interface_protein_dna"),
    ("protein-peptide", "interface", 51, 51, None),
    ("protein monomer", "monomer", 330, 334, "monomer_protein"),
    ("DNA monomer", "monomer", 14, 14, "monomer_dna"),
    ("RNA monomer", "monomer", 15, 15, "monomer_rna"),
]

DATE_COLUMN_RE = re.compile(r"date|release|deposit|year|month|time", re.I)


def _sha256_sorted(items) -> str:
    payload = "\n".join(sorted(str(item) for item in items)).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


def _is_number(text: str) -> bool:
    return text.strip().lower() not in ("", "nan", "inf", "-inf")


def _key_columns(family: str, header: list[str]) -> tuple[str, ...]:
    if family in fbr.INTERFACE_FAMILIES:
        if "interface_chain_id_1" in header:
            return ("pdb_id", "interface_chain_id_1", "interface_chain_id_2")
        return ("pdb_id", "native_chain_id_1", "native_chain_id_2")
    return ("pdb_id",)


def _read_header(path: Path) -> list[str]:
    with open(path, "r", encoding="utf-8-sig", newline="") as handle:
        return next(csv.reader(handle))


def _inspect_raw_csv(path: Path, family: str | None) -> dict:
    header = _read_header(path)
    key_cols = _key_columns(family or "monomer_unknown", header) if family else (
        ("pdb_id", "interface_chain_id_1", "interface_chain_id_2")
        if "interface_chain_id_1" in header
        else ("pdb_id", "native_chain_id_1", "native_chain_id_2")
        if "native_chain_id_1" in header
        else ("pdb_id",)
    )
    idx = {name: header.index(name) for name in header}
    key_idx = [idx[col] for col in key_cols]
    pdb_idx = idx["pdb_id"]
    seed_idx = idx.get("seed")
    sample_idx = idx.get("sample")
    dockq_idx = idx.get("dockq_score")

    keys: set[tuple] = set()
    pdbs: set[str] = set()
    seeds: set[str] = set()
    samples: set[str] = set()
    dockq_nonempty = 0
    rows = 0
    with open(path, "r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.reader(handle)
        next(reader)  # header
        for row in reader:
            rows += 1
            keys.add(tuple(row[i] for i in key_idx))
            pdbs.add(row[pdb_idx])
            if seed_idx is not None:
                seeds.add(row[seed_idx])
            if sample_idx is not None:
                samples.add(row[sample_idx])
            if dockq_idx is not None and _is_number(row[dockq_idx]):
                dockq_nonempty += 1
    return {
        "header": header,
        "key_columns": list(key_cols),
        "rows": rows,
        "unique_keys": len(keys),
        "unique_pdb_ids": len(pdbs),
        "rows_per_key": (rows // len(keys)) if keys else 0,
        "seeds": sorted(seeds, key=lambda x: (len(x), x)),
        "samples": sorted(samples, key=lambda x: (len(x), x)),
        "dockq_score_nonempty_rows": dockq_nonempty,
        "unique_keys_sha256": _sha256_sorted("|".join(key) for key in keys),
        "unique_pdb_ids_sha256": _sha256_sorted(pdbs),
        "_keys": keys,
        "_pdbs": pdbs,
    }


def _inspect_results_csv(path: Path) -> dict:
    header = _read_header(path)
    if "interface_Chai-1n_id_1" in header:
        key_cols = ("pdb_id", "interface_Chai-1n_id_1", "interface_Chai-1n_id_2")
    else:
        key_cols = ("pdb_id",)
    idx = {name: header.index(name) for name in header}
    key_idx = [idx[col] for col in key_cols]
    model_idx = idx["model"]
    pdb_idx = idx["pdb_id"]
    keys: set[tuple] = set()
    keys_by_model: dict[str, set[tuple]] = defaultdict(set)
    pdbs: set[str] = set()
    pdbs_by_model: dict[str, set[str]] = defaultdict(set)
    model_counts: Counter = Counter()
    rows = 0
    with open(path, "r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        assert reader.fieldnames is not None
        for row in reader:
            rows += 1
            model = row["model"]
            model_counts[model] += 1
            key = tuple(row[col] for col in key_cols)
            keys.add(key)
            keys_by_model[model].add(key)
            pdbs.add(row["pdb_id"])
            pdbs_by_model[model].add(row["pdb_id"])
    return {
        "header": header,
        "key_columns": list(key_cols),
        "rows": rows,
        "models": dict(sorted(model_counts.items())),
        "unique_pdb_ids": len(pdbs),
        "unique_keys": len(keys),
        "unique_pdb_ids_by_model": {
            model: len(values) for model, values in sorted(pdbs_by_model.items())
        },
        "unique_keys_by_model": {
            model: len(values) for model, values in sorted(keys_by_model.items())
        },
        "_keys": keys,
        "_pdbs": pdbs,
    }


def _inspect_runs_n_poses(path: Path) -> dict:
    header = _read_header(path)
    target_idx = header.index("target")
    targets: set[str] = set()
    pdb_prefixes: set[str] = set()
    rows = 0
    with open(path, "r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.reader(handle)
        next(reader)
        for row in reader:
            rows += 1
            target = row[target_idx]
            targets.add(target)
            pdb_prefixes.add(target.split("__", 1)[0])
    return {
        "header": header,
        "rows": rows,
        "unique_targets": len(targets),
        "unique_pdb_like_prefixes": len(pdb_prefixes),
        "_targets": targets,
        "_pdbs": pdb_prefixes,
    }


def _scan_date_headers(extracted: Path) -> dict:
    files = sorted(extracted.rglob("*.csv"))
    matches = []
    for path in files:
        header = _read_header(path)
        found = [col for col in header if DATE_COLUMN_RE.search(col)]
        if found:
            matches.append({
                "path": path.relative_to(extracted).as_posix(),
                "columns": found,
            })
    return {
        "csv_files_scanned": len(files),
        "date_like_columns_found": matches,
        "conclusion": (
            "no CSV header exposes a release/deposition date; cohort membership "
            "cannot be reconstructed from column data alone"
            if not matches else
            "date-like columns exist; inspect before drawing conclusions"
        ),
    }


def build_audit(extracted: Path = EXTRACTED) -> dict:
    if not extracted.is_dir():
        raise FileNotFoundError(f"missing extracted frozen packages: {extracted}")

    interface_families = list(fbr.INTERFACE_FAMILIES)
    monomer_families = list(fbr.MONOMER_FAMILIES)
    all_families = interface_families + monomer_families
    family_specs = {
        family: {
            "kind": "interface" if family in fbr.INTERFACE_FAMILIES else "monomer",
            "suffix": fbr.spec_for(family)["suffix"],
            "metric": fbr.spec_for(family)["metric"],
        }
        for family in all_families
    }

    manifest = json.loads((HERE / "local-frozen" / "manifest.json").read_text(encoding="utf-8"))
    fb_pkg = next(p for p in manifest["packages"] if p["package"] == "foldbench")

    model_inventory: dict[str, dict] = {}
    all_model_sets: dict[str, dict[str, set]] = {}
    all_model_pdbs: dict[str, dict[str, set]] = {}
    for model in MODELS:
        model_dir = extracted / "foldbench" / "raw" / model
        files = {}
        family_sets = {}
        family_pdbs = {}
        for path in sorted(model_dir.glob("*.csv")):
            matched_family = None
            for family, spec in family_specs.items():
                if path.name == f"{family}_{spec['suffix']}.csv":
                    matched_family = family
                    break
            stats = _inspect_raw_csv(path, matched_family)
            stats["family"] = matched_family
            stats["registered_family"] = matched_family is not None
            family_sets[matched_family or path.name] = stats.pop("_keys")
            family_pdbs[matched_family or path.name] = stats.pop("_pdbs")
            files[path.name] = stats
        all_model_sets[model] = family_sets
        all_model_pdbs[model] = family_pdbs
        registered_present = sorted(
            fam for fam in all_families
            if f"{fam}_{family_specs[fam]['suffix']}.csv" in files
        )
        extra_files = sorted(name for name, s in files.items() if not s["registered_family"])
        model_inventory[model] = {
            "csv_files": sorted(files),
            "csv_file_count": len(files),
            "registered_families_present": registered_present,
            "registered_family_count": len(registered_present),
            "extra_unregistered_files": extra_files,
            "files": files,
        }

    # Cross-model key-set equality and alternate DNA/RNA suffix comparisons.
    cross_model_keys: dict[str, dict] = {}
    alternate_files: dict[str, dict] = {}
    for family in all_families:
        a = all_model_sets["Protenix-v1"].get(family)
        b = all_model_sets["Protenix-v0_5_0"].get(family)
        cross_model_keys[family] = {
            "present_both_models": a is not None and b is not None,
            "identical_key_sets": a is not None and a == b,
            "key_count": len(a) if a is not None else None,
        }
    for model in MODELS:
        alternate_files[model] = {}
        for family in ("interface_protein_dna", "interface_protein_rna"):
            primary_name = f"{family}_{family_specs[family]['suffix']}.csv"
            alt_name = f"{family}_ost.csv"
            primary = model_inventory[model]["files"].get(primary_name)
            alt = model_inventory[model]["files"].get(alt_name)
            if primary is None or alt is None:
                continue
            p_keys = all_model_sets[model][family]
            a_keys = all_model_sets[model][alt_name]
            only_alt = sorted("|".join(k) for k in (a_keys - p_keys))
            only_primary = sorted("|".join(k) for k in (p_keys - a_keys))
            alternate_files[model][family] = {
                "primary_file": primary_name,
                "alternate_file": alt_name,
                "primary_unique_keys": len(p_keys),
                "alternate_unique_keys": len(a_keys),
                "same_key_set": p_keys == a_keys,
                "only_in_alternate_count": len(only_alt),
                "only_in_primary_count": len(only_primary),
                "only_in_alternate_keys": only_alt,
                "only_in_primary_keys": only_primary,
                "primary_dockq_score_nonempty_rows": primary["dockq_score_nonempty_rows"],
                "alternate_dockq_score_nonempty_rows": alt["dockq_score_nonempty_rows"],
            }

    # results/intersection_* tables: reconstructable target subsets.
    results: dict[str, dict] = {}
    result_sets: dict[str, dict[str, dict]] = {}
    for dirname in ("intersection_all", "intersection_af3"):
        result_sets[dirname] = {}
        results[dirname] = {}
        for path in sorted((extracted / "foldbench" / "results" / dirname).glob("*.csv")):
            stats = _inspect_results_csv(path)
            family = path.stem
            result_sets[dirname][family] = {
                "keys": stats.pop("_keys"),
                "pdbs": stats.pop("_pdbs"),
            }
            results[dirname][family] = stats
    intersection_relations = {}
    for family in sorted(results["intersection_all"]):
        all_set = result_sets["intersection_all"][family]
        af3_set = result_sets["intersection_af3"][family]
        intersection_relations[family] = {
            "all_pdb_subset_of_af3": all_set["pdbs"] <= af3_set["pdbs"],
            "all_keys_subset_of_af3": all_set["keys"] <= af3_set["keys"],
            "pdb_only_in_all": sorted(all_set["pdbs"] - af3_set["pdbs"]),
            "pdb_only_in_af3_count": len(af3_set["pdbs"] - all_set["pdbs"]),
        }

    # runs-n-poses target-string inventory (separate from FoldBench ligand keys).
    rnp = {}
    lig_pdbs = all_model_pdbs["Protenix-v1"]["interface_protein_ligand"]
    for path in sorted((extracted / "runs-n-poses").glob("*.csv")):
        stats = _inspect_runs_n_poses(path)
        target_pdbs = stats.pop("_pdbs")
        stats.pop("_targets")
        stats["overlap_pdb_prefix_with_foldbench_v1_ligand"] = len(target_pdbs & lig_pdbs)
        rnp[path.name] = stats

    # Header date scan over all extracted CSVs (FoldBench + runs-n-poses + PXM).
    header_scan = _scan_date_headers(extracted)

    # Reconstruction arithmetic (8 adapter families vs 9 upstream task types).
    v1_counts = {
        family: model_inventory["Protenix-v1"]["files"][
            f"{family}_{family_specs[family]['suffix']}.csv"
        ]["unique_keys"]
        for family in all_families
    }
    adapter_key_total = sum(v1_counts.values())
    paper_count_total = sum(task[3] for task in UPSTREAM_TASKS)
    dna_ost_only = alternate_files["Protenix-v1"]["interface_protein_dna"][
        "only_in_alternate_count"
    ]
    dna_ost_keys = alternate_files["Protenix-v1"]["interface_protein_dna"][
        "alternate_unique_keys"
    ]
    peptide = next(task for task in UPSTREAM_TASKS if task[0] == "protein-peptide")
    package_plus_ost_total = adapter_key_total + dna_ost_only

    # Presence of protein-peptide anywhere in the foldbench extracted tree.
    peptide_paths = sorted(
        p.relative_to(extracted).as_posix()
        for p in (extracted / "foldbench").rglob("*")
        if "peptide" in p.name.lower()
    )

    upstream_tasks = [
        {
            "task": task,
            "kind": kind,
            "readme_count": readme_count,
            "paper_count": paper_count,
            "registered_adapter_family": family,
            "present_in_frozen_package": bool(
                family and family in all_families
                and all_model_sets["Protenix-v1"].get(family)
            ),
            "frozen_adapter_unique_keys": v1_counts.get(family) if family else None,
        }
        for task, kind, readme_count, paper_count, family in UPSTREAM_TASKS
    ]

    audit = {
        "audit": "foldbench-d-family-and-target-queue",
        "inspection_date": "2026-12-22",
        "sources": SOURCES,
        "adapter_declarations": {
            "generic_registry_entries": sorted(adapter_registry.REGISTRY),
            "generic_registry_note": (
                "registry.REGISTRY contains only boltz-community636 and "
                "pxm-structure; foldbench_raw and runs_n_poses are module/CLI "
                "adapters and are not registry entries"
            ),
            "foldbench_raw_interface_families": interface_families,
            "foldbench_raw_monomer_families": monomer_families,
            "adapter_family_count": len(all_families),
            "family_specs": family_specs,
        },
        "upstream_tasks": upstream_tasks,
        "frozen_package": {
            "package": fb_pkg["package"],
            "tarball_sha256": fb_pkg["tarball_sha256"],
            "tarball_bytes": fb_pkg["tarball_bytes"],
            "model_inventory": model_inventory,
            "alternate_dna_rna_files": alternate_files,
            "cross_model_key_sets": cross_model_keys,
            "protein_peptide_paths_in_package": peptide_paths,
            "protein_monomer_readme_vs_paper": {
                "readme_count": 330,
                "paper_count": 334,
                "frozen_unique_pdb_ids_both_models": model_inventory[
                    "Protenix-v1"
                ]["files"]["monomer_protein_ost.csv"]["unique_pdb_ids"],
            },
        },
        "results_intersections": {
            "tables": results,
            "relations_all_vs_af3": intersection_relations,
            "selection_semantics": (
                "not defined in the frozen package or the fetched README; "
                "only the target sets and counts are reconstructable"
            ),
        },
        "runs_n_poses": rnp,
        "header_date_column_scan": header_scan,
        "reconstruction_summary": {
            "upstream_task_type_count": 9,
            "adapter_family_count": 8,
            "missing_task_family": "protein-peptide",
            "missing_task_family_upstream_count": peptide[2],
            "adapter_family_unique_key_total": adapter_key_total,
            "dna_ost_unique_keys": dna_ost_keys,
            "dna_dockqv2_unique_keys": v1_counts["interface_protein_dna"],
            "dna_ost_only_keys_without_dockqv2": dna_ost_only,
            "adapter_plus_dna_ost_keys": package_plus_ost_total,
            "upstream_paper_task_count_sum": paper_count_total,
            "paper_sum_minus_adapter_plus_dna_ost": paper_count_total - package_plus_ost_total,
            "arithmetic_note": (
                "1823 (paper task count sum, using 334 protein monomers) = "
                "1761 (8 adapter families) + 11 (DNA keys only in _ost, not "
                "_dockqv2) + 51 (protein-peptide, absent from package)"
            ),
        },
        "reconstructable_from_frozen_packages": [
            "per-family, per-model unit keys (interface triplets or monomer pdb_id), row counts and key hashes",
            "unique PDB ID sets per family/model and cross-model key-set equality",
            "seed/sample grid per file (20 seeds 101-120 x 5 samples = 100 rows per unit)",
            "results/intersection_all and results/intersection_af3 target sets, row counts, model labels and all-subset-of-af3 relation",
            "runs-n-poses target strings and PDB-like prefix inventory (a different, larger target universe than the 558 FoldBench ligand interfaces)",
            "observed presence of 8 adapter families (10 CSVs per model incl. 2 unregistered _ost DNA/RNA files) and absence of any protein-peptide file",
        ],
        "cannot_reconstruct": [
            {
                "item": "target release/deposition dates and membership in README 2023-01 / 2024-01 cohorts",
                "evidence": "no date/release/deposit columns in any of the scanned frozen CSV headers; package has no dates",
            },
            {
                "item": "identities/keys of the 51 protein-peptide targets",
                "evidence": "no protein-peptide CSV or target table in the package; README/paper provide only the count 51",
            },
            {
                "item": "upstream target master list, queue order, excluded targets or failed predictions absent from raw CSVs",
                "evidence": "package contains only present per-prediction rows; no manifest of attempted targets",
            },
            {
                "item": "why 11 DNA interfaces appear in _ost but not in _dockqv2",
                "evidence": "observed key difference only; no explanation or release metadata in package",
            },
            {
                "item": "why README lists 330 protein monomers while paper and package give 334",
                "evidence": "upstream README vs paper/package discrepancy; cannot resolve from frozen files",
            },
            {
                "item": "selection criterion/meaning of intersection_all vs intersection_af3",
                "evidence": "file names and target sets exist, but the criterion is not documented in the package or fetched README",
            },
            {
                "item": "upstream evaluation-run version / failed-prediction queue behind README leaderboard (issue #23)",
                "evidence": "not present in the frozen package; prior report already recorded as unverified documentation gap",
            },
        ],
    }
    return audit


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--extracted", type=Path, default=EXTRACTED)
    args = parser.parse_args(argv)
    audit = build_audit(args.extracted)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(
        json.dumps(audit, indent=2, sort_keys=True, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    summary = audit["reconstruction_summary"]
    print(
        f"adapter families: {audit['adapter_declarations']['adapter_family_count']} "
        f"(interface={len(audit['adapter_declarations']['foldbench_raw_interface_families'])}, "
        f"monomer={len(audit['adapter_declarations']['foldbench_raw_monomer_families'])})"
    )
    print(
        "frozen CSVs per model: "
        + ", ".join(
            f"{m}={audit['frozen_package']['model_inventory'][m]['csv_file_count']}"
            for m in MODELS
        )
    )
    print(f"missing upstream task family: {summary['missing_task_family']}")
    print(
        f"keys: adapter={summary['adapter_family_unique_key_total']} "
        f"adapter+DNA_ost={summary['adapter_plus_dna_ost_keys']} "
        f"paper_sum={summary['upstream_paper_task_count_sum']} "
        f"gap={summary['paper_sum_minus_adapter_plus_dna_ost']}"
    )
    print(
        f"date-like columns: {len(audit['header_date_column_scan']['date_like_columns_found'])} "
        f"in {audit['header_date_column_scan']['csv_files_scanned']} CSVs"
    )
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
