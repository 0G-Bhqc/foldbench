"""Audit FoldBench adapter-family inventory and target-queue boundaries."""

from __future__ import annotations

import csv
import hashlib
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

from .adapters import foldbench_raw as fbr
from .adapters import registry as adapter_registry

MODELS = ("Protenix-v1", "Protenix-v0_5_0")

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
    return hashlib.sha256("\n".join(sorted(str(x) for x in items)).encode("utf-8")).hexdigest()


def _is_number(text: str) -> bool:
    return text.strip().lower() not in ("", "nan", "inf", "-inf")


def _read_header(path: Path) -> list[str]:
    with open(path, "r", encoding="utf-8-sig", newline="") as handle:
        return next(csv.reader(handle))


def _key_columns(family: str | None, header: list[str]) -> tuple[str, ...]:
    if family and family not in fbr.INTERFACE_FAMILIES:
        return ("pdb_id",)
    for c1, c2 in (
        ("interface_chain_id_1", "interface_chain_id_2"),
        ("native_chain_id_1", "native_chain_id_2"),
    ):
        if c1 in header:
            return ("pdb_id", c1, c2)
    return ("pdb_id",)


def inspect_raw_csv(path: Path, family: str | None) -> dict:
    """Summarize unit keys, seed/sample grid, and DockQ occupancy for one CSV."""
    header = _read_header(path)
    key_cols = _key_columns(family, header)
    idx = {name: header.index(name) for name in header}
    key_idx = [idx[col] for col in key_cols]
    pdb_i, seed_i, sample_i, dockq_i = idx["pdb_id"], idx.get("seed"), idx.get("sample"), idx.get("dockq_score")
    keys, pdbs, seeds, samples = set(), set(), set(), set()
    dockq_nonempty = rows = 0
    with open(path, "r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.reader(handle)
        next(reader)
        for row in reader:
            rows += 1
            keys.add(tuple(row[i] for i in key_idx))
            pdbs.add(row[pdb_i])
            if seed_i is not None:
                seeds.add(row[seed_i])
            if sample_i is not None:
                samples.add(row[sample_i])
            if dockq_i is not None and _is_number(row[dockq_i]):
                dockq_nonempty += 1
    sort_num = lambda x: (len(x), x)
    return {
        "header": header, "key_columns": list(key_cols), "rows": rows,
        "unique_keys": len(keys), "unique_pdb_ids": len(pdbs),
        "rows_per_key": (rows // len(keys)) if keys else 0,
        "seeds": sorted(seeds, key=sort_num), "samples": sorted(samples, key=sort_num),
        "dockq_score_nonempty_rows": dockq_nonempty,
        "unique_keys_sha256": _sha256_sorted("|".join(k) for k in keys),
        "unique_pdb_ids_sha256": _sha256_sorted(pdbs),
        "_keys": keys, "_pdbs": pdbs,
    }


def _inspect_results_csv(path: Path) -> dict:
    header = _read_header(path)
    key_cols = (
        ("pdb_id", "interface_Chai-1n_id_1", "interface_Chai-1n_id_2")
        if "interface_Chai-1n_id_1" in header else ("pdb_id",)
    )
    keys, pdbs = set(), set()
    keys_by_model: dict[str, set[tuple]] = defaultdict(set)
    pdbs_by_model: dict[str, set[str]] = defaultdict(set)
    model_counts: Counter = Counter()
    rows = 0
    with open(path, "r", encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle):
            rows += 1
            model = row["model"]
            model_counts[model] += 1
            key = tuple(row[col] for col in key_cols)
            keys.add(key); keys_by_model[model].add(key)
            pdbs.add(row["pdb_id"]); pdbs_by_model[model].add(row["pdb_id"])
    return {
        "header": header, "key_columns": list(key_cols), "rows": rows,
        "models": dict(sorted(model_counts.items())),
        "unique_pdb_ids": len(pdbs), "unique_keys": len(keys),
        "unique_pdb_ids_by_model": {m: len(v) for m, v in sorted(pdbs_by_model.items())},
        "unique_keys_by_model": {m: len(v) for m, v in sorted(keys_by_model.items())},
        "_keys": keys, "_pdbs": pdbs,
    }


def _inspect_runs_n_poses(path: Path) -> dict:
    target_idx = _read_header(path).index("target")
    targets, pdb_prefixes = set(), set()
    rows = 0
    with open(path, "r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.reader(handle)
        header = next(reader)
        for row in reader:
            rows += 1
            target = row[target_idx]
            targets.add(target)
            pdb_prefixes.add(target.split("__", 1)[0])
    return {
        "header": header, "rows": rows, "unique_targets": len(targets),
        "unique_pdb_like_prefixes": len(pdb_prefixes),
        "_targets": targets, "_pdbs": pdb_prefixes,
    }


def scan_date_headers(extracted: Path) -> dict:
    """Scan all CSV headers under ``extracted`` for date/release columns."""
    files = sorted(extracted.rglob("*.csv"))
    matches = [
        {"path": p.relative_to(extracted).as_posix(), "columns": found}
        for p in files
        if (found := [col for col in _read_header(p) if DATE_COLUMN_RE.search(col)])
    ]
    return {
        "csv_files_scanned": len(files),
        "date_like_columns_found": matches,
        "conclusion": (
            "no CSV header exposes a release/deposition date; cohort membership "
            "cannot be reconstructed from column data alone"
            if not matches else "date-like columns exist; inspect before drawing conclusions"
        ),
    }


def build_audit(extracted: Path, manifest_path: Path | None = None) -> dict:
    """Build the read-only family-inventory and target-queue boundary audit."""
    extracted = Path(extracted)
    if not extracted.is_dir():
        raise FileNotFoundError(f"missing extracted frozen packages: {extracted}")
    manifest_file = Path(manifest_path) if manifest_path else extracted.parent / "manifest.json"
    fb_pkg = next(p for p in json.loads(manifest_file.read_text(encoding="utf-8"))["packages"] if p["package"] == "foldbench")
    interface_families, monomer_families = list(fbr.INTERFACE_FAMILIES), list(fbr.MONOMER_FAMILIES)
    all_families = interface_families + monomer_families
    family_specs = {
        fam: {"kind": "interface" if fam in fbr.INTERFACE_FAMILIES else "monomer",
              "suffix": fbr.spec_for(fam)["suffix"], "metric": fbr.spec_for(fam)["metric"]}
        for fam in all_families
    }

    model_inventory: dict[str, dict] = {}
    all_model_sets: dict[str, dict[str, set]] = {}
    all_model_pdbs: dict[str, dict[str, set]] = {}
    for model in MODELS:
        files, family_sets, family_pdbs = {}, {}, {}
        for path in sorted((extracted / "foldbench" / "raw" / model).glob("*.csv")):
            matched = next(
                (f for f, sp in family_specs.items() if path.name == f"{f}_{sp['suffix']}.csv"),
                None,
            )
            stats = inspect_raw_csv(path, matched)
            stats.update(family=matched, registered_family=matched is not None)
            family_sets[matched or path.name] = stats.pop("_keys")
            family_pdbs[matched or path.name] = stats.pop("_pdbs")
            files[path.name] = stats
        all_model_sets[model], all_model_pdbs[model] = family_sets, family_pdbs
        registered = sorted(f for f in all_families if f"{f}_{family_specs[f]['suffix']}.csv" in files)
        model_inventory[model] = {
            "csv_files": sorted(files), "csv_file_count": len(files),
            "registered_families_present": registered, "registered_family_count": len(registered),
            "extra_unregistered_files": sorted(n for n, s in files.items() if not s["registered_family"]),
            "files": files,
        }

    cross_model_keys = {
        fam: {
            "present_both_models": (a := all_model_sets["Protenix-v1"].get(fam)) is not None
            and (b := all_model_sets["Protenix-v0_5_0"].get(fam)) is not None,
            "identical_key_sets": a is not None and a == b,
            "key_count": len(a) if a is not None else None,
        }
        for fam in all_families
    }
    alternate_files: dict[str, dict] = {}
    for model in MODELS:
        alternate_files[model] = {}
        for fam in ("interface_protein_dna", "interface_protein_rna"):
            p_name, a_name = f"{fam}_{family_specs[fam]['suffix']}.csv", f"{fam}_ost.csv"
            primary = model_inventory[model]["files"].get(p_name)
            alt = model_inventory[model]["files"].get(a_name)
            if primary is None or alt is None:
                continue
            p_keys, a_keys = all_model_sets[model][fam], all_model_sets[model][a_name]
            only_alt = sorted("|".join(k) for k in (a_keys - p_keys))
            only_primary = sorted("|".join(k) for k in (p_keys - a_keys))
            alternate_files[model][fam] = {
                "primary_file": p_name, "alternate_file": a_name,
                "primary_unique_keys": len(p_keys), "alternate_unique_keys": len(a_keys),
                "same_key_set": p_keys == a_keys,
                "only_in_alternate_count": len(only_alt), "only_in_primary_count": len(only_primary),
                "only_in_alternate_keys": only_alt, "only_in_primary_keys": only_primary,
                "primary_dockq_score_nonempty_rows": primary["dockq_score_nonempty_rows"],
                "alternate_dockq_score_nonempty_rows": alt["dockq_score_nonempty_rows"],
            }

    results: dict[str, dict] = {}
    result_sets: dict[str, dict[str, dict]] = {}
    for dirname in ("intersection_all", "intersection_af3"):
        results[dirname], result_sets[dirname] = {}, {}
        for path in sorted((extracted / "foldbench" / "results" / dirname).glob("*.csv")):
            stats = _inspect_results_csv(path)
            result_sets[dirname][path.stem] = {"keys": stats.pop("_keys"), "pdbs": stats.pop("_pdbs")}
            results[dirname][path.stem] = stats
    relations = {
        fam: {
            "all_pdb_subset_of_af3": result_sets["intersection_all"][fam]["pdbs"] <= result_sets["intersection_af3"][fam]["pdbs"],
            "all_keys_subset_of_af3": result_sets["intersection_all"][fam]["keys"] <= result_sets["intersection_af3"][fam]["keys"],
            "pdb_only_in_all": sorted(result_sets["intersection_all"][fam]["pdbs"] - result_sets["intersection_af3"][fam]["pdbs"]),
            "pdb_only_in_af3_count": len(result_sets["intersection_af3"][fam]["pdbs"] - result_sets["intersection_all"][fam]["pdbs"]),
        }
        for fam in sorted(results["intersection_all"])
    }

    rnp = {}
    lig_pdbs = all_model_pdbs["Protenix-v1"]["interface_protein_ligand"]
    for path in sorted((extracted / "runs-n-poses").glob("*.csv")):
        stats = _inspect_runs_n_poses(path)
        target_pdbs = stats.pop("_pdbs")
        stats.pop("_targets")
        stats["overlap_pdb_prefix_with_foldbench_v1_ligand"] = len(target_pdbs & lig_pdbs)
        rnp[path.name] = stats

    v1_counts = {
        fam: model_inventory["Protenix-v1"]["files"][f"{fam}_{family_specs[fam]['suffix']}.csv"]["unique_keys"]
        for fam in all_families
    }
    adapter_key_total = sum(v1_counts.values())
    paper_count_total = sum(task[3] for task in UPSTREAM_TASKS)
    dna_ost_only = alternate_files["Protenix-v1"]["interface_protein_dna"]["only_in_alternate_count"]
    dna_ost_keys = alternate_files["Protenix-v1"]["interface_protein_dna"]["alternate_unique_keys"]
    package_plus_ost_total = adapter_key_total + dna_ost_only
    peptide = next(task for task in UPSTREAM_TASKS if task[0] == "protein-peptide")
    peptide_paths = sorted(
        p.relative_to(extracted).as_posix()
        for p in (extracted / "foldbench").rglob("*") if "peptide" in p.name.lower()
    )

    return {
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
        "upstream_tasks": [
            {
                "task": task, "kind": kind, "readme_count": r_cnt, "paper_count": p_cnt,
                "registered_adapter_family": fam,
                "present_in_frozen_package": bool(fam and fam in all_families and all_model_sets["Protenix-v1"].get(fam)),
                "frozen_adapter_unique_keys": v1_counts.get(fam) if fam else None,
            }
            for task, kind, r_cnt, p_cnt, fam in UPSTREAM_TASKS
        ],
        "frozen_package": {
            "package": fb_pkg["package"], "tarball_sha256": fb_pkg["tarball_sha256"],
            "tarball_bytes": fb_pkg["tarball_bytes"], "model_inventory": model_inventory,
            "alternate_dna_rna_files": alternate_files, "cross_model_key_sets": cross_model_keys,
            "protein_peptide_paths_in_package": peptide_paths,
            "protein_monomer_readme_vs_paper": {
                "readme_count": 330, "paper_count": 334,
                "frozen_unique_pdb_ids_both_models": model_inventory["Protenix-v1"]["files"]["monomer_protein_ost.csv"]["unique_pdb_ids"],
            },
        },
        "results_intersections": {
            "tables": results, "relations_all_vs_af3": relations,
            "selection_semantics": "not defined in the frozen package or the fetched README; only the target sets and counts are reconstructable",
        },
        "runs_n_poses": rnp,
        "header_date_column_scan": scan_date_headers(extracted),
        "reconstruction_summary": {
            "upstream_task_type_count": 9, "adapter_family_count": 8,
            "missing_task_family": "protein-peptide", "missing_task_family_upstream_count": peptide[2],
            "adapter_family_unique_key_total": adapter_key_total, "dna_ost_unique_keys": dna_ost_keys,
            "dna_dockqv2_unique_keys": v1_counts["interface_protein_dna"],
            "dna_ost_only_keys_without_dockqv2": dna_ost_only,
            "adapter_plus_dna_ost_keys": package_plus_ost_total,
            "upstream_paper_task_count_sum": paper_count_total,
            "paper_sum_minus_adapter_plus_dna_ost": paper_count_total - package_plus_ost_total,
            "arithmetic_note": "1823 (paper task count sum, using 334 protein monomers) = 1761 (8 adapter families) + 11 (DNA keys only in _ost, not _dockqv2) + 51 (protein-peptide, absent from package)",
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
            {"item": "target release/deposition dates and membership in README 2023-01 / 2024-01 cohorts", "evidence": "no date/release/deposit columns in any of the scanned frozen CSV headers; package has no dates"},
            {"item": "identities/keys of the 51 protein-peptide targets", "evidence": "no protein-peptide CSV or target table in the package; README/paper provide only the count 51"},
            {"item": "upstream target master list, queue order, excluded targets or failed predictions absent from raw CSVs", "evidence": "package contains only present per-prediction rows; no manifest of attempted targets"},
            {"item": "why 11 DNA interfaces appear in _ost but not in _dockqv2", "evidence": "observed key difference only; no explanation or release metadata in package"},
            {"item": "why README lists 330 protein monomers while paper and package give 334", "evidence": "upstream README vs paper/package discrepancy; cannot resolve from frozen files"},
            {"item": "selection criterion/meaning of intersection_all vs intersection_af3", "evidence": "file names and target sets exist, but the criterion is not documented in the package or fetched README"},
            {"item": "upstream evaluation-run version / failed-prediction queue behind README leaderboard (issue #23)", "evidence": "not present in the frozen package; prior report already recorded as unverified documentation gap"},
        ],
    }


def write_audit_json(extracted: Path, out_path: Path, manifest_path: Path | None = None) -> dict:
    """Run ``build_audit`` and persist deterministic sorted JSON to ``out_path``."""
    audit = build_audit(extracted, manifest_path=manifest_path)
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(audit, indent=2, sort_keys=True, ensure_ascii=False) + "\n", encoding="utf-8")
    return audit
