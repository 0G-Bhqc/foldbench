"""``foldbench`` command line: verify, rescore, report."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Sequence

from . import __version__
from .adapters import get
from .adapters.foldbench_raw import run_foldbench_raw
from .adapters.pxm_reconcile import run_pxm
from .adapters.runs_n_poses import run_runs_n_poses
from .compare import run_compare
from .data import FrozenBundle, write_manifest
from .report import run_report


def _cmd_verify(args: argparse.Namespace) -> int:
    bundle = FrozenBundle.open(args.bundle)
    records = get(args.adapter)(bundle)
    print(f"OK {len(records)} records from {len(bundle.files)} verified files")
    return 0


def _cmd_manifest(args: argparse.Namespace) -> int:
    print(json.dumps(write_manifest(args.dir, args.files), indent=2, sort_keys=True))
    return 0


def _bundle_sub(sub, name: str, help_text: str, fn) -> argparse.ArgumentParser:
    p = sub.add_parser(name, help=help_text)
    p.add_argument("bundle", type=Path)
    p.add_argument("--manifest", default="manifest.json")
    p.add_argument("--json", type=Path)
    p.set_defaults(fn=fn)
    return p


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="foldbench", description=__doc__)
    parser.add_argument("--version", action="version", version=__version__)
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser("verify", help="verify hashes and parse the bundle")
    p.add_argument("bundle", type=Path)
    p.add_argument("--adapter", default="boltz-community636")
    p.set_defaults(fn=_cmd_verify)

    p = sub.add_parser("report", help="rescore and emit a report")
    p.add_argument("bundle", type=Path)
    p.add_argument("--adapter", default="boltz-community636")
    p.add_argument("--identity", type=Path)
    p.add_argument("--json", type=Path)
    p.add_argument("--html", type=Path)
    p.add_argument("--bootstrap", action="store_true")
    p.add_argument("--iterations", type=int, default=2000)
    p.add_argument("--seed", type=int, default=20261130)
    p.set_defaults(fn=lambda a: run_report(
        a.bundle, adapter=a.adapter, identity=a.identity, json_out=a.json,
        html_out=a.html, bootstrap=a.bootstrap, iterations=a.iterations, seed=a.seed))

    p = sub.add_parser("manifest", help="pin files with SHA-256")
    p.add_argument("dir", type=Path)
    p.add_argument("files", nargs="+")
    p.set_defaults(fn=_cmd_manifest)

    p = _bundle_sub(sub, "pxm", "rescore PXMeter structure tracks", lambda a: run_pxm(
        a.bundle, manifest=a.manifest, track=a.track, details=a.details,
        results=a.results, models=a.models, rankers=a.rankers, json_out=a.json))
    p.add_argument("--track", choices=["rmsd", "dockq", "lddt", "all"], default="rmsd")
    p.add_argument("--details", default="RMSD_details.csv")
    p.add_argument("--results", default="RMSD_results.csv")
    p.add_argument("--models", nargs="*")
    p.add_argument("--rankers", nargs="*")

    p = _bundle_sub(sub, "foldbench-raw", "rescore FoldBench raw CSVs", lambda a: run_foldbench_raw(
        a.bundle, manifest=a.manifest, model_dir=a.model_dir, ranker=a.ranker, json_out=a.json))
    p.add_argument("--model-dir", default="Protenix-v1")
    p.add_argument("--ranker", choices=["rank", "best_max", "best_min"], default="rank")

    p = _bundle_sub(sub, "runs-n-poses", "summarize runs-n-poses metrics", lambda a: run_runs_n_poses(
        a.bundle, manifest=a.manifest, csv_name=a.csv, json_out=a.json))
    p.add_argument("--csv", default="Protenix-v1.csv")

    p = _bundle_sub(sub, "compare", "build the convention-comparison report", lambda a: run_compare(
        a.bundle, manifest=a.manifest, rnp_csv=a.rnp_csv, rnp_csv2=a.rnp_csv2,
        rnp_label1=a.rnp_label1, rnp_label2=a.rnp_label2, fbr_family=a.fbr_family,
        fbr_model_dir=a.fbr_model_dir, ext_readme=a.ext_readme, json_out=a.json, html_out=a.html))
    for flag in ("--rnp-csv", "--rnp-csv2", "--rnp-label1", "--rnp-label2", "--fbr-family"):
        p.add_argument(flag, default=None)
    p.add_argument("--fbr-model-dir", default="Protenix-v1")
    p.add_argument("--ext-readme", type=float, default=None)
    p.add_argument("--html", type=Path)
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        return args.fn(args)
    except (ValueError, KeyError, FileNotFoundError) as exc:
        print(f"foldbench: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
