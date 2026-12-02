"""Frozen-dataset loading with SHA-256 verification.

A foldbench "dataset bundle" is a directory of files, each recorded in a
manifest with its SHA-256.  Loading verifies hashes before parsing so a report
can name the exact frozen inputs it consumed.  Nothing here downloads
anything; obtaining the files is the user's step and is documented per
dataset.
"""

from __future__ import annotations

import csv
import hashlib
import io
import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Mapping

DEFAULT_MANIFEST = "manifest.json"


class HashMismatchError(ValueError):
    def __init__(self, name: str, expected: str, actual: str):
        super().__init__(
            f"SHA-256 mismatch for {name}: expected {expected}, got {actual}"
        )
        self.name = name


@dataclass(frozen=True)
class FrozenBundle:
    """Verified frozen inputs plus the manifest that pinned them."""

    root: Path
    files: Mapping[str, str]  # name -> sha256

    @classmethod
    def open(cls, root: Path | str, manifest: str = DEFAULT_MANIFEST) -> "FrozenBundle":
        root = Path(root)
        manifest_path = root / manifest
        files = json.loads(manifest_path.read_text(encoding="utf-8"))["files"]
        for name, digest in files.items():
            path = root / name
            if not path.is_file():
                raise FileNotFoundError(f"frozen input missing: {path}")
            actual = sha256_file(path)
            if actual != digest:
                raise HashMismatchError(name, digest, actual)
        return cls(root=root, files=dict(files))

    def bytes(self, name: str) -> bytes:
        return (self.root / name).read_bytes()

    def csv_rows(self, name: str) -> list[dict[str, str]]:
        text = self.bytes(name).decode("utf-8-sig")
        return list(csv.DictReader(io.StringIO(text)))

    def json(self, name: str) -> Any:
        return json.loads(self.bytes(name).decode("utf-8-sig"))


def sha256_file(path: Path | str) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_manifest(root: Path | str, names: list[str], manifest: str = DEFAULT_MANIFEST) -> Mapping[str, str]:
    """Record the SHA-256 of ``names`` into ``root/manifest.json``."""
    root = Path(root)
    files = {name: sha256_file(root / name) for name in names}
    (root / manifest).write_text(
        json.dumps({"files": files}, indent=2, sort_keys=True), encoding="utf-8"
    )
    return files
