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
import os
import re
from dataclasses import dataclass
from pathlib import Path, PurePosixPath, PureWindowsPath
from typing import Any, Mapping

DEFAULT_MANIFEST = "manifest.json"
_SHA256_RE = re.compile(r"[0-9a-fA-F]{64}")


class HashMismatchError(ValueError):
    def __init__(self, name: str, expected: str, actual: str):
        super().__init__(
            f"SHA-256 mismatch for {name}: expected {expected}, got {actual}"
        )
        self.name = name


def _resolve_root(root: Path | str) -> Path:
    resolved = Path(root).resolve(strict=True)
    if not resolved.is_dir():
        raise NotADirectoryError(f"bundle root is not a directory: {resolved}")
    return resolved


def _relative_parts(name: Path | str) -> tuple[str, ...]:
    """Return portable relative-path parts, rejecting both path dialects' escapes."""
    try:
        value = os.fspath(name)
    except TypeError as exc:
        raise ValueError(f"invalid bundle path: {name!r}") from exc
    if not isinstance(value, str) or not value or "\x00" in value:
        raise ValueError(f"invalid bundle path: {name!r}")

    # Manifest paths are portable: accept either separator, but interpret both
    # as separators on every platform so Windows traversal cannot hide in a
    # manifest consumed on POSIX (or vice versa).
    portable = value.replace("\\", "/")
    windows_path = PureWindowsPath(portable)
    posix_path = PurePosixPath(portable)
    if windows_path.drive or windows_path.root or posix_path.is_absolute():
        raise ValueError(f"absolute bundle path is not allowed: {name!r}")

    parts = posix_path.parts
    if not parts or any(part in {"", ".", ".."} for part in parts):
        raise ValueError(f"bundle path must be a normal relative file path: {name!r}")
    # Colons are drive/alternate-data-stream syntax on Windows.  Rejecting
    # them keeps one manifest format safe on both Windows and POSIX.
    if any(":" in part for part in parts):
        raise ValueError(f"invalid bundle path: {name!r}")
    return parts


def _safe_path(root: Path, name: Path | str) -> tuple[Path, str]:
    """Resolve ``name`` inside an already-resolved ``root`` without escaping it."""
    parts = _relative_parts(name)
    canonical = "/".join(parts)
    candidate = root.joinpath(*parts)
    try:
        resolved = candidate.resolve(strict=False)
    except (OSError, RuntimeError) as exc:
        raise ValueError(f"unresolvable bundle path: {name!r}") from exc
    if not resolved.is_relative_to(root):
        raise ValueError(f"bundle path escapes root: {name!r}")
    return resolved, canonical


def _safe_file(root: Path, name: Path | str) -> tuple[Path, str]:
    path, canonical = _safe_path(root, name)
    if not path.is_file():
        raise FileNotFoundError(f"frozen input missing: {path}")
    return path, canonical


def _validate_digest(name: str, digest: Any) -> None:
    if not isinstance(digest, str) or _SHA256_RE.fullmatch(digest) is None:
        raise ValueError(f"invalid SHA-256 for {name}: {digest!r}")


@dataclass(frozen=True)
class FrozenBundle:
    """Verified frozen inputs plus the manifest that pinned them."""

    root: Path
    files: Mapping[str, str]  # name -> sha256

    @classmethod
    def open(cls, root: Path | str, manifest: str = DEFAULT_MANIFEST) -> "FrozenBundle":
        root = _resolve_root(root)
        manifest_path, _ = _safe_file(root, manifest)
        payload = json.loads(manifest_path.read_text(encoding="utf-8"))
        if not isinstance(payload, dict) or not isinstance(payload.get("files"), dict):
            raise ValueError("manifest must contain a 'files' object")

        verified: dict[str, str] = {}
        for name, digest in payload["files"].items():
            if not isinstance(name, str):
                raise ValueError(f"invalid bundle path: {name!r}")
            _validate_digest(name, digest)
            path, canonical = _safe_file(root, name)
            if canonical in verified:
                raise ValueError(f"duplicate bundle path: {canonical}")
            actual = sha256_file(path)
            if actual != digest.lower():
                raise HashMismatchError(canonical, digest, actual)
            verified[canonical] = digest
        return cls(root=root, files=verified)

    def _path(self, name: str) -> Path:
        root = _resolve_root(self.root)
        path, _ = _safe_file(root, name)
        return path

    def bytes(self, name: str) -> bytes:
        return self._path(name).read_bytes()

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
    """Record the SHA-256 of in-root ``names`` into an in-root manifest."""
    root = _resolve_root(root)
    manifest_path, _ = _safe_path(root, manifest)
    files: dict[str, str] = {}
    for name in names:
        path, canonical = _safe_file(root, name)
        files[canonical] = sha256_file(path)
    manifest_path.write_text(
        json.dumps({"files": files}, indent=2, sort_keys=True), encoding="utf-8"
    )
    return files
