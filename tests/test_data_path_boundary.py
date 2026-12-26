"""Regression tests for FrozenBundle's root-boundary contract."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pytest

from foldbench.data import FrozenBundle, write_manifest


def _digest(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _write_payload(root: Path, files: dict[str, object], manifest: str = "manifest.json") -> None:
    path = root / manifest
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps({"files": files}), encoding="utf-8")


def _symlink(link: Path, target: Path, *, directory: bool = False) -> None:
    try:
        link.symlink_to(target, target_is_directory=directory)
    except (NotImplementedError, OSError) as exc:
        pytest.skip(f"symlinks are not available on this platform: {exc}")


def test_normal_relative_paths_and_all_readers(tmp_path):
    root = tmp_path / "bundle"
    (root / "data").mkdir(parents=True)
    (root / "metadata").mkdir()
    csv_bytes = b"id,value\n1,ok\n"
    json_bytes = b'{"ok": true}\n'
    (root / "data" / "input.csv").write_bytes(csv_bytes)
    (root / "data" / "input.json").write_bytes(json_bytes)

    files = write_manifest(
        root,
        ["data/input.csv", "data/input.json"],
        manifest="metadata/manifest.json",
    )
    assert files == {
        "data/input.csv": _digest(csv_bytes),
        "data/input.json": _digest(json_bytes),
    }

    bundle = FrozenBundle.open(root, manifest="metadata/manifest.json")
    assert bundle.bytes("data/input.csv") == csv_bytes
    assert bundle.csv_rows("data/input.csv") == [{"id": "1", "value": "ok"}]
    assert bundle.json("data/input.json") == {"ok": True}


def test_windows_separators_are_normalized_as_relative_paths(tmp_path):
    root = tmp_path / "bundle"
    (root / "data").mkdir(parents=True)
    (root / "data" / "input.csv").write_bytes(b"id\n1\n")

    files = write_manifest(root, [r"data\input.csv"])
    assert list(files) == ["data/input.csv"]
    bundle = FrozenBundle.open(root)
    assert bundle.csv_rows(r"data\input.csv") == [{"id": "1"}]


@pytest.mark.parametrize(
    "name",
    [
        "/absolute.csv",
        r"C:\absolute.csv",
        r"C:drive-relative.csv",
        r"\\server\share\absolute.csv",
    ],
)
def test_absolute_paths_are_rejected_on_every_platform(tmp_path, name):
    root = tmp_path / "bundle"
    root.mkdir()
    with pytest.raises(ValueError, match="absolute bundle path"):
        write_manifest(root, [name])
    assert not (root / "manifest.json").exists()


def test_native_absolute_manifest_entry_is_rejected(tmp_path):
    root = tmp_path / "bundle"
    root.mkdir()
    outside = tmp_path / "outside.csv"
    outside.write_bytes(b"id\n1\n")
    _write_payload(root, {str(outside.resolve()): _digest(outside.read_bytes())})

    with pytest.raises(ValueError, match="absolute bundle path"):
        FrozenBundle.open(root)


@pytest.mark.parametrize(
    "name",
    [
        "../outside.csv",
        "data/../../outside.csv",
        r"..\outside.csv",
        r"data\..\..\outside.csv",
        "data/../inside.csv",
    ],
)
def test_parent_components_are_rejected_by_open_and_write_manifest(tmp_path, name):
    root = tmp_path / "bundle"
    (root / "data").mkdir(parents=True)
    inside = root / "data" / "inside.csv"
    inside.write_bytes(b"id\n1\n")
    outside = tmp_path / "outside.csv"
    outside.write_bytes(b"id\noutside\n")

    with pytest.raises(ValueError, match="relative file path"):
        write_manifest(root, [name])
    _write_payload(root, {name: _digest(inside.read_bytes())})
    with pytest.raises(ValueError, match="relative file path"):
        FrozenBundle.open(root)
    assert (root / "manifest.json").is_file()
    assert outside.read_bytes() == b"id\noutside\n"


@pytest.mark.parametrize("digest", ["", "a" * 63, "g" * 64, None, 123])
def test_invalid_sha256_format_is_rejected(tmp_path, digest):
    root = tmp_path / "bundle"
    root.mkdir()
    (root / "input.csv").write_bytes(b"id\n1\n")
    _write_payload(root, {"input.csv": digest})

    with pytest.raises(ValueError, match="invalid SHA-256"):
        FrozenBundle.open(root)


def test_uppercase_hex_sha256_is_accepted(tmp_path):
    root = tmp_path / "bundle"
    root.mkdir()
    data = b"id\n1\n"
    (root / "input.csv").write_bytes(data)
    _write_payload(root, {"input.csv": _digest(data).upper()})

    assert FrozenBundle.open(root).bytes("input.csv") == data


def test_internal_symlink_is_allowed(tmp_path):
    root = tmp_path / "bundle"
    root.mkdir()
    target = root / "input.csv"
    target.write_bytes(b"id\n1\n")
    _symlink(root / "link.csv", target)

    files = write_manifest(root, ["link.csv"])
    assert list(files) == ["link.csv"]
    bundle = FrozenBundle.open(root)
    assert bundle.csv_rows("link.csv") == [{"id": "1"}]


def test_external_symlink_is_rejected_by_open_and_write_manifest(tmp_path):
    root = tmp_path / "bundle"
    root.mkdir()
    outside = tmp_path / "outside.csv"
    outside.write_bytes(b"id\n1\n")
    _symlink(root / "escape.csv", outside)

    with pytest.raises(ValueError, match="escapes root"):
        write_manifest(root, ["escape.csv"])
    _write_payload(root, {"escape.csv": _digest(outside.read_bytes())})
    with pytest.raises(ValueError, match="escapes root"):
        FrozenBundle.open(root)


def test_external_directory_symlink_is_rejected(tmp_path):
    root = tmp_path / "bundle"
    root.mkdir()
    outside = tmp_path / "outside"
    outside.mkdir()
    (outside / "input.csv").write_bytes(b"id\n1\n")
    _symlink(root / "linked", outside, directory=True)

    with pytest.raises(ValueError, match="escapes root"):
        write_manifest(root, ["linked/input.csv"])


@pytest.mark.parametrize("method", ["bytes", "csv_rows", "json"])
def test_readers_reject_a_manifest_file_swapped_to_an_external_symlink(tmp_path, method):
    root = tmp_path / "bundle"
    root.mkdir()
    listed = root / "input.csv"
    listed.write_bytes(b"id\n1\n")
    write_manifest(root, ["input.csv"])
    bundle = FrozenBundle.open(root)

    outside = tmp_path / "outside.csv"
    outside.write_bytes(b"id\noutside\n")
    listed.unlink()
    _symlink(listed, outside)

    with pytest.raises(ValueError, match="escapes root"):
        getattr(bundle, method)("input.csv")


@pytest.mark.parametrize("method", ["bytes", "csv_rows", "json"])
@pytest.mark.parametrize("name", ["../outside.csv", "/outside.csv", r"..\outside.csv"])
def test_readers_reject_traversal_and_absolute_paths(tmp_path, method, name):
    root = tmp_path / "bundle"
    root.mkdir()
    (root / "input.csv").write_bytes(b"id\n1\n")
    write_manifest(root, ["input.csv"])
    bundle = FrozenBundle.open(root)

    with pytest.raises(ValueError):
        getattr(bundle, method)(name)


@pytest.mark.parametrize("manifest", ["../outside.json", "/outside.json", r"..\outside.json"])
def test_manifest_argument_cannot_escape_root(tmp_path, manifest):
    root = tmp_path / "bundle"
    root.mkdir()
    (root / "input.csv").write_bytes(b"id\n1\n")

    with pytest.raises(ValueError):
        FrozenBundle.open(root, manifest=manifest)
    with pytest.raises(ValueError):
        write_manifest(root, ["input.csv"], manifest=manifest)
    assert not (tmp_path / "outside.json").exists()


def test_native_absolute_manifest_argument_is_rejected(tmp_path):
    root = tmp_path / "bundle"
    root.mkdir()
    (root / "input.csv").write_bytes(b"id\n1\n")
    outside = tmp_path / "outside.json"
    outside.write_text('{"files": {}}', encoding="utf-8")

    with pytest.raises(ValueError, match="absolute bundle path"):
        FrozenBundle.open(root, manifest=str(outside.resolve()))
    with pytest.raises(ValueError, match="absolute bundle path"):
        write_manifest(root, ["input.csv"], manifest=str(outside.resolve()))
    assert outside.read_text(encoding="utf-8") == '{"files": {}}'


def test_external_manifest_symlink_is_rejected(tmp_path):
    root = tmp_path / "bundle"
    root.mkdir()
    (root / "input.csv").write_bytes(b"id\n1\n")
    outside = tmp_path / "outside.json"
    outside.write_text('{"files": {}}', encoding="utf-8")
    _symlink(root / "manifest.json", outside)

    with pytest.raises(ValueError, match="escapes root"):
        FrozenBundle.open(root)
    with pytest.raises(ValueError, match="escapes root"):
        write_manifest(root, ["input.csv"])
    assert outside.read_text(encoding="utf-8") == '{"files": {}}'


def test_write_manifest_does_not_record_or_partially_write_escape_paths(tmp_path):
    root = tmp_path / "bundle"
    root.mkdir()
    outside = tmp_path / "outside.csv"
    outside.write_bytes(b"id\noutside\n")
    (root / "input.csv").write_bytes(b"id\ninside\n")
    destination = root / "manifest.json"
    destination.write_text("sentinel", encoding="utf-8")

    with pytest.raises(ValueError):
        write_manifest(root, ["input.csv", "../outside.csv"])
    assert destination.read_text(encoding="utf-8") == "sentinel"
