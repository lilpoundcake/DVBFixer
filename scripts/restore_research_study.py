#!/usr/bin/env python3
"""Restore a retained study from Git, never from its live tmp/ counterpart.

This verifies archival custody, not the scientific validity or replayability of
the experiment. No archived Python source is executed. No files are deleted.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import io
import json
from pathlib import Path, PurePosixPath
import subprocess
import tarfile


ARCHIVE_COMMIT = "fd48788fc60a2d4cdfb328c73545d21137cbfc6c"
ARCHIVE_ROOT = "docs/research/evidence/mac-reconstruction-2026-11-12"
MANIFEST_SHA256 = "68abe2b2969bc24f1c7aef492483db6af72d06cba762968cbed9de90bb2fa3b6"
MAX_PAYLOAD_BYTES = 128 * 1024 * 1024


def safe_path(value: str) -> PurePosixPath:
    path = PurePosixPath(value)
    if (
        not value
        or "\\" in value
        or path.is_absolute()
        or ".." in path.parts
        or str(path) != value
        or not path.parts
    ):
        raise ValueError(f"Unsafe archive path: {value!r}")
    return path


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def restore_payload(data: bytes, files: list[dict], destination: Path) -> list[dict]:
    """Validate the complete tar before reserving a fresh destination.

    Manually write only manifest-listed regular files; never use extractall,
    follow tar links, overwrite an existing destination, or restore permissions.
    A later disk error leaves the new directory for inspection, not auto-removal.
    """
    expected = {}
    for row in files:
        name = str(safe_path(row["path"]))
        if name in expected:
            raise ValueError(f"Duplicate manifest path: {name}")
        expected[name] = row
    if any(row["size"] < 0 for row in files) or sum(
        row["size"] for row in files
    ) > MAX_PAYLOAD_BYTES:
        raise ValueError("Study exceeds the bounded in-memory pilot restore limit")
    payloads = {}
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as archive:
        for member in archive:
            name = str(safe_path(member.name))
            if member.isdir():
                continue
            if not member.isfile() or member.issparse():
                raise ValueError(f"Nonordinary archive member: {name}")
            if name not in expected or name in payloads:
                raise ValueError(f"Unexpected or duplicate archive member: {name}")
            row = expected[name]
            if member.size != row["size"]:
                raise ValueError(f"Size mismatch: {name}")
            source = archive.extractfile(member)
            if source is None:
                raise ValueError(f"Unreadable member: {name}")
            value = source.read()
            if sha256(value) != row["sha256"]:
                raise ValueError(f"Hash mismatch: {name}")
            payloads[name] = value
    if payloads.keys() != expected.keys():
        raise ValueError("Archive does not contain every manifest file")
    # mkdir refuses an existing directory, file or symlink. Require a real parent.
    if destination.parent.resolve() != destination.parent.absolute():
        raise ValueError("Destination parent must not traverse symlinks")
    destination.mkdir(mode=0o700)
    verified = []
    for name, value in payloads.items():
        target = destination.joinpath(*safe_path(name).parts)
        target.parent.mkdir(parents=True, exist_ok=True)
        with target.open("xb") as stream:
            stream.write(value)
        digest = sha256(target.read_bytes())
        if digest != expected[name]["sha256"]:
            raise ValueError(f"Restored readback mismatch: {name}")
        verified.append({"path": name, "size": len(value), "sha256": digest})
    return verified


def git_bytes(root: Path, path: str) -> bytes:
    return subprocess.check_output(
        ["git", "-C", str(root), "show", f"{ARCHIVE_COMMIT}:{path}"]
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", default="joint-gap-pilot-1HE8-v1")
    parser.add_argument("--destination", type=Path, required=True)
    parser.add_argument("--receipt", type=Path, required=True)
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    if args.receipt.exists() or args.receipt.is_symlink():
        raise ValueError("Receipt already exists")
    raw_manifest = git_bytes(root, f"{ARCHIVE_ROOT}/manifest.json")
    if sha256(raw_manifest) != MANIFEST_SHA256:
        raise ValueError("Pinned manifest hash differs")
    manifest = json.loads(raw_manifest)
    study = next(row for row in manifest["archives"] if row["study"] == args.study)
    parts = []
    for row in study["parts"]:
        name = safe_path(row["path"])
        if len(name.parts) != 1:
            raise ValueError("Archive part must be a basename")
        value = git_bytes(root, f"{ARCHIVE_ROOT}/{name}")
        if len(value) != row["size"] or sha256(value) != row["sha256"]:
            raise ValueError(f"Archive part differs: {name}")
        parts.append(value)
    destination = args.destination.absolute()
    verified = restore_payload(b"".join(parts), study["files"], destination)
    receipt = {
        "schema_version": 1,
        "checked_at": datetime.now(timezone.utc).isoformat(),
        "archive_commit": ARCHIVE_COMMIT,
        "manifest_sha256": MANIFEST_SHA256,
        "study": args.study,
        "destination": str(destination),
        "status": "restored_and_rehashed",
        "live_study_read": False,
        "scientific_execution_performed": False,
        "cleanup_performed": False,
        "parts": study["parts"],
        "files": verified,
        "payload_bytes": sum(row["size"] for row in verified),
    }
    with args.receipt.open("x") as stream:
        json.dump(receipt, stream, indent=2)
        stream.write("\n")
    print(f"Restored and rehashed {len(verified)} files; receipt: {args.receipt}")


if __name__ == "__main__":
    main()
