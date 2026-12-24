#!/usr/bin/env python3
"""Read-only recovery checks. Never extracts, unpickles or deletes artifacts.

Uses the retained audit for asset URLs and expected hashes. Network reads are
bounded probes, not full download/restore tests. JSON is written to stdout.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import re
import stat
import tarfile
import urllib.error
import urllib.parse
import urllib.request


def sha256(stream) -> str:
    value = hashlib.sha256()
    for block in iter(lambda: stream.read(1024 * 1024), b""):
        value.update(block)
    return value.hexdigest()


def signature(path: Path) -> tuple:
    info = path.stat()
    return info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns


def probe(record: dict, root: Path) -> dict:
    path = root / record["file"]
    path.resolve().relative_to(root.resolve())
    row = {"file": record["file"], "url": record["url"],
           "expected_bytes": record["bytes"], "expected_sha256": record["sha256"],
           "full_download_tested": False}
    request = urllib.request.Request(
        record["url"], headers={"Range": "bytes=0-1023", "Accept-Encoding": "identity"})
    try:
        with urllib.request.urlopen(request, timeout=30) as response:
            # Never persist temporary signed CDN query parameters.
            target = urllib.parse.urlsplit(response.url)
            row.update(status=response.status,
                       final_origin=f"{target.scheme}://{target.netloc}",
                       content_range=response.headers.get("Content-Range"),
                       content_length=response.headers.get("Content-Length"))
            sample = response.read(1024)
            row["sample_bytes"] = len(sample)
            row["sample_sha256"] = hashlib.sha256(sample).hexdigest()
            content_range = re.fullmatch(r"bytes 0-1023/(\d+)", row["content_range"] or "")
            row["declared_total_matches"] = (
                bool(content_range and int(content_range[1]) == record["bytes"])
                if response.status == 206 else row["content_length"] == str(record["bytes"])
            )
        with path.open("rb") as stream:
            row["prefix_matches_local"] = stream.read(len(sample)) == sample
        # A matching prefix is not a whole-file identity guarantee.
        row["probe_passed"] = (
            row["status"] in (200, 206) and len(sample) == 1024
            and row["prefix_matches_local"] and row["declared_total_matches"]
        )
    except (OSError, ValueError) as exc:
        row["probe_passed"] = False
        row["error_type"] = type(exc).__name__
        # Avoid leaking redirect URLs or proxy credentials from exceptions.
        if isinstance(exc, urllib.error.HTTPError):
            row["http_error_status"] = exc.code
    return row


def verify_mols(archive_path: Path, cache: Path) -> dict:
    """Compare every regular tar member to its extracted file without loading it."""
    before = signature(archive_path)
    row = {"archive": str(archive_path), "extracted": str(cache / "mols"),
           "archive_sha256": None, "files_compared": 0, "bytes_compared": 0,
           "mismatches": [], "unsafe_members": [], "extra_files": [],
           "unusual_entries": [], "restore_extraction_tested": False}
    with archive_path.open("rb") as stream:
        row["archive_sha256"] = sha256(stream)
    expected = set()
    tree_digest = hashlib.sha256()
    with tarfile.open(archive_path, mode="r|*") as archive:
        for member in archive:
            name = PurePosixPath(member.name)
            if name.is_absolute() or ".." in name.parts or not name.parts or name.parts[0] != "mols":
                row["unsafe_members"].append(member.name)
                continue
            if member.isdir():
                continue
            if not member.isfile() or member.name in expected:
                row["unsafe_members"].append(member.name)
                continue
            expected.add(member.name)
            path = cache.joinpath(*name.parts)
            # Reject symlinks in any parent, not just at the leaf.
            cursor = cache
            unsafe = cache.is_symlink()
            for component in name.parts:
                cursor /= component
                unsafe = unsafe or cursor.is_symlink()
            if unsafe or not path.is_file():
                row["mismatches"].append({"path": member.name, "reason": "missing or symlink"})
                continue
            original = signature(path)
            stream = archive.extractfile(member)
            if stream is None:
                row["mismatches"].append({"path": member.name, "reason": "unreadable tar member"})
                continue
            with stream:
                archived_hash = sha256(stream)
            with path.open("rb") as local:
                local_hash = sha256(local)
            if original != signature(path) or original[2] != member.size or archived_hash != local_hash:
                row["mismatches"].append({"path": member.name, "reason": "bytes, size or state changed"})
            tree_digest.update(f"{member.name}\0{member.size}\0{archived_hash}\n".encode())
            row["files_compared"] += 1
            row["bytes_compared"] += member.size
    allocated = 0
    seen = set()

    def walk_error(exc: OSError) -> None:
        raise exc

    for directory, dirs, files in os.walk(cache / "mols", followlinks=False, onerror=walk_error):
        for name in dirs + files:
            path = Path(directory) / name
            info = path.lstat()
            if path.is_symlink():
                row["unusual_entries"].append(str(path.relative_to(cache)))
                continue
            if stat.S_ISDIR(info.st_mode):
                continue
            if not stat.S_ISREG(info.st_mode):
                row["unusual_entries"].append(str(path.relative_to(cache)))
                continue
            identity = info.st_dev, info.st_ino
            if identity not in seen:
                allocated += info.st_blocks * 512
                seen.add(identity)
            if path.relative_to(cache).as_posix() not in expected:
                row["extra_files"].append(str(path.relative_to(cache)))
    row["archive_member_tree_sha256_in_tar_order"] = tree_digest.hexdigest()
    row["extracted_allocated_regular_bytes_unique_inode"] = allocated
    row["archive_stable"] = before == signature(archive_path)
    row["exact_regular_file_match"] = (
        row["archive_stable"] and bool(expected)
        and row["files_compared"] == len(expected)
        and not any(row[key] for key in ("mismatches", "unsafe_members", "extra_files", "unusual_entries"))
    )
    return row


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit", type=Path, required=True)
    args = parser.parse_args()
    audit = json.loads(args.audit.read_text())
    root = Path(audit["root"])
    records = [record for receipt in audit["asset_receipts"].values()
               for record in receipt["records"]]
    report = {"schema_version": 1, "checked_at": datetime.now(timezone.utc).isoformat(),
              "cleanup_performed": False,
              "network_probes": [probe(record, root) for record in records],
              "boltz_mols": verify_mols(
                  root / ".artifacts/mac-reconstruction-2026-11-11/assets/boltz/mols.tar",
                  root / ".artifacts/mac-reconstruction-2026-11-11/assets/boltz")}
    print(json.dumps(report, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
