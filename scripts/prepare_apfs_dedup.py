#!/usr/bin/env python3
"""Prepare, never apply, APFS COW deduplication of inventoried research copies.

Originals are opened read-only. Native fclonefileat(2) creates temporary clones
only, with no copy fallback. Separate inodes, single links, content, POSIX
metadata and independent-write controls are verified. This is not a backup.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import ctypes
from datetime import datetime, timezone
import errno
from functools import lru_cache
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import stat
import subprocess
import sys
import tempfile


def sha256(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


@lru_cache(maxsize=1)
def native_libc():
    return ctypes.CDLL(None, use_errno=True)


def has_xattrs(path: Path) -> bool:
    # macOS Python need not expose os.listxattr. Use documented flistxattr(2)
    # against a no-follow descriptor; no attribute values are read or stored.
    function = native_libc().flistxattr
    function.argtypes = [ctypes.c_int, ctypes.c_void_p, ctypes.c_size_t, ctypes.c_int]
    function.restype = ctypes.c_ssize_t
    fd = os.open(path, os.O_RDONLY | os.O_NOFOLLOW)
    try:
        size = function(fd, None, 0, 0)
        if size < 0:
            code = ctypes.get_errno()
            raise OSError(code, os.strerror(code))
        return size > 0
    finally:
        os.close(fd)


def provenance_fingerprint(path: Path) -> dict | None:
    """Allow only exact Apple provenance; hash transient values, never strip them.

    Return None for any other attribute, which remains outside this proposal.
    Native API signatures follow macOS listxattr(2)/getxattr(2).
    """
    libc = native_libc()
    listing = libc.flistxattr
    listing.argtypes = [ctypes.c_int, ctypes.c_void_p, ctypes.c_size_t, ctypes.c_int]
    listing.restype = ctypes.c_ssize_t
    getting = libc.fgetxattr
    getting.argtypes = [ctypes.c_int, ctypes.c_char_p, ctypes.c_void_p,
                       ctypes.c_size_t, ctypes.c_uint32, ctypes.c_int]
    getting.restype = ctypes.c_ssize_t
    fd = os.open(path, os.O_RDONLY | os.O_NOFOLLOW)
    try:
        size = listing(fd, None, 0, 0)
        if size < 0:
            code = ctypes.get_errno()
            raise OSError(code, os.strerror(code))
        if size > 64 * 1024:
            return None
        names = ctypes.create_string_buffer(max(size, 1))
        actual = listing(fd, names, size, 0)
        if actual < 0:
            code = ctypes.get_errno()
            raise OSError(code, os.strerror(code))
        present = [name for name in names.raw[:actual].split(b"\0") if name]
        if set(present) - {b"com.apple.provenance"}:
            return None
        result = {}
        for name in present:
            length = getting(fd, name, None, 0, 0, 0)
            if length < 0:
                code = ctypes.get_errno()
                raise OSError(code, os.strerror(code))
            if length > 1024**2:
                return None
            value = ctypes.create_string_buffer(max(length, 1))
            actual_length = getting(fd, name, value, length, 0, 0)
            if actual_length < 0:
                code = ctypes.get_errno()
                raise OSError(code, os.strerror(code))
            if actual_length != length:
                raise RuntimeError("Extended attribute changed during inspection")
            result[name.decode()] = {"bytes": length,
                                    "sha256": hashlib.sha256(value.raw[:length]).hexdigest()}
        return result
    finally:
        os.close(fd)


def snapshot(path: Path) -> dict:
    value = path.lstat()
    return {"device": value.st_dev, "inode": value.st_ino, "bytes": value.st_size,
            "allocated_bytes": value.st_blocks * 512, "mtime_ns": value.st_mtime_ns,
            "ctime_ns": value.st_ctime_ns, "atime_ns": value.st_atime_ns,
            "birthtime": getattr(value, "st_birthtime", None),
            "mode": stat.S_IMODE(value.st_mode), "uid": value.st_uid,
            "gid": value.st_gid, "nlink": value.st_nlink,
            "flags": getattr(value, "st_flags", 0)}


def acl_status(paths: list[Path]) -> dict[str, bool]:
    """Use documented ls -e output; reject ambiguity rather than assume no ACL."""
    result = {}
    for offset in range(0, len(paths), 128):
        batch = paths[offset:offset + 128]
        completed = subprocess.run(["/bin/ls", "-ldne", "--", *map(str, batch)],
                                   capture_output=True, text=True,
                                   env={**os.environ, "LC_ALL": "C", "CLICOLOR": "0"})
        if completed.returncode or completed.stderr:
            raise RuntimeError("ACL inventory failed; no originals were modified")
        current = None
        for line in completed.stdout.splitlines():
            pieces = line.split(None, 8)
            if len(pieces) == 9 and pieces[0].startswith("-"):
                result[pieces[8]] = "+" in pieces[0]
                current = pieces[8]
            elif re.match(r"^\s*\d+:", line):
                # macOS displays '@' instead of '+' when both xattrs and ACLs
                # exist. The explicit -e rows, not only the marker, are binding.
                if current is None:
                    raise RuntimeError("ACL entry has no associated file")
                result[current] = True
        if any(str(path) not in result for path in batch):
            raise RuntimeError("Ambiguous ACL listing; refusing to infer eligibility")
    return result


def clone_to(source: Path, parent: Path, name: str) -> Path:
    if not name or Path(name).name != name or name in (".", ".."):
        raise ValueError("Destination must be a single new filename")
    function = native_libc().fclonefileat
    function.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_char_p, ctypes.c_int]
    function.restype = ctypes.c_int
    source_fd = os.open(source, os.O_RDONLY | os.O_NOFOLLOW)
    try:
        if not stat.S_ISREG(os.fstat(source_fd).st_mode):
            raise ValueError("Only regular files can be cloned")
        directory_fd = os.open(parent, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW)
        try:
            if function(source_fd, directory_fd, os.fsencode(name), 0) != 0:
                code = ctypes.get_errno()
                raise OSError(code, os.strerror(code))
        finally:
            os.close(directory_fd)
    finally:
        os.close(source_fd)
    return parent / name


def synthetic_controls(scratch: Path) -> dict:
    with tempfile.TemporaryDirectory(prefix="dvbfixer-cow-controls-", dir=scratch) as temp:
        parent = Path(temp)
        source = parent / "source"
        source.write_bytes(os.urandom(2 * 1024**2))
        before = sha256(source)
        cloned = clone_to(source, parent, "clone")
        first, second = snapshot(source), snapshot(cloned)
        assert first["device"] == second["device"] and first["inode"] != second["inode"]
        assert first["nlink"] == second["nlink"] == 1
        assert sha256(cloned) == before
        with cloned.open("r+b") as stream:
            stream.write(b"clone-side-write")
        assert sha256(source) == before
        cloned_after_write = sha256(cloned)
        with source.open("r+b") as stream:
            stream.seek(64)
            stream.write(b"source-side-write")
        assert sha256(cloned) == cloned_after_write
        try:
            clone_to(source, parent, "clone")
        except OSError as exc:
            assert exc.errno == errno.EEXIST
        else:
            raise AssertionError("Existing destination was not refused")
        assert sha256(cloned) == cloned_after_write
        link = parent / "symlink"
        link.symlink_to(source)
        try:
            clone_to(link, parent, "from-symlink")
        except OSError as exc:
            assert exc.errno == errno.ELOOP
        else:
            raise AssertionError("Symlink source was not refused")
        return {"native_clone_succeeded": True, "same_device": True,
                "separate_inodes": True, "single_links": True,
                "equal_initial_bytes": True, "clone_write_isolated": True,
                "source_write_isolated": True, "existing_destination_refused": True,
                "symlink_source_refused": True, "full_copy_fallback": False,
                "temporary_fixture_bytes": 2 * 1024**2}


def blocked_scope(path: Path, roots: list[Path], nested: list[Path]) -> str | None:
    if not any(path.is_relative_to(root) for root in roots):
        return "outside two research tmp roots"
    if any(path.is_relative_to(worktree) for worktree in nested):
        return "nested registered worktree"
    if any(part in (".git", "node_modules", "__pycache__", "profile", "profiles") for part in path.parts):
        return "source/cache/browser metadata scope"
    if "licensing-audit-2026-10-31" in path.parts:
        return "licensing evidence excluded from first COW proposal"
    if path.suffix not in (".json", ".xml", ".pdb", ".npz", ".npy", ".gz", ".log"):
        return "extension outside first research-payload proposal"
    if any(character in str(path) for character in ("\n", "\r", "\0")):
        return "unsupported control character in path"
    return None


def real_probe(group: dict, scratch: Path) -> dict:
    source = Path(group["canonical"]["path"])
    target = Path(group["targets"][0]["path"])
    source_before, target_before = snapshot(source), snapshot(target)
    assert sha256(source) == sha256(target) == group["sha256"]
    with tempfile.TemporaryDirectory(prefix="dvbfixer-cow-real-", dir=scratch) as temp:
        parent = Path(temp)
        staged = clone_to(source, parent, "staged")
        os.chmod(staged, target_before["mode"], follow_symlinks=False)
        os.utime(staged, ns=(target_before["atime_ns"], target_before["mtime_ns"]), follow_symlinks=False)
        result = snapshot(staged)
        assert sha256(staged) == group["sha256"]
        assert result["inode"] not in (source_before["inode"], target_before["inode"])
        assert result["device"] == target_before["device"] and result["nlink"] == 1
        assert all(result[key] == target_before[key] for key in ("bytes", "mode", "uid", "gid", "mtime_ns", "flags"))
        assert provenance_fingerprint(staged) == group["canonical"]["xattr_fingerprints"] == group["targets"][0]["xattr_fingerprints"]
        assert not acl_status([staged])[str(staged)]
        after_source, after_target = snapshot(source), snapshot(target)
        guard = ("device", "inode", "bytes", "mode", "uid", "gid", "mtime_ns", "ctime_ns", "flags", "nlink")
        assert all(source_before[k] == after_source[k] and target_before[k] == after_target[k] for k in guard)
        return {"canonical": str(source), "target_not_replaced": str(target),
                "sha256": group["sha256"], "bytes": result["bytes"],
                "clone_content_and_posix_metadata_match": True,
                "original_identity_and_metadata_unchanged": True,
                "clone_has_single_link_and_distinct_inode": True,
                "extended_attribute_fingerprints_match_exactly": True,
                "new_birthtime": result["birthtime"], "target_birthtime": target_before["birthtime"],
                "birthtime_preserved": result["birthtime"] == target_before["birthtime"],
                "temporary_clone_removed": True}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--catalogue", type=Path, required=True)
    parser.add_argument("--scratch", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--minimum-bytes", type=int, default=256 * 1024)
    parser.add_argument("--allow-exact-provenance", action="store_true",
                        help="Qualify com.apple.provenance only when exact values match and native clones preserve them")
    args = parser.parse_args()
    if sys.platform != "darwin":
        parser.error("Native APFS qualification requires macOS")
    if args.output.exists():
        raise FileExistsError("Use a new evidence path")
    if args.minimum_bytes < 1:
        parser.error("--minimum-bytes must be positive")
    if shutil.disk_usage(args.scratch).free < 256 * 1024**2:
        raise RuntimeError("Insufficient headroom even for bounded temporary controls")
    catalogue = json.loads(args.catalogue.read_text())
    root = Path(catalogue["root"])
    allowed = [root / "tmp", root.parent / "dvbfixer-pdbfixer-research/tmp"]
    nested = [Path(w["path"]) for w in catalogue["worktrees"] if any(Path(w["path"]).is_relative_to(p) for p in allowed)]
    manifest = Path(catalogue["manifest"]["path"])
    assert sha256(manifest) == catalogue["manifest"]["sha256"]
    controls = synthetic_controls(args.scratch)
    groups = defaultdict(list)
    skips = Counter()
    bundle_cache = {}
    with gzip.open(manifest, "rt") as stream:
        for line in stream:
            entry = json.loads(line)
            if not entry.get("sha256") or not entry.get("stable_during_hash") or entry["bytes"] < args.minimum_bytes:
                continue
            path = Path(entry["path"])
            reason = blocked_scope(path, allowed, nested)
            if reason:
                skips[reason] += 1
                continue
            try:
                info = path.lstat()
                if not stat.S_ISREG(info.st_mode) or info.st_nlink != 1:
                    skips["not a single-linked regular file"] += 1
                    continue
                if (info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns) != (entry["device"], entry["inode"], entry["bytes"], entry["mtime_ns"]):
                    skips["state differs from hashed inventory"] += 1
                    continue
                if info.st_uid != os.getuid() or getattr(info, "st_flags", 0) or stat.S_IMODE(info.st_mode) & 0o7000:
                    skips["ownership, special mode or flags"] += 1
                    continue
                attrs = provenance_fingerprint(path) if args.allow_exact_provenance else (None if has_xattrs(path) else {})
                if attrs is None:
                    skips["extended attributes"] += 1
                    continue
                parents = [parent for parent in path.parents if any(parent.is_relative_to(p) for p in allowed)]
                if any(parent.is_symlink() for parent in parents):
                    skips["symlink parent"] += 1
                    continue
                for parent in parents:
                    if parent not in bundle_cache:
                        bundle_cache[parent] = (parent / "bundle.json").exists()
                if any(bundle_cache[parent] for parent in parents):
                    skips["committed bundle subtree requires independent reader qualification"] += 1
                    continue
                attr_key = json.dumps(attrs, sort_keys=True)
                groups[(entry["sha256"], info.st_size, info.st_dev, info.st_uid, info.st_gid, attr_key)].append({"path": str(path), "xattr_fingerprints": attrs, **snapshot(path)})
            except OSError:
                skips["filesystem changed or metadata unreadable"] += 1
    groups = {key: entries for key, entries in groups.items() if len(entries) > 1}
    acls = acl_status([Path(entry["path"]) for entries in groups.values() for entry in entries])
    completed = subprocess.run(["lsof", "-nP", "-Fpcn"], capture_output=True, text=True)
    if completed.returncode or completed.stderr:
        raise RuntimeError("Global active-reader check failed; defer preparation")
    active = {line[1:] for line in completed.stdout.splitlines() if line.startswith("n")}
    planned = []
    for key, entries in groups.items():
        eligible = []
        for entry in entries:
            if acls[entry["path"]]:
                skips["extended ACL"] += 1
            elif entry["path"] in active:
                skips["open file at inspection"] += 1
            else:
                eligible.append(entry)
        if len(eligible) > 1:
            eligible.sort(key=lambda row: row["path"])
            planned.append({"sha256": key[0], "bytes_each": key[1], "canonical": eligible[0], "targets": eligible[1:],
                            "target_allocated_bytes_upper_bound": sum(e["allocated_bytes"] for e in eligible[1:])})
    planned.sort(key=lambda group: -group["target_allocated_bytes_upper_bound"])
    probes = [real_probe(group, args.scratch) for group in [g for g in planned if g["bytes_each"] <= 16 * 1024**2][:3]]
    report = {"schema_version": 1, "prepared_at": datetime.now(timezone.utc).isoformat(),
              "status": "proposal_only_not_applied", "original_files_replaced": 0,
              "tool_sha256": sha256(Path(__file__)),
              "exact_provenance_opt_in": args.allow_exact_provenance,
              "deletion_authorized": False, "cleanup_performed": False,
              "source_manifest_sha256": catalogue["manifest"]["sha256"],
              "minimum_bytes": args.minimum_bytes, "allowed_research_roots": list(map(str, allowed)),
              "excluded_nested_worktrees": list(map(str, nested)), "synthetic_controls": controls,
              "real_file_probes": probes, "skipped_file_counts": dict(skips),
              "group_count": len(planned), "target_count": sum(len(g["targets"]) for g in planned),
              "target_allocated_bytes_upper_bound": sum(g["target_allocated_bytes_upper_bound"] for g in planned),
              "groups": planned, "limitations": [
                  "No originals replaced and no scientific bundles requalified.",
                  "Recorded allocation is an upper bound; extents may already be shared and snapshots can retain old blocks.",
                  "All candidate hashes come from the inventory; apply would require fresh full source/target hashes and state checks.",
                  "Inode/ctime necessarily change on replacement; birthtime may change and is not restored by this prototype.",
                  "Reads may update atime; no original content, permissions or explicit timestamps were written.",
                  "ACLs, special flags/modes and non-provenance xattrs are excluded. Opted-in provenance must match exactly and survive native clone probes.",
                  "Open-reader checks are snapshots, not guarantees of future quiescence.",
                  "Shared data blocks are not an independent backup; later writes can require additional free space.",
                  "Atomic publication, concurrency/cancellation/recovery and actual-space measurement remain unimplemented apply gates."]}
    with args.output.open("x") as stream:
        json.dump(report, stream, indent=2, ensure_ascii=False)
        stream.write("\n")
    print(json.dumps({key: report[key] for key in ("status", "group_count", "target_count", "target_allocated_bytes_upper_bound")}, indent=2))


if __name__ == "__main__":
    main()
