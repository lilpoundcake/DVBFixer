#!/usr/bin/env python3
"""Apply an explicitly approved APFS COW plan; never remove scientific paths.

Each target keeps a same-filesystem rollback clone until full postflight. Journals
are exclusive JSONL files. On uncertain interference, retain evidence and stop.
No weights, environments, refs, hardlinks or full-copy fallback are involved.
"""

from __future__ import annotations

import argparse
import ctypes
from datetime import datetime, timezone
import fcntl
import hashlib
import json
import os
from pathlib import Path
import shutil
import signal
import stat
import subprocess
import sys
import time
import uuid

import prepare_apfs_dedup as prep


GUARD = ("device", "inode", "bytes", "mtime_ns", "ctime_ns", "mode", "uid", "gid", "nlink", "flags")
CONTENT_META = ("bytes", "mtime_ns", "mode", "uid", "gid", "nlink", "flags")


def require(condition: bool, message: str) -> None:
    if not condition:
        raise RuntimeError(message)


def now() -> str:
    return datetime.now(timezone.utc).isoformat()


class Journal:
    def __init__(self, path: Path):
        fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW, 0o600)
        self.stream = os.fdopen(fd, "w")

    def write(self, event: str, **fields) -> None:
        self.stream.write(json.dumps({"event": event, "at": now(), **fields}, ensure_ascii=False) + "\n")
        self.stream.flush()
        os.fsync(self.stream.fileno())

    def close(self) -> None:
        self.stream.close()


def sync_directory(path: Path) -> None:
    fd = os.open(path, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def validate_parents(path: Path) -> None:
    require(path.is_absolute(), "Only absolute plan paths are accepted")
    require(all(not parent.is_symlink() for parent in path.parents), "Symlink parent refused")


def metadata(path: Path) -> dict:
    info = path.lstat()
    require(stat.S_ISREG(info.st_mode), f"Not a regular file: {path}")
    return {**prep.snapshot(path), "xattr_fingerprints": prep.provenance_fingerprint(path)}


def guard(path: Path, expected: dict) -> dict:
    validate_parents(path)
    current = metadata(path)
    require(all(current[k] == expected[k] for k in GUARD), f"Plan state changed: {path}")
    require(current["xattr_fingerprints"] == expected["xattr_fingerprints"], f"Attributes changed: {path}")
    require(current["nlink"] == 1 and current["flags"] == 0, "Unsupported links/flags")
    require(not current["mode"] & 0o7000 and current["uid"] == os.getuid(), "Unsupported permissions/owner")
    return current


def hash_fd(fd: int) -> str:
    os.lseek(fd, 0, os.SEEK_SET)
    with os.fdopen(os.dup(fd), "rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def open_verified(path: Path, expected: dict, digest: str) -> int:
    guard(path, expected)
    fd = os.open(path, os.O_RDONLY | os.O_NOFOLLOW)
    try:
        info = os.fstat(fd)
        require((info.st_dev, info.st_ino) == (expected["device"], expected["inode"]), "File changed while opening")
        require(hash_fd(fd) == digest, f"Content hash differs: {path}")
        guard(path, expected)
    except BaseException:
        os.close(fd)
        raise
    return fd


def clone_fd(fd: int, parent: Path, name: str) -> Path:
    require(Path(name).name == name and name not in ("", ".", ".."), "Invalid staging name")
    function = prep.native_libc().fclonefileat
    function.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_char_p, ctypes.c_int]
    function.restype = ctypes.c_int
    directory = os.open(parent, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW)
    try:
        if function(fd, directory, os.fsencode(name), 0) != 0:
            code = ctypes.get_errno()
            raise OSError(code, os.strerror(code))
    finally:
        os.close(directory)
    return parent / name


def check_copy(path: Path, expected: dict, digest: str) -> dict:
    current = metadata(path)
    require(all(current[k] == expected[k] for k in CONTENT_META), f"Clone metadata differs: {path}")
    require(current["device"] == expected["device"], "Clone crossed filesystem")
    require(current["xattr_fingerprints"] == expected["xattr_fingerprints"], "Clone attributes differ")
    require(prep.sha256(path) == digest, "Clone content differs")
    require(not prep.acl_status([path])[str(path)], "Clone acquired an ACL")
    return current


def restore_backup(target: Path, backup: Path, published: dict, original: dict,
                   digest: str, journal: Journal, tx: str) -> None:
    """Explicit rollback; never overwrite a subsequently edited/replaced target."""
    current = metadata(target)
    require(all(current[k] == published[k] for k in GUARD), "Target changed after publication; rollback retained, manual review required")
    require(current["xattr_fingerprints"] == published["xattr_fingerprints"], "Published attributes changed")
    check_copy(backup, original, digest)
    require(prep.sha256(target) == digest, "Published bytes changed; refuse to discard concurrent edit")
    os.replace(backup, target)
    sync_directory(target.parent)
    check_copy(target, original, digest)
    journal.write("rolled_back", tx=tx, target=str(target), restored=metadata(target))


def replace_one(source: Path, source_fd: int, source_expected: dict, target: Path,
                expected: dict, digest: str, journal: Journal, fault=None) -> dict:
    """Publish one clone; retain old content on any uncertain failure."""
    tx = uuid.uuid4().hex
    backup = target.parent / f".dvbfixer-cow-{tx}.backup"
    stage = target.parent / f".dvbfixer-cow-{tx}.stage"
    target_fd = open_verified(target, expected, digest)
    created = {}
    published = None
    def checkpoint(label: str) -> None:
        if fault is not None:
            fault(label)
    try:
        guard(source, source_expected)
        require(not prep.acl_status([source, target])[str(target)], "Target acquired an ACL")
        journal.write("intent", tx=tx, source=str(source), target=str(target),
                      backup=str(backup), stage=str(stage), original=expected, sha256=digest)
        clone_fd(target_fd, target.parent, backup.name)
        created[backup] = metadata(backup)
        # Restore ordinary timestamps after the validation read; birthtime is
        # inherited from the old target by the rollback clone.
        os.utime(backup, ns=(expected["atime_ns"], expected["mtime_ns"]), follow_symlinks=False)
        check_copy(backup, expected, digest)
        created[backup] = metadata(backup)
        checkpoint("after_backup")
        clone_fd(source_fd, target.parent, stage.name)
        created[stage] = metadata(stage)
        os.chmod(stage, expected["mode"], follow_symlinks=False)
        os.utime(stage, ns=(expected["atime_ns"], expected["mtime_ns"]), follow_symlinks=False)
        staged = check_copy(stage, expected, digest)
        created[stage] = staged
        require(staged["inode"] not in (expected["inode"], source_expected["inode"]), "Clone is not independent")
        for path in (backup, stage):
            fd = os.open(path, os.O_RDONLY | os.O_NOFOLLOW)
            try:
                os.fsync(fd)
            finally:
                os.close(fd)
        sync_directory(target.parent)
        journal.write("prepared", tx=tx, target=str(target), backup=str(backup),
                      stage=str(stage), backup_state=metadata(backup), stage_state=metadata(stage))
        checkpoint("before_publish")
        guard(target, expected)
        guard(source, source_expected)
        guard(stage, staged)
        os.replace(stage, target)
        published = metadata(target)
        sync_directory(target.parent)
        journal.write("published", tx=tx, target=str(target), state=published)
        checkpoint("after_publish")
        checked = check_copy(target, expected, digest)
        require(checked["inode"] == staged["inode"], "Published inode differs")
        guard(source, source_expected)
        journal.write("validated", tx=tx, target=str(target), state=checked)
        checkpoint("before_release")
        if hash_fd(target_fd) != digest:
            # A writer that raced publication may still hold the unlinked old
            # inode. Preserve its current bytes too, never silently lose them.
            rescue = clone_fd(target_fd, target.parent, f".dvbfixer-cow-{tx}.concurrent")
            sync_directory(target.parent)
            journal.write("concurrent_old_inode_preserved", tx=tx, path=str(rescue))
            raise RuntimeError(f"Concurrent old-inode write; retained at {rescue}")
        # Do not release a substituted/modified rollback artifact.
        current_backup = check_copy(backup, expected, digest)
        require(current_backup["inode"] == created[backup]["inode"], "Rollback clone was substituted")
        backup.unlink()
        sync_directory(target.parent)
        journal.write("committed", tx=tx, target=str(target), state=metadata(target))
        return {"target": str(target), "sha256": digest, "after": metadata(target)}
    except BaseException as exc:
        # If publication occurred, keep the backup unless rollback is proven
        # safe. Uncertain paths are never overwritten or auto-adopted.
        if published is not None and backup.exists():
            try:
                restore_backup(target, backup, published, expected, digest, journal, tx)
            except BaseException as recovery:
                journal.write("recovery_required", tx=tx, target=str(target), backup=str(backup),
                              error_type=type(exc).__name__, recovery_error=str(recovery))
                raise RuntimeError(f"Stop: retained rollback copy at {backup}") from exc
        for path, identity in created.items():
            if path.exists():
                # Never delete a current target, only our exact temporary inode.
                current = metadata(path)
                if all(current[k] == identity[k] for k in GUARD) and prep.sha256(path) == digest:
                    path.unlink()
                else:
                    journal.write("retained_uncertain_temporary", tx=tx, path=str(path))
        sync_directory(target.parent)
        journal.write("aborted", tx=tx, target=str(target), error_type=type(exc).__name__, error=str(exc))
        raise
    finally:
        os.close(target_fd)


def active_paths() -> dict[str, list[dict]]:
    result = subprocess.run(["lsof", "-nP", "-Fpcn"], capture_output=True, text=True)
    require(result.returncode == 0 and not result.stderr, "Active-reader inspection failed")
    opened = {}
    pid = command = None
    for line in result.stdout.splitlines():
        if line.startswith("p"):
            pid = line[1:]
        elif line.startswith("c"):
            command = line[1:]
        elif line.startswith("n"):
            opened.setdefault(line[1:], []).append({"pid": pid, "command": command})
    return opened


def refuse_active(opened: dict, paths: list[str], journal: Journal) -> None:
    matches = sorted(set(opened).intersection(paths))
    if matches:
        journal.write("active_readers_detected", matches=[{"path": p, "readers": opened[p]} for p in matches])
        raise RuntimeError("Active consumer appeared; stop")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plan", type=Path, required=True)
    parser.add_argument("--expected-plan-sha256", required=True)
    parser.add_argument("--journal", type=Path, required=True)
    parser.add_argument("--summary", type=Path, required=True)
    parser.add_argument("--lock", type=Path, required=True)
    parser.add_argument("--start-group", type=int, default=0)
    parser.add_argument("--group-count", type=int)
    parser.add_argument("--execute", action="store_true")
    args = parser.parse_args()
    require(args.execute and sys.platform == "darwin", "Explicit --execute on macOS is required")
    require(prep.sha256(args.plan) == args.expected_plan_sha256, "Plan digest differs")
    require(not args.summary.exists() and not args.journal.exists(), "Use new journal/summary paths")
    plan = json.loads(args.plan.read_text())
    root = Path(__file__).resolve().parents[1]
    allowed = [root / "tmp", root.parent / "dvbfixer-pdbfixer-research/tmp"]
    registration = subprocess.run(["git", "worktree", "list", "--porcelain"], cwd=root, capture_output=True, text=True, check=True).stdout
    nested = [Path(line[9:]) for line in registration.splitlines() if line.startswith("worktree ") and any(Path(line[9:]).is_relative_to(p) for p in allowed)]
    groups = plan["groups"][args.start_group:args.start_group + args.group_count if args.group_count is not None else None]
    require(args.start_group >= 0 and (args.group_count is None or args.group_count > 0) and bool(groups), "Invalid group range")
    all_paths = []
    for group in groups:
        for entry in [group["canonical"], *group["targets"]]:
            path = Path(entry["path"])
            require(prep.blocked_scope(path, allowed, nested) is None, "Path outside approved data scope")
            validate_parents(path)
            require(not any((parent / "bundle.json").exists() for parent in path.parents if any(parent.is_relative_to(p) for p in allowed)), "New committed bundle subtree refused")
            all_paths.append(entry["path"])
    require(len(all_paths) == len(set(all_paths)), "Overlapping plan paths")
    lock_fd = os.open(args.lock, os.O_RDWR | os.O_CREAT | os.O_NOFOLLOW, 0o600)
    fcntl.flock(lock_fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
    journal = Journal(args.journal)
    before = shutil.disk_usage(root).free
    summary = {"status": "running", "plan_sha256": args.expected_plan_sha256,
               "started_at": now(), "start_group": args.start_group, "groups_requested": len(groups),
               "files_committed": 0, "groups_completed": 0, "free_bytes_before": before,
               "unique_paths_removed": 0, "target_allocation_upper_bound": sum(g["target_allocated_bytes_upper_bound"] for g in groups)}
    def cancel(signum, frame):
        raise KeyboardInterrupt(f"Signal {signum}; rollback current transaction")
    old_term = signal.signal(signal.SIGTERM, cancel)
    try:
        journal.write("run_started", **summary, tool_sha256=prep.sha256(Path(__file__)))
        pending = set(all_paths)
        opened = active_paths()
        refuse_active(opened, sorted(pending), journal)
        checked_at = time.monotonic()
        for index, group in enumerate(groups):
            require(shutil.disk_usage(root).free >= 512 * 1024**2, "Headroom below 512 MiB; stop without releasing uncertain artifacts")
            if index and (index % 32 == 0 or time.monotonic() - checked_at > 15):
                opened = active_paths()
                # Finished files are never touched again. Readers/indexers of
                # those paths do not authorize or block remaining replacements.
                refuse_active(opened, sorted(pending), journal)
                checked_at = time.monotonic()
            canonical = group["canonical"]
            source = Path(canonical["path"])
            source_fd = open_verified(source, canonical, group["sha256"])
            try:
                for target in group["targets"]:
                    replace_one(source, source_fd, canonical, Path(target["path"]), target, group["sha256"], journal)
                    summary["files_committed"] += 1
                require(hash_fd(source_fd) == group["sha256"], "Canonical changed during group")
                guard(source, canonical)
            finally:
                os.close(source_fd)
            summary["groups_completed"] += 1
            pending.difference_update(entry["path"] for entry in [canonical, *group["targets"]])
            journal.write("group_completed", group=args.start_group + index,
                          files_committed=summary["files_committed"], free_bytes=shutil.disk_usage(root).free)
        summary["status"] = "completed"
    except BaseException as exc:
        summary["status"] = "stopped_or_partial"
        summary["error_type"] = type(exc).__name__
        summary["error"] = str(exc)
        raise
    finally:
        summary["completed_at"] = now()
        summary["free_bytes_after"] = shutil.disk_usage(root).free
        summary["observed_free_space_delta_bytes"] = summary["free_bytes_after"] - before
        journal.write("run_finished", **summary)
        journal.close()
        with args.summary.open("x") as stream:
            json.dump(summary, stream, indent=2, ensure_ascii=False)
            stream.write("\n")
            stream.flush()
            os.fsync(stream.fileno())
        signal.signal(signal.SIGTERM, old_term)
        os.close(lock_fd)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
