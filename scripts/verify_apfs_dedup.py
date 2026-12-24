#!/usr/bin/env python3
"""Read-only postflight: rehash every canonical/target, not just trust receipts.

This verifies bytes and filesystem metadata, not scientific quality. The shared
native xattr enumerator reads metadata only; publication code is not imported.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import stat

import prepare_apfs_dedup as prep


def inspect(path: Path, digest: str, expected: dict, exact_identity: dict) -> dict:
    fd = os.open(path, os.O_RDONLY | os.O_NOFOLLOW)
    try:
        before = os.fstat(fd)
        if not stat.S_ISREG(before.st_mode) or before.st_nlink != 1:
            raise RuntimeError(f"Not a single-linked regular file: {path}")
        actual = {"device": before.st_dev, "inode": before.st_ino, "bytes": before.st_size,
                  "mtime_ns": before.st_mtime_ns, "ctime_ns": before.st_ctime_ns,
                  "mode": stat.S_IMODE(before.st_mode), "uid": before.st_uid,
                  "gid": before.st_gid, "flags": getattr(before, "st_flags", 0), "nlink": before.st_nlink}
        for key in ("bytes", "mtime_ns", "mode", "uid", "gid", "flags", "nlink"):
            if actual[key] != expected[key]:
                raise RuntimeError(f"Original ordinary metadata differs ({key}): {path}")
        for key in actual:
            if actual[key] != exact_identity[key]:
                raise RuntimeError(f"Journal/source identity differs ({key}): {path}")
        with os.fdopen(os.dup(fd), "rb") as stream:
            measured = hashlib.file_digest(stream, "sha256").hexdigest()
        if measured != digest:
            raise RuntimeError(f"Content hash differs: {path}")
        if prep.provenance_fingerprint(path) != expected["xattr_fingerprints"]:
            raise RuntimeError(f"Provenance differs: {path}")
        after = os.fstat(fd)
        current = path.lstat()
        guard = lambda info: (info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns, info.st_ctime_ns)
        if guard(before) != guard(after) or guard(after) != guard(current):
            raise RuntimeError(f"Changed during independent readback: {path}")
        return actual
    finally:
        os.close(fd)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plan", type=Path, required=True)
    parser.add_argument("--summary", type=Path, action="append", required=True)
    parser.add_argument("--journal", type=Path, action="append", required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--committed-prefix", action="store_true",
                        help="Verify only whole completed groups of a stopped run; reject partial-group commits")
    parser.add_argument("--completed-union", action="store_true",
                        help="Verify complete plan coverage across paired original runs without relabelling their statuses")
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    plan = json.loads(args.plan.read_text())
    if len(args.summary) != len(args.journal) or (len(args.summary) != 1 and not args.completed_union):
        parser.error("Pair each summary/journal; multiple runs require --completed-union")
    if args.completed_union and args.committed_prefix:
        parser.error("Select prefix or full union, not both")
    plan_hash = prep.sha256(args.plan)
    by_target = {}
    group_indices = set()
    run_evidence = []
    for summary_path, journal_path in zip(args.summary, args.journal):
        summary = json.loads(summary_path.read_text())
        prefix = (args.committed_prefix or args.completed_union) and summary["status"] == "stopped_or_partial"
        if (summary["status"] != "completed" and not prefix) or plan_hash != summary["plan_sha256"]:
            raise RuntimeError("Incomplete run or changed plan")
        with journal_path.open() as stream:
            rows = [json.loads(line) for line in stream]
        commits = [row for row in rows if row["event"] == "committed"]
        if len(commits) != summary["files_committed"]:
            raise RuntimeError("Journal count differs")
        current = {row["target"]: row["state"] for row in commits}
        if len(current) != len(commits) or set(current).intersection(by_target):
            raise RuntimeError("Repeated target in journal/union")
        group_count = summary["groups_completed"] if prefix else summary["groups_requested"]
        if not 0 < group_count <= summary["groups_requested"] or summary["start_group"] < 0:
            raise RuntimeError("Invalid completed-prefix count")
        indices = set(range(summary["start_group"], summary["start_group"] + group_count))
        if indices.intersection(group_indices) or not indices.issubset(range(len(plan["groups"]))):
            raise RuntimeError("Overlapping/out-of-range group scope")
        selected = {entry["path"] for i in indices for entry in plan["groups"][i]["targets"]}
        if set(current) != selected:
            raise RuntimeError("Journal scope differs from selected plan")
        by_target.update(current)
        group_indices.update(indices)
        run_evidence.append({"summary": str(summary_path), "summary_sha256": prep.sha256(summary_path),
                             "journal": str(journal_path), "journal_sha256": prep.sha256(journal_path),
                             "original_run_status": summary["status"], "groups_verified": group_count,
                             "scope": "completed_prefix" if prefix else "whole_run"})
    if args.completed_union and group_indices != set(range(len(plan["groups"]))):
        raise RuntimeError("Union does not cover the full prepared plan")
    groups = [plan["groups"][i] for i in sorted(group_indices)]
    selected = set(by_target)
    checked = 0
    bytes_checked = 0
    seen = set()
    parents = set()
    for group in groups:
        source = group["canonical"]
        for entry, identity in [(source, source), *[(target, by_target[target["path"]]) for target in group["targets"]]]:
            path = Path(entry["path"])
            actual = inspect(path, group["sha256"], entry, identity)
            inode = actual["device"], actual["inode"]
            if inode in seen:
                raise RuntimeError("Paths unexpectedly share inode")
            seen.add(inode)
            if entry is not source and actual["inode"] == entry["inode"]:
                raise RuntimeError("Target was not clone-replaced")
            parents.add(path.parent)
            checked += 1
            bytes_checked += actual["bytes"]
    leftovers = [str(path) for parent in parents for path in parent.glob(".dvbfixer-cow-*")]
    if leftovers:
        raise RuntimeError(f"Retained temporary evidence requires review: {leftovers[:3]}")
    report = {"status": "passed", "verified_at": datetime.now(timezone.utc).isoformat(),
              "verified_scope": "complete_plan_union_of_original_runs" if args.completed_union else ("whole_completed_group_prefix_only" if prefix else "whole_requested_run"),
              "original_runs": run_evidence, "groups_verified": len(group_indices),
              "plan_sha256": plan_hash,
              "canonical_and_target_files_rehashed": checked, "bytes_rehashed": bytes_checked,
              "target_files_verified": len(selected), "all_paths_retained": True,
              "all_content_hashes_match_original": True, "ordinary_metadata_and_provenance_match": True,
              "single_links_distinct_inodes": True, "temporary_artifacts_remaining": [],
              "scientific_quality_revalidation_performed": False}
    with args.output.open("x") as stream:
        json.dump(report, stream, indent=2)
        stream.write("\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
