#!/usr/bin/env python3
"""Read-only, macOS/POSIX local storage inventory; JSON goes to stdout.

Never follows directory symlinks, runs environment interpreters, downloads assets,
or deletes anything. Hashing large files is opt-in and may take several minutes.
The report contains local paths and worktree filenames; review before publishing.
"""

from __future__ import annotations

import argparse
from collections import Counter
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import shutil
import stat
import subprocess
import sys


def command(args: list[str], cwd: Path) -> dict:
    result = subprocess.run(
        args, cwd=cwd, capture_output=True, text=True, check=False,
        env={**os.environ, "GIT_OPTIONAL_LOCKS": "0"},
    )
    return {"argv": args, "returncode": result.returncode,
            "stdout": result.stdout, "stderr": result.stderr}


def digest(path: Path) -> str:
    value = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(4 * 1024**2), b""):
            value.update(block)
    return value.hexdigest()


def scan(path: Path, hash_large: bool) -> dict:
    result = {"path": str(path), "exists": path.exists(), "errors": [],
              "files": 0, "logical_bytes": 0, "allocated_bytes_unique_inode": 0,
              "large_files": [], "symlinks": 0}
    if not path.exists():
        return result
    seen = set()
    extensions = Counter()
    children = Counter()
    environments = []

    def error(exc: OSError) -> None:
        result["errors"].append(str(exc))

    for directory, dirs, files in os.walk(path, followlinks=False, onerror=error):
        base = Path(directory)
        if "conda-meta" in dirs:
            environments.append(base)
        for name in files + dirs:
            item = base / name
            try:
                info = item.lstat()
                if stat.S_ISLNK(info.st_mode):
                    result["symlinks"] += 1
                    continue
                if not stat.S_ISREG(info.st_mode):
                    continue
                result["files"] += 1
                result["logical_bytes"] += info.st_size
                extensions[item.suffix or "<none>"] += info.st_size
                identity = (info.st_dev, info.st_ino)
                allocated = info.st_blocks * 512
                if identity not in seen:
                    result["allocated_bytes_unique_inode"] += allocated
                    children[item.relative_to(path).parts[0]] += allocated
                    seen.add(identity)
                if info.st_size >= 200 * 1024**2:
                    row = {"path": str(item), "bytes": info.st_size,
                           "allocated_bytes": allocated, "device": info.st_dev,
                           "inode": info.st_ino, "nlink": info.st_nlink,
                           "mtime_ns": info.st_mtime_ns}
                    if hash_large:
                        row["sha256"] = digest(item)
                        after = item.stat()
                        row["stable_during_hash"] = (
                            after.st_size, after.st_mtime_ns, after.st_ino
                        ) == (info.st_size, info.st_mtime_ns, info.st_ino)
                    result["large_files"].append(row)
            except OSError as exc:
                error(exc)
    result["large_files"].sort(key=lambda row: row["path"])
    result["top_children_allocated_bytes"] = dict(children.most_common(25))
    result["top_extensions_logical_bytes"] = dict(extensions.most_common(15))
    result["environments"] = [environment(p) for p in sorted(environments)]
    return result


def environment(prefix: Path) -> dict:
    """Record package identities, not license/configuration contents or tokens."""
    packages = []
    errors = []
    for record in sorted((prefix / "conda-meta").glob("*.json")):
        try:
            data = json.loads(record.read_text())
            packages.append({key: data.get(key) for key in
                             ("name", "version", "build", "sha256", "md5")})
        except (OSError, ValueError) as exc:
            errors.append(f"{record}: {exc}")
    history = prefix / "conda-meta/history"
    return {"prefix": str(prefix), "conda_packages": packages, "errors": errors,
            "history_sha256": digest(history) if history.is_file() else None,
            "restore_tested_by_this_audit": False,
            "pip_packages_exported": False}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--hash-large", action="store_true")
    args = parser.parse_args()
    root = args.root.resolve()
    worktrees = command(["git", "worktree", "list", "--porcelain"], root)
    states = []
    for block in worktrees["stdout"].strip().split("\n\n"):
        lines = block.splitlines()
        if not lines or not lines[0].startswith("worktree "):
            continue
        path = Path(lines[0][9:])
        state = {"registration": block, "path": str(path)}
        # A prunable registration can point to a reused non-repository directory.
        if (path / ".git").exists():
            state["status"] = command(
                ["git", "status", "--porcelain=v1", "--untracked-files=normal"], path)
            state["diff_stat"] = command(["git", "diff", "HEAD", "--stat"], path)
        states.append(state)
    branches = []
    refs = command(["git", "for-each-ref", "--format=%(refname:short)",
                    "refs/heads/"], root)
    for branch in refs["stdout"].splitlines():
        branches.append({"name": branch,
                         "counts_main_then_branch": command(
                             ["git", "rev-list", "--left-right", "--count",
                              f"main...{branch}"], root)})
    paths = [root / name for name in
             (".artifacts", "tmp", "models", "dvbfixer", "test",
              "gui/structures", "gui/node_modules", "tests/fixtures", ".git")]
    paths += [root.parent / "dvbfixer-pdbfixer-research",
              root.parent / "dvbfixer-gui-usability"]
    # Shared package caches are deliberately not walked or modified.
    paths += [Path.home() / "micromamba/envs" / name for name in
              ("dvbfixer", "dvbfixer-protpardelle-apple")]
    receipts = {}
    for name in ("boltz-assets-attempt02.json", "protenix-assets.json",
                 "downloaded-assets.json"):
        path = root / "tmp/mac-reconstruction-2026-11-11" / name
        if path.is_file():
            receipts[str(path.relative_to(root))] = {
                "sha256": digest(path), "records": json.loads(path.read_text())}
    engines = []
    engine_root = root / ".artifacts/mac-reconstruction-2026-11-11/engines"
    if engine_root.is_dir():
        for path in sorted(engine_root.iterdir()):
            if (path / ".git").exists():
                patch = command(["git", "diff", "HEAD", "--binary"], path)
                engines.append({
                    "path": str(path),
                    "head": command(["git", "rev-parse", "HEAD"], path),
                    "status": command(["git", "status", "--porcelain=v1",
                                       "--untracked-files=all"], path),
                    "tracked_diff_sha256": hashlib.sha256(
                        patch["stdout"].encode()).hexdigest(),
                    "diff_returncode": patch["returncode"],
                    "diff_saved": False,
                })
    fixtures = []
    for line in (root / "tests/fixtures/MANIFEST.sha256").read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        expected, name = line.split(maxsplit=1)
        path = root / name.lstrip("*")
        actual = digest(path) if path.is_file() else None
        fixtures.append({"path": name, "expected_sha256": expected,
                         "sha256": actual, "matches": actual == expected})
    fixture_hashes = {}
    for row in fixtures:
        if row["matches"]:
            fixture_hashes.setdefault(row["sha256"], []).append(row["path"])
    local_inputs = []
    for base, _, files in os.walk(root / "test", followlinks=False):
        for name in sorted(files):
            path = Path(base) / name
            if path.is_symlink() or path.suffix.lower() not in (
                ".pdb", ".fasta", ".fa", ".faa", ".cif", ".mmcif"
            ):
                continue
            value = digest(path)
            local_inputs.append({"path": str(path.relative_to(root)),
                                 "bytes": path.stat().st_size, "sha256": value,
                                 "exact_fixture_matches": fixture_hashes.get(value, []),
                                 "role": "unclassified; may include generated outputs"})
    report = {
        "schema_version": 1, "generated_at": datetime.now(timezone.utc).isoformat(),
        "root": str(root), "large_file_hashing": args.hash_large,
        "cleanup_performed": False, "deletion_authorized": False,
        "limitations": ["Not a backup; filenames and hashes cannot restore data.",
                        "No download, environment restore or scientific replay tested.",
                        "Inode accounting is per root; roots can share hardlinks.",
                        "APFS clones, compression and snapshots obscure reclaimed space.",
                        "Live scan is not an atomic filesystem snapshot.",
                        "Untracked Git directories are summarized, not recursive backups.",
                        "Only files >=200 MiB are individually inventoried and hashed.",
                        "Symlinks are counted but not followed or individually listed."],
        "disk_usage": dict(zip(("total", "used", "free"), shutil.disk_usage(root))),
        "head": command(["git", "rev-parse", "HEAD"], root),
        "refs": command(["git", "show-ref"], root),
        "remote_heads_live": command(["git", "ls-remote", "--heads", "origin"], root),
        "worktrees": states, "branches": branches, "asset_receipts": receipts,
        "engine_checkouts": engines,
        "fixture_manifest_verification": fixtures,
        "local_test_structure_comparison": local_inputs,
        "roots": [scan(path, args.hash_large) for path in paths],
    }
    json.dump(report, sys.stdout, indent=2, ensure_ascii=False)
    print()


if __name__ == "__main__":
    main()
