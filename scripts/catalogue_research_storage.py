#!/usr/bin/env python3
"""Catalogue research/branch evidence without checkout, cleanup or scientific runs.

Writes a JSON report and compressed per-file manifest to explicit NEW paths.
Local paths/filenames are private inspection evidence; review before publication.
"""

from __future__ import annotations

import argparse
import base64
from collections import Counter, defaultdict
import csv
from datetime import datetime, timezone
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import stat
import subprocess
import tarfile


def git(root: Path, *args: str) -> str:
    result = subprocess.run(
        ["git", *args], cwd=root, capture_output=True, check=False,
        env={**os.environ, "GIT_OPTIONAL_LOCKS": "0"},
    )
    if result.returncode:
        raise RuntimeError(f"git {args}: {result.stderr.decode(errors='replace')}")
    return result.stdout.decode(errors="replace")


def digest(path: Path, algorithm: str = "sha256") -> bytes:
    value = hashlib.new(algorithm)
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(4 * 1024**2), b""):
            value.update(block)
    return value.digest()


def fingerprint(info: os.stat_result) -> tuple:
    return info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns


def branch_catalogue(root: Path) -> tuple[list, dict]:
    refs = git(root, "for-each-ref", "--format=%(refname:short)\t%(objectname)\t%(upstream)", "refs/heads/")
    pinned = [line.split("\t") for line in refs.splitlines()]
    main = next(row[1] for row in pinned if row[0] == "main")
    branches = []
    documents = {}
    trees = {}
    for name, tip, upstream in pinned:
        entries = []
        for record in git(root, "ls-tree", "-rlz", tip).split("\0"):
            if not record:
                continue
            metadata, path = record.split("\t", 1)
            mode, kind, oid, size = metadata.split()
            if kind != "blob":
                continue
            entries.append({"path": path, "git_blob": oid, "bytes": int(size)})
            narrative = path.startswith(("docs/research/", "docs/plans/", "deploy/")) or path in ("AGENTS.md", "ARCHITECTURE.md")
            if narrative and Path(path).suffix in (".md", ".json", ".toml", ".txt", ".tsv"):
                doc = documents.setdefault(oid, {"git_blob": oid, "bytes": int(size), "locations": []})
                doc["locations"].append({"branch": name, "commit": tip, "path": path})
        trees[name] = entries
        cherry = git(root, "cherry", main, tip).splitlines() if tip != main else []
        upstream_tip = git(root, "rev-parse", upstream).strip() if upstream else None
        branches.append({
            "name": name, "commit": tip, "upstream": upstream or None,
            "upstream_commit_local_tracking": upstream_tip,
            "main_only_then_branch_only": [int(n) for n in git(root, "rev-list", "--left-right", "--count", f"{main}...{tip}").split()],
            "upstream_only_then_local_only": [int(n) for n in git(root, "rev-list", "--left-right", "--count", f"{upstream_tip}...{tip}").split()] if upstream_tip else None,
            "unique_commits": git(root, "log", "--format=%H%x09%s", f"{main}..{tip}").splitlines(),
            "cherry_patch_status": cherry,
            "patches_absent_from_main": sum(line.startswith("+") for line in cherry),
            "patches_equivalent_in_main": sum(line.startswith("-") for line in cherry),
            "tracked_files": len(entries), "tracked_logical_bytes": sum(e["bytes"] for e in entries),
        })
    main_paths = {entry["path"]: entry["git_blob"] for entry in trees["main"]}
    for branch in branches:
        branch["changed_research_documents_vs_main"] = [
            entry for entry in trees[branch["name"]]
            if entry["path"].startswith(("docs/research/", "docs/plans/"))
            and main_paths.get(entry["path"]) != entry["git_blob"]
        ]
        branch["tracked_large_files"] = [e for e in trees[branch["name"]] if e["bytes"] >= 1024**2]
    return branches, documents


REFERENCE = re.compile(r"(?<![A-Za-z0-9_])(?:tmp|\.artifacts|test)/[A-Za-z0-9_./+@=\-]+")


def document_references(root: Path, documents: dict) -> list:
    """Read bounded narrative blobs once, without checking out other branches."""
    process = subprocess.Popen(["git", "cat-file", "--batch"], cwd=root,
                               stdin=subprocess.PIPE, stdout=subprocess.PIPE)
    assert process.stdin is not None and process.stdout is not None
    try:
        for oid, doc in documents.items():
            doc["references_scanned"] = doc["bytes"] <= 2 * 1024**2
            if not doc["references_scanned"]:
                doc["reference_skip_reason"] = "blob exceeds 2 MiB bounded text scan"
                continue
            process.stdin.write((oid + "\n").encode())
            process.stdin.flush()
            header = process.stdout.readline().decode().split()
            size = int(header[2])
            data = process.stdout.read(size)
            assert len(data) == size and process.stdout.read(1) == b"\n"
            doc["local_path_mentions"] = sorted(set(REFERENCE.findall(data.decode(errors="replace"))))
    finally:
        process.stdin.close()
        process.stdout.close()
        process.wait()
    return list(documents.values())


def verify_installed_records(prefix: Path) -> dict:
    result = {"prefix": str(prefix), "hashed_files_checked": 0,
              "unhashed_entries": 0, "deviations": [], "errors": []}
    for record in sorted(prefix.glob("lib/python*/site-packages/*.dist-info/RECORD")):
        site = record.parent.parent
        try:
            with record.open(newline="") as stream:
                for name, expected, declared_size in csv.reader(stream):
                    path = site / name
                    if not expected:
                        result["unhashed_entries"] += 1
                        continue
                    try:
                        path.resolve().relative_to(prefix.resolve())
                    except ValueError:
                        result["deviations"].append({"path": str(path), "reason": "RECORD points outside prefix"})
                        continue
                    if not path.is_file():
                        result["deviations"].append({"path": str(path), "reason": "missing"})
                        continue
                    before = path.stat()
                    algorithm, encoded = expected.split("=", 1)
                    actual = base64.urlsafe_b64encode(digest(path, algorithm)).decode().rstrip("=")
                    result["hashed_files_checked"] += 1
                    if actual != encoded or (declared_size and before.st_size != int(declared_size)) or fingerprint(before) != fingerprint(path.stat()):
                        result["deviations"].append({"path": str(path), "reason": "hash, size or state differs", "record": str(record), "expected": expected, "actual": algorithm + "=" + actual})
        except (OSError, ValueError) as exc:
            result["errors"].append({"record": str(record), "error": str(exc)})
    result["meaning"] = "Deviations require inspection, not automatic classification as user edits; unhashed/unlisted files and original installer tampering are not proven absent."
    return result


def working_document_references(path: Path) -> list:
    scope = ("--", "docs/research", "docs/plans", "AGENTS.md")
    names = set(git(path, "ls-files", "--modified", "--others", "--exclude-standard", "-z", *scope).split("\0"))
    names.update(git(path, "diff", "HEAD", "--name-only", "-z", *scope).split("\0"))
    result = []
    for name in sorted(names - {""}):
        file = path / name
        row = {"path": str(file), "exists": file.is_file()}
        if file.is_file() and not file.is_symlink():
            before = file.stat()
            row.update(bytes=before.st_size, sha256=digest(file).hex())
            row["stable_during_hash"] = fingerprint(before) == fingerprint(file.stat())
            if before.st_size <= 2 * 1024**2:
                row["local_path_mentions"] = sorted(set(REFERENCE.findall(file.read_text(errors="replace"))))
            else:
                row["reference_skip_reason"] = "working document exceeds 2 MiB"
        result.append(row)
    return result


def containment(root: Path, branches: list) -> list:
    result = []
    for branch in branches:
        holders = []
        for other in branches:
            if other["name"] == branch["name"]:
                continue
            checked = subprocess.run(["git", "merge-base", "--is-ancestor", branch["commit"], other["commit"]], cwd=root)
            if checked.returncode not in (0, 1):
                raise RuntimeError("Ancestry inspection failed")
            if checked.returncode == 0:
                holders.append(other["name"])
        result.append({"branch": branch["name"], "commit": branch["commit"], "contained_in": holders})
    return result


def enrich_catalogue(root: Path, report: dict, manifest_path: Path) -> None:
    """Derive reference coverage and byte duplicates, never deletion eligibility."""
    mentions = defaultdict(dict)
    for doc in report["branch_documents"]:
        for mention in doc.get("local_path_mentions", []):
            parts = mention.split("/")
            if len(parts) >= 2:
                mentions["/".join(parts[:2])][doc["git_blob"]] = doc
    coverage = []
    for group in report["datasets"]:
        path = Path(group["path"])
        project = root if path.is_relative_to(root) else root.parent / "dvbfixer-pdbfixer-research"
        relative = path.relative_to(project).as_posix()
        docs = list(mentions.get(relative, {}).values())
        group["textual_reference_document_count"] = len(docs)
        locations = [location for doc in docs for location in doc["locations"]]
        group["textually_referencing_branches"] = sorted({item["branch"] for item in locations})
        narratives = [location for location in locations if location["path"].endswith(".md")]
        group["narrative_examples"] = list({(item["path"], item["commit"]): item for item in narratives}.values())[:6]
    for prefix, docs in sorted(mentions.items()):
        candidates = [root / prefix, root.parent / "dvbfixer-pdbfixer-research" / prefix]
        coverage.append({"mentioned_root": prefix, "present_at": [str(p) for p in candidates if p.exists()], "document_blob_count": len(docs)})
    report["mentioned_data_root_coverage"] = coverage
    duplicates = {}
    records = 0
    with gzip.open(manifest_path, "rt", encoding="utf-8") as stream:
        for line in stream:
            entry = json.loads(line)
            records += 1
            if not entry.get("sha256") or not entry.get("stable_during_hash") or not entry["bytes"]:
                continue
            key = entry["sha256"], entry["bytes"]
            value = duplicates.setdefault(key, {"sha256": key[0], "bytes_each": key[1], "paths": [], "path_count": 0, "_inodes": {}})
            value["path_count"] += 1
            if len(value["paths"]) < 12:
                value["paths"].append(entry["path"])
            value["_inodes"][(entry["device"], entry["inode"])] = entry["allocated_bytes"]
    groups = []
    for value in duplicates.values():
        allocations = list(value.pop("_inodes").values())
        if len(allocations) < 2:
            continue
        value["distinct_inodes"] = len(allocations)
        value["theoretical_duplicate_allocated_bytes"] = sum(allocations) - max(allocations)
        groups.append(value)
    groups.sort(key=lambda row: -row["theoretical_duplicate_allocated_bytes"])
    report["exact_byte_duplicates"] = {
        "manifest_records": records, "nonempty_hash_groups_with_distinct_inodes": len(groups),
        "theoretical_duplicate_allocated_bytes": sum(g["theoretical_duplicate_allocated_bytes"] for g in groups),
        "largest_100_groups": groups[:100],
        "warning": "Not reclaimable-space or deletion approval. Equal bytes can have distinct evidence roles; APFS/external links are not resolved. Never hardlink scientific bundles that require single-linked payloads or independently mutable files."}
    for check in report["installed_record_checks"]:
        prefix = Path(check["prefix"])
        listed = set()
        sites = list(prefix.glob("lib/python*/site-packages"))
        for site in sites:
            for record in site.glob("*.dist-info/RECORD"):
                with record.open(newline="") as stream:
                    listed.update(os.path.normpath(str(site / row[0])) for row in csv.reader(stream) if row)
        unlisted = []
        for site in sites:
            for directory, dirs, files in os.walk(site, followlinks=False):
                dirs[:] = [d for d in dirs if d != "__pycache__"]
                for name in files:
                    path = Path(directory) / name
                    if str(path) not in listed and path.suffix not in (".pyc", ".pyo") and name != ".DS_Store":
                        unlisted.append({"path": str(path.relative_to(prefix)), "sha256": digest(path).hex() if path.is_file() and not path.is_symlink() else None})
        check["unlisted_nonbytecode_site_package_files"] = unlisted


class GitParts:
    """Bounded sequential reads of Git blobs; validate each ordered part."""

    def __init__(self, root: Path, commit: str, base: str, parts: list):
        self.root, self.commit, self.base, self.parts = root, commit, base, parts
        self.index = 0
        self.process = None
        self.actual = []
        self.count = 0
        self.hasher = hashlib.sha256()

    def read(self, size: int = -1) -> bytes:
        if size < 0:
            raise ValueError("Unbounded reads are forbidden")
        output = bytearray()
        while len(output) < size and self.index < len(self.parts):
            if self.process is None:
                part = self.parts[self.index]
                self.process = subprocess.Popen(["git", "cat-file", "blob", f"{self.commit}:{self.base}{part['path']}"], cwd=self.root, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
                self.count, self.hasher = 0, hashlib.sha256()
            assert self.process.stdout is not None
            block = self.process.stdout.read(size - len(output))
            if block:
                output.extend(block)
                self.count += len(block)
                self.hasher.update(block)
                continue
            assert self.process.stderr is not None
            error = self.process.stderr.read()
            code = self.process.wait()
            self.process.stdout.close()
            self.process.stderr.close()
            part = self.parts[self.index]
            actual = {"path": part["path"], "bytes": self.count, "sha256": self.hasher.hexdigest()}
            actual["matches"] = code == 0 and not error and self.count == part["size"] and actual["sha256"] == part["sha256"]
            self.actual.append(actual)
            self.process = None
            if not actual["matches"]:
                raise ValueError("Git archive part failed size/hash check")
            self.index += 1
        return bytes(output)

    def close(self) -> None:
        if self.process is not None:
            self.process.terminate()
            self.process.communicate()
            self.process = None


def verify_git_archives(root: Path) -> dict:
    commit = "fd48788fc60a2d4cdfb328c73545d21137cbfc6c"
    base = "docs/research/evidence/mac-reconstruction-2026-11-12/"
    manifest_bytes = git(root, "show", f"{commit}:{base}manifest.json").encode()
    declaration = json.loads(manifest_bytes)
    result = {"commit": commit, "manifest_path": base + "manifest.json",
              "manifest_sha256": hashlib.sha256(manifest_bytes).hexdigest(),
              "checked_at": datetime.now(timezone.utc).isoformat(),
              "cleanup_performed": False, "extraction_performed": False,
              "excluded_original_entries": len(declaration["excluded"]), "studies": []}
    excluded = {entry["path"] for entry in declaration["excluded"]}
    for study in declaration["archives"]:
        expected = {entry["path"]: entry for entry in study["files"]}
        seen = set()
        row = {"study": study["study"], "archive_files": 0, "archive_payload_bytes": 0,
               "archive_mismatches": [], "local_exact": 0, "local_changed_or_unstable": [],
               "local_missing": [], "local_exact_allocated_bytes_single_link": 0}
        parts = GitParts(root, commit, base, study["parts"])
        try:
            with gzip.GzipFile(fileobj=parts) as compressed:
                with tarfile.open(fileobj=compressed, mode="r|") as archive:
                    for member in archive:
                        if member.isdir():
                            continue
                        if not member.isfile() or member.name not in expected or member.name in seen:
                            raise ValueError("Unsafe, duplicate or unexpected archive member")
                        seen.add(member.name)
                        declared = expected[member.name]
                        stream = archive.extractfile(member)
                        assert stream is not None
                        with stream:
                            value = hashlib.file_digest(stream, "sha256").hexdigest()
                        row["archive_files"] += 1
                        row["archive_payload_bytes"] += member.size
                        if value != declared["sha256"] or member.size != declared["size"]:
                            row["archive_mismatches"].append(member.name)
                        local = root / member.name
                        local.resolve().relative_to(root)
                        if local.is_symlink() or not local.is_file():
                            row["local_missing"].append(member.name)
                            continue
                        before = local.stat()
                        local_hash = digest(local).hex()
                        if local_hash == declared["sha256"] and before.st_size == declared["size"] and fingerprint(before) == fingerprint(local.stat()):
                            row["local_exact"] += 1
                            if before.st_nlink == 1:
                                row["local_exact_allocated_bytes_single_link"] += before.st_blocks * 512
                        else:
                            row["local_changed_or_unstable"].append(member.name)
                # Drain decompression to EOF so gzip CRC/trailer is checked too.
                while compressed.read(1024**2):
                    pass
            while parts.read(1024**2):
                pass
            row["parts"] = parts.actual
            row["all_archive_files_verified"] = seen == set(expected) and not row["archive_mismatches"] and all(p["matches"] for p in parts.actual) and len(parts.actual) == len(study["parts"])
        finally:
            parts.close()
        extras = []
        for directory, dirs, files in os.walk(root / "tmp" / study["study"], followlinks=False):
            for name in files:
                path = (Path(directory) / name).relative_to(root).as_posix()
                if path not in expected and path not in excluded:
                    extras.append(path)
        row["uncovered_local_files"] = extras
        result["studies"].append(row)
    return result


def scan_datasets(root: Path, roots: list[Path], manifest) -> tuple[list, list]:
    groups = {}
    errors = []
    pruned = {".git", "node_modules", "__pycache__", ".mypy_cache", ".pytest_cache", ".ruff_cache"}
    for source in roots:
        if not source.exists():
            continue
        for base, dirs, files in os.walk(source, followlinks=False, onerror=lambda exc: errors.append(str(exc))):
            directory = Path(base)
            relative_dir = directory.relative_to(source)
            child = relative_dir.parts[0] if relative_dir.parts else "<root-files>"
            key = str(source / child) if child != "<root-files>" else str(source)
            group = groups.setdefault(key, {"path": key, "source_root": str(source), "files": 0,
                "logical_bytes": 0, "allocated_unique_inode_bytes": 0, "hashed_files": 0,
                "hashed_bytes": 0, "unstable_files": [], "extensions": Counter(),
                "key_files": [], "excluded_subtrees": [], "_inodes": set()})
            # Environment/package caches are classified but their dependency files
            # are not scientific-evidence payloads. The earlier inventory sizes them.
            skip = set(dirs) & pruned
            dependency_root = "conda-meta" in dirs or (directory / "pyvenv.cfg").is_file()
            if dependency_root:
                skip.update(dirs)
            for name in sorted(skip):
                group["excluded_subtrees"].append(str(directory / name))
                dirs.remove(name)
            for name in sorted(files):
                path = directory / name
                try:
                    info = path.lstat()
                    entry = {"path": str(path), "device": info.st_dev, "inode": info.st_ino,
                             "bytes": info.st_size, "mtime_ns": info.st_mtime_ns,
                             "nlink": info.st_nlink, "allocated_bytes": info.st_blocks * 512}
                    if stat.S_ISLNK(info.st_mode):
                        entry["symlink_target"] = os.readlink(path)
                    elif stat.S_ISREG(info.st_mode):
                        group["files"] += 1
                        group["logical_bytes"] += info.st_size
                        group["extensions"][path.suffix or "<none>"] += info.st_size
                        identity = info.st_dev, info.st_ino
                        if identity not in group["_inodes"]:
                            group["allocated_unique_inode_bytes"] += info.st_blocks * 512
                            group["_inodes"].add(identity)
                        rel = str(path.relative_to(root)) if path.is_relative_to(root) else str(path)
                        downloaded = rel.startswith((".artifacts/mac-reconstruction-2026-11-11/assets/", "models/"))
                        # Avoid hashing downloaded-engine object trees or installed dependencies.
                        engine_source = "/engines/" in rel or "/dvbfixer/engine/" in rel
                        if not downloaded and not engine_source:
                            entry["sha256"] = digest(path).hex()
                            entry["stable_during_hash"] = fingerprint(info) == fingerprint(path.stat())
                            group["hashed_files"] += 1
                            group["hashed_bytes"] += info.st_size
                            if not entry["stable_during_hash"]:
                                group["unstable_files"].append(str(path))
                        else:
                            entry["hash_skip_reason"] = "downloaded resource or engine dependency; separate preservation/recovery gate"
                        if re.search(r"summary|declar|protocol|request|manifest|result|\.py$|\.sh$|\.patch$|\.md$", name, re.I):
                            group["key_files"].append(str(path))
                    else:
                        entry["special_file_mode"] = info.st_mode
                    manifest.write(json.dumps(entry, ensure_ascii=False) + "\n")
                except OSError as exc:
                    errors.append(f"{path}: {exc}")
            # Directory symlinks are not visited by os.walk, so retain their names.
            for name in dirs:
                path = directory / name
                if path.is_symlink():
                    manifest.write(json.dumps({"path": str(path), "symlink_target": os.readlink(path), "directory_symlink": True}) + "\n")
    for group in groups.values():
        group.pop("_inodes")
        group["extensions"] = dict(group["extensions"].most_common())
        group["key_file_count"] = len(group["key_files"])
        # Complete paths/hashes remain in the compressed manifest, not huge JSON arrays.
        group["key_files"] = group["key_files"][:60]
    return sorted(groups.values(), key=lambda row: -row["allocated_unique_inode_bytes"]), errors


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--manifest", type=Path)
    parser.add_argument("--archives-only", action="store_true",
                        help="Verify retained Git archives only; no file manifest is written")
    args = parser.parse_args()
    if args.archives_only:
        if args.output.exists():
            raise FileExistsError(args.output)
        root = Path(__file__).resolve().parents[1]
        report = verify_git_archives(root)
        with args.output.open("x") as output:
            json.dump(report, output, indent=2, ensure_ascii=False)
            output.write("\n")
        print(json.dumps({"studies": len(report["studies"]), "all_verified": all(s["all_archive_files_verified"] for s in report["studies"])}))
        return
    if args.manifest is None:
        parser.error("--manifest is required unless --archives-only is selected")
    if args.output.exists() or args.manifest.exists():
        raise FileExistsError("Use new evidence paths; previous evidence must not be overwritten")
    root = Path(__file__).resolve().parents[1]
    branches, documents = branch_catalogue(root)
    report = {"schema_version": 1, "started_at": datetime.now(timezone.utc).isoformat(),
              "root": str(root), "cleanup_performed": False, "branches": branches,
              "branch_containment": containment(root, branches),
              "branch_documents": document_references(root, documents),
              "live_remote_heads": git(root, "ls-remote", "--heads", "origin"),
              "worktree_registration": git(root, "worktree", "list", "--porcelain"),
              "worktrees": [], "limitations": [
                  "Live scan, not an atomic snapshot; branch drift is reported.",
                  "Per-file evidence is a manifest, not a backup or scientific revalidation.",
                  "Dependency directories and Git object stores are excluded from research payload hashing.",
                  "Path mentions are textual evidence, not proven data dependencies.",
                  "Narrative blobs above 2 MiB have metadata only; no content-reference scan.",
                  "Allocated inode accounting is per dataset; nested datasets can share links."]}
    for line in report["worktree_registration"].splitlines():
        if not line.startswith("worktree "):
            continue
        path = Path(line[9:])
        row = {"path": str(path), "repository_present": (path / ".git").exists()}
        if row["repository_present"]:
            row["head"] = git(path, "rev-parse", "HEAD").strip()
            row["status"] = git(path, "status", "--porcelain=v1", "--untracked-files=normal")
            row["diff_stat"] = git(path, "diff", "HEAD", "--stat")
            row["changed_research_documents"] = working_document_references(path)
        report["worktrees"].append(row)
    source_roots = [root / name for name in ("tmp", ".artifacts", "test", "models", "dvbfixer", "gui/structures", "tests/fixtures", "FF")]
    source_roots += [root.parent / "dvbfixer-pdbfixer-research/tmp",
                     root.parent / "dvbfixer-pdbfixer-research/docs"]
    with gzip.open(args.manifest, "xt", encoding="utf-8") as manifest:
        report["datasets"], report["scan_errors"] = scan_datasets(root, source_roots, manifest)
    report["manifest"] = {"path": str(args.manifest), "sha256": digest(args.manifest).hex(), "bytes": args.manifest.stat().st_size}
    report["installed_record_checks"] = [verify_installed_records(path) for path in sorted((root / ".artifacts/mac-reconstruction-2026-11-11/envs").iterdir()) if (path / "pyvenv.cfg").is_file()]
    enrich_catalogue(root, report, args.manifest)
    report["branch_drift"] = [branch["name"] for branch in branches if git(root, "rev-parse", branch["name"]).strip() != branch["commit"]]
    report["completed_at"] = datetime.now(timezone.utc).isoformat()
    with args.output.open("x") as output:
        json.dump(report, output, indent=2, ensure_ascii=False)
        output.write("\n")
    print(json.dumps({"branches": len(branches), "datasets": len(report["datasets"]),
                      "errors": len(report["scan_errors"]), "branch_drift": report["branch_drift"],
                      "manifest_bytes": report["manifest"]["bytes"]}))


if __name__ == "__main__":
    main()
