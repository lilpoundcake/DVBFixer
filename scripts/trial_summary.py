"""Pair frozen ARG trials by mask and reuse the first preparation of each stage."""

import csv
import statistics
import sys
from pathlib import Path

from scripts.trial_transfer import write


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def development():
    rows = read(Path("tmp/trial-control-01/analytical/paired.csv"))
    cache = {}
    for folder, method in [
        ("rank-h-01", "contacts"),
        ("trial-combined-replay-01", "combined"),
        ("trial-plane-grid-01", "planar"),
        ("trial-fixed-replay-01", "fixed-combined"),
    ]:
        for r in read(Path("tmp") / folder / "analytical/paired.csv"):
            if folder == "rank-h-01" and r["method"] != "contacts":
                continue
            old = cache.setdefault(r["staged_sha"], r)
            if any(old[k] != r[k] for k in ("case", "source_sha", "sym_rmsd", "dat_sha")):
                raise ValueError("inconsistent stage")
            rows.append(dict(old, method=method, index=r["index"]))
    return rows


def transfer(folder):
    paired = {(r["method"], r["source_sha"]): r for r in read(folder / "analytical/paired.csv")}
    rows = []
    for name in ("support", "radial", "planar", "combined", "controls"):
        for r in read(folder / f"{name}.csv"):
            key = r["method"], r["source_sha"]
            rows.append(paired.pop(key) if r.get("pdb_sha") else r)
    if paired:
        raise ValueError("unmatched readback")
    return rows


def summarize(rows):
    groups = {}
    for r in rows:
        group = groups.setdefault(r["method"], {})
        if r["source_sha"] in group:
            raise ValueError("duplicate mask")
        group[r["source_sha"]] = r
    for method, group in groups.items():
        if group.keys() != groups["legacy"].keys():
            raise ValueError("incomplete cohort")
        scores = [float(r["sym_rmsd"]) for r in group.values() if r.get("sym_rmsd")]
        print(
            method,
            len(scores),
            statistics.median(scores) if scores else None,
            sum(s <= 1 for s in scores),
        )
        for failure, site, local in (
            ("failed", "before_site", "local"),
            ("after_failed", "after_site", "after_local"),
        ):
            published = [r for r in group.values() if r.get("pdb_sha")]
            passes = [r for r in published if not r[failure]]
            complete = [r for r in passes if r[site] == "1" and r[local] == "0"]
            print(
                failure,
                len(published),
                len(passes),
                sum(int(r[local]) for r in published),
                len(complete),
                sum(float(r["sym_rmsd"]) <= 1 for r in complete),
            )
        for arm in ("legacy", "shared-heavy"):
            diffs = [
                float(r["sym_rmsd"]) - float(groups[arm][k]["sym_rmsd"])
                for k, r in group.items()
                if not r["failed"] and not groups[arm][k]["failed"]
            ]
            if diffs:
                print(
                    arm,
                    len(diffs),
                    sum(d < 0 for d in diffs),
                    sum(d > 0 for d in diffs),
                    statistics.mean(diffs),
                )


if __name__ == "__main__":
    rows = development() if sys.argv[1] == "development" else transfer(Path(sys.argv[1]))
    summarize(rows)
    write(Path(sys.argv[2]), rows)
