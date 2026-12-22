"""Frozen retrospective ARG donor-weight normalization on historical passing fits."""

import csv
import json
import math
import sys
from itertools import groupby
from pathlib import Path
from statistics import median

from scripts import arg_medoid as archive

ROOT = Path("tmp/arg-angle-scale-01")
PINS = {
    "arg-donor-angle-choices": "bbf009aeb97dfe1f543dbd5df4dd858d9574d9bd88dbf23a1da6af2e25d7017c",
    "arg-terms-choices": "8a60cb81efb7e2199e465e159089959dbc381fcac3eb503340121b0cd043df31",
    "shortlist-all": archive.PINS["shortlist-all"],
}
ARMS = ("control", "mask", "global")
RULE = """Historical 263 passing poses, 34 masks. Maximize radial - 4*after + 2*M,
first in original order wins ties. Control M=binary. Primary M=archived linear
donor-angle matching weight times sum(binary)/sum(weighted) within mask;
secondary same across all poses. Zero denominator uses binary in that scope.
Freeze every score and winner before archived downstream join by source/index/staged SHA.
Primary paired full gains/losses vs control (quality and symmetric RMSD <=1 A).
Also quality, broad per ccd_pairs, medians and paired symmetric/exact RMSD changes
(candidate minus control). No new poses, preparation, tuning or reserved cases."""


def plan():
    return dict(rule=RULE, pins=PINS, script=archive.sha(Path(__file__).read_bytes()))


def load(name):
    data = Path(f"docs/research/{name}-2026-12-22.csv").read_bytes()
    if archive.sha(data) != PINS[name]:
        raise ValueError("archive drift")
    return list(csv.DictReader(data.decode().splitlines()))


def factor(rows):
    weight = math.fsum(float(r["weighted"]) for r in rows)
    return sum(int(r["binary"]) for r in rows) / weight if weight else None


def score(group, pooled):
    for arm, scale in (("mask", factor(group)), ("global", pooled)):
        for r in group:
            m = int(r["binary"]) if scale is None else float(r["weighted"]) * scale
            r[arm + "_factor"] = "binary" if scale is None else scale
            r[arm] = float(r["base"]) + 2 * m
    for arm in ARMS:
        winner = max(group, key=lambda r: float(r[arm]))
        for r in group:
            pick = int(r is winner)
            if arm == "control" and int(r["pick_control"]) != pick:
                raise ValueError("control winner drift")
            r["pick_" + arm] = pick


def freeze(root):
    root.mkdir()
    (root / "plan.json").write_text(json.dumps(plan(), indent=2))
    rows = load("arg-donor-angle-choices")
    terms = {r["staged_sha"]: r for r in load("arg-terms-choices")}
    for r in rows:
        t = terms.pop(r["staged_sha"])
        r["radial"] = t["radial"]
        r["after"] = -float(t["steric"]) / 4
        base = float(r["radial"]) - 4 * r["after"]
        if (
            any(t[k] != r[k] for k in ("source_sha", "index", "position"))
            or base != float(r["base"])
            or base + 2 * int(r["binary"]) != float(r["control"])
        ):
            raise ValueError("pose drift")
    seen = set()
    pooled = factor(rows)
    for digest, items in groupby(rows, key=lambda r: r["source_sha"]):
        group = list(items)
        positions = [int(r["position"]) for r in group]
        if digest in seen or positions != sorted(set(positions)):
            raise ValueError("order drift")
        seen.add(digest)
        score(group, pooled)
    if terms or len(rows) != 263 or len(seen) != 34:
        raise ValueError("coverage")
    archive.write(root / "choices.csv", rows)
    print(archive.seal(root))


def key(r):
    return r["source_sha"], r["index"], r["staged_sha"]


def evaluate(root, seal):
    if archive.seal(root) != seal or json.loads((root / "plan.json").read_bytes()) != plan():
        raise ValueError("seal")
    from scripts.ccd_pairs import broad, hit, quality

    evidence = {key(r): r for r in load("shortlist-all")}
    results = []
    with (root / "choices.csv").open() as stream:
        for digest, items in groupby(csv.DictReader(stream), key=lambda r: r["source_sha"]):
            group = list(items)
            for arm in ARMS:
                [pick] = [r for r in group if r["pick_" + arm] == "1"]
                e = evidence[key(pick)]
                row = dict(
                    source_sha=digest,
                    case=e["case"],
                    panel=e["panel"],
                    arm=arm,
                    index=pick["index"],
                    staged_sha=pick["staged_sha"],
                    full=int(hit(e)),
                    quality=int(quality(e)),
                    broad=int(broad(e)),
                    sym=float(e["sym_rmsd"]),
                    exact=float(e["exact_rmsd"]),
                )
                if arm == "control":
                    control = row
                row["control_index"] = control["index"]
                row["changed"] = int(key(row) != key(control))
                for k in ("full", "quality", "broad", "sym", "exact"):
                    row["delta_" + k] = row[k] - control[k]
                results.append(row)
    archive.write(root / "results.csv", results)
    summary = {}
    for arm in ARMS:
        subset = [r for r in results if r["arm"] == arm]
        stats = {k: sum(r[k] for r in subset) for k in ("changed", "full", "quality", "broad")}
        for k in ("sym", "exact"):
            stats["median_" + k] = median(r[k] for r in subset)
        summary[arm] = stats
    print(json.dumps(summary, indent=2))
    (root / "summary.json").write_text(json.dumps(summary, indent=2))
    files = ("plan.json", "choices.csv", "results.csv", "summary.json")
    (root / "SHA256SUMS").write_text(
        "".join(f"{archive.sha((root / f).read_bytes())}  {f}\n" for f in files)
    )


if __name__ == "__main__":
    if len(sys.argv) == 1:
        freeze(ROOT)
    else:
        evaluate(ROOT, sys.argv[1])
