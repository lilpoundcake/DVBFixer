"""Symmetric threefold torsion control on the frozen ten-start ARG fits."""

import csv
import json
import math
import sys
from itertools import groupby
from pathlib import Path

from scripts import arg_medoid as archive
from scripts.arg_angle_scale import key, load
from scripts.ccd_pairs import broad, hit, quality
from scripts.shortlist_trial import FIT, FIT_SHA, old

RULE = """34 historical ARG masks, 263 passing ten-start fits. Read N, CA, CB
from masked input and six rounded candidate atoms. Penalty = sum over chi1-4
of 1-cos(3*(chi-60 degrees)). Control frozen score, primary control minus
penalty, secondary negative penalty alone. Earliest position breaks ties.
Seal before outcome join. Paired full gains/losses, broad, quality, symmetric
and exact RMSD. No new fits, preparation, weight tuning or licensed data."""
ARMS = ("control", "combined", "alone")


def penalty(angles):
    if len(angles) != 4 or not all(map(math.isfinite, angles)):
        raise ValueError("invalid torsions")
    return math.fsum(1 - math.cos(math.radians(3 * (x - 60))) for x in angles)


def plan():
    return dict(
        rule=RULE,
        script=archive.sha(Path(__file__).read_bytes()),
        fit=FIT_SHA,
        terms=archive.sha(Path("docs/research/arg-terms-choices-2026-12-22.csv").read_bytes()),
        downstream=archive.PINS["shortlist-all"],
    )


def candidates():
    terms = load("arg-terms-choices")
    files = json.loads(old.checked(FIT / "freeze.json", FIT_SHA))["files"]
    for case, data, site in old.masks():
        d = case["source_sha"]
        grid = json.loads(old.checked(FIT / f"{d}.json", files.pop(d)))
        atoms = old.panel.inventory(data)
        frame = {n: old.panel.xyz(atoms[*site, n]) for n in ("N", "CA", "CB")}
        if any((*site, n) in atoms for n in old.light.NAMES):
            raise ValueError("mask drift")
        for r in terms:
            if r["source_sha"] != d:
                continue
            fit = grid[int(r["index"])]["fit"]
            if fit["issues"] or fit["index"] != r["index"] or fit["output_sha"] != r["staged_sha"]:
                raise ValueError("fit drift")
            pose = fit["candidate"]
            if set(pose) != set(old.light.NAMES):
                raise ValueError("candidate atoms")
            angles = old.seed.angles(frame | pose)
            yield dict(
                source_sha=d,
                index=r["index"],
                staged_sha=r["staged_sha"],
                position=r["position"],
                control=r["control"],
                **{f"chi{i}": float(x) for i, x in enumerate(angles, 1)},
            )
    if files:
        raise ValueError("unused masks")


def score(rows):
    for r in rows:
        p = penalty([float(r[f"chi{i}"]) for i in range(1, 5)])
        r.update(combined=float(r["control"]) - p, alone=-p)
    for arm in ARMS:
        best = max(rows, key=lambda r: float(r[arm]))
        for r in rows:
            r["pick_" + arm] = int(r is best)


def freeze(root):
    root.mkdir()
    (root / "plan.json").write_text(json.dumps(plan(), indent=2))
    rows = list(candidates())
    if len(rows) != 263 or len({key(r) for r in rows}) != 263:
        raise ValueError("coverage")
    for _, items in groupby(rows, key=lambda r: r["source_sha"]):
        group = list(items)
        positions = [int(r["position"]) for r in group]
        if positions != sorted(set(positions)):
            raise ValueError("order")
        score(group)
    archive.write(root / "choices.csv", rows)
    print(archive.seal(root))


def report(root, pin):
    if archive.seal(root) != pin or json.loads((root / "plan.json").read_bytes()) != plan():
        raise ValueError("seal")
    evidence = {key(r): r for r in archive.read("shortlist-all")}
    results = []
    with (root / "choices.csv").open() as stream:
        for d, items in groupby(csv.DictReader(stream), key=lambda r: r["source_sha"]):
            group = list(items)
            for arm in ARMS:
                [winner] = [r for r in group if r["pick_" + arm] == "1"]
                ordered = sorted(group, key=lambda r: -float(r[arm]))
                if winner is not ordered[0]:
                    raise ValueError("winner")
                w = evidence[key(winner)]
                rank = next((i for i, r in enumerate(ordered, 1) if hit(evidence[key(r)])), "")
                results.append(
                    dict(
                        source_sha=d,
                        case=w["case"],
                        panel=w["panel"],
                        arm=arm,
                        index=w["index"],
                        staged_sha=w["staged_sha"],
                        broad=int(broad(w)),
                        quality=int(quality(w)),
                        full=int(hit(w)),
                        first_full=rank,
                        sym=w["sym_rmsd"],
                        exact=w["exact_rmsd"],
                    )
                )
    if len(results) != 102:
        raise ValueError("mask coverage")
    archive.write(root / "results.csv", results)


if __name__ == "__main__":
    root = Path(sys.argv[1])
    if len(sys.argv) == 2:
        freeze(root)
    else:
        report(root, sys.argv[2])
