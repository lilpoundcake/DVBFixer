"""Post hoc torsion coverage of the fixed ten-start pool, without reselection."""

import csv
import json
import sys
from pathlib import Path

from scripts import arg_chi_audit as audit
from scripts import arg_medoid as trial
from scripts.shortlist_trial import FIT, FIT_SHA, old


def coverage(rows):
    (winner,) = [r for r in rows if r["winner"]]
    return dict(
        source_sha=winner["source_sha"],
        case=winner["case"],
        sym_available=int(any(r["sym"] <= 1 for r in rows)),
        **{f"available{i}": max(r[f"through{i}"] for r in rows) for i in range(1, 5)},
        **{f"selected{i}": winner[f"through{i}"] for i in range(1, 5)},
    )


def evaluate(root):
    root.mkdir()
    files = json.loads(old.checked(FIT / "freeze.json", FIT_SHA))["files"]
    attempts = trial.read("shortlist-attempts")
    winners = old.checked(audit.DOC / "arg-budget-choices-2026-12-22.csv", audit.CHOICES)
    selected = {
        r["source_sha"]: r["staged_sha"]
        for r in csv.DictReader(winners.decode().splitlines())
        if r["budget"] == "10"
    }
    evidence = {
        (r["source_sha"], r["index"], r["staged_sha"]): r for r in trial.read("shortlist-all")
    }
    poses = []
    summary = []
    for case, data, site in old.masks():
        d = case["source_sha"]
        grid = json.loads(old.checked(FIT / f"{d}.json", files.pop(d)))
        ref = old.panel.inventory(old.checked(case["parent"], case["parent_sha"]))
        parent = {n: old.panel.xyz(ref[*site, n]) for n in (*audit.ANCHORS, *old.light.NAMES)}
        fixed = old.panel.inventory(data)
        frame = {n: old.panel.xyz(fixed[*site, n]) for n in audit.ANCHORS}
        if any(frame[n] != parent[n] for n in frame):
            raise ValueError("anchor drift")
        group = []
        winner = selected.pop(d)
        for r in attempts:
            if (
                r["source_sha"] != d
                or r["arm"] != "fifteen"
                or int(r["position"]) > 10
                or r["issues"]
            ):
                continue
            fit = grid[int(r["index"])]["fit"]
            if fit["issues"] or fit["index"] != r["index"] or fit["output_sha"] != r["staged_sha"]:
                raise ValueError("fit drift")
            pose = fit["candidate"]
            sym = audit.distances(pose, parent)[1]
            record = evidence.pop((d, r["index"], r["staged_sha"]))
            if not abs(sym - float(record["sym_rmsd"])) < 1e-6:
                raise ValueError("reference mismatch")
            group.append(
                dict(
                    source_sha=d,
                    case=case["label"],
                    index=r["index"],
                    staged_sha=r["staged_sha"],
                    winner=int(winner == r["staged_sha"]),
                    sym=sym,
                    **audit.metrics(old.seed.angles(frame | pose), old.seed.angles(parent)),
                )
            )
        poses.extend(group)
        summary.append(coverage(group))
    if files or selected or len(poses) != 263 or len(summary) != 34:
        raise ValueError("panel coverage")
    trial.write(root / "poses.csv", poses)
    trial.write(root / "coverage.csv", summary)


if __name__ == "__main__":
    evaluate(Path(sys.argv[1]))
