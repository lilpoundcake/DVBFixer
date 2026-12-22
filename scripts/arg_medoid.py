"""Retrospective selection from ten frozen ARG starts, before outcome readback."""

import csv
import json
import math
import sys
from pathlib import Path

from scripts.ten_bench import sha, verify

RULE = """Live ten_combined, first ten of fifteen, no replacement. Stable descending
refined_bonus on passing fits. Control first, primary medoid among first three,
secondary first five (truncate to available). Minimize sum of unsquared six-atom
direct symmetric RMSDs to the same subset, using rounded candidate coordinates;
ties by score rank. No alignment, averaging or changes to coordinates. Freeze all
choices before reading downstream outcomes. Primary paired full hits over 34;
report losses, broad, quality, exact, symmetric and panels, omit both related
groups as sensitivity. Compare also expected hits under uniform top-k choice.
Historical diagnostic only; no tuning, independent qualification or new H runs."""
PINS = {
    "shortlist-attempts": "ecc4f4ccec3ec2c0d9634116b3cf027f4ac7df1f0ba3120b0317e9524371f8ee",
    "ten-runs": "552eb5faa4baf6cb53937eba9ec2e3420f1ea1253d1e87a8c8fff69780842cde",
    "shortlist-all": "2a1bdb5dbeaeb6adc0bff15b949dde4b62b183ad03ac4747a7201bbb11765eb3",
}


def read(name):
    data = Path(f"docs/research/{name}-2026-12-22.csv").read_bytes()
    if sha(data) != PINS[name]:
        raise ValueError("archive drift")
    return list(csv.DictReader(data.decode().splitlines()))


def write(path, rows):
    with path.open("x") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def choose(points, k):
    from scripts.shortlist_trial import distance

    subset = points[:k]
    if not subset:
        raise ValueError("no passing fits")
    costs = [math.fsum(distance(a, b) for b in subset) for a in subset]
    return min(range(len(costs)), key=costs.__getitem__), costs


def freeze(root):
    from scripts import ten_combined
    from scripts.probe_arg_coverage import NAMES
    from scripts.shortlist_trial import old

    root.mkdir()
    plan = dict(rule=RULE, code=sha(Path(__file__).read_bytes()), pins=PINS, names=NAMES)
    (root / "plan.json").write_text(json.dumps(plan, indent=2))
    refs = {
        r["source_sha"]: r
        for r in read("ten-runs")
        if r["arm"] == "combined" and r["rep"] == "1" and r["position"] != "0"
    }
    attempts = read("shortlist-attempts")
    rows = []
    for case, data, site in old.masks():
        d = sha(data)
        ref = refs.pop(d)
        expected = [
            r
            for r in attempts
            if r["source_sha"] == d and r["arm"] == "fifteen" and int(r["position"]) <= 10
        ]
        result = ten_combined.search(data, site)
        if case["source_sha"] != d or verify(result, expected, ref) != ref["trace"]:
            raise ValueError("changed search")
        valid = sorted((f for f in result[0] if not f["issues"]), key=lambda f: -f["score"])
        if valid[0]["index"] != ref["index"]:
            raise ValueError("changed control")
        points = [[f["candidate"][n] for n in NAMES] for f in valid]
        picks = {k: choose(points, k) for k in (3, 5)}
        for i, f in enumerate(valid):
            row = dict(
                source_sha=d,
                index=f["index"],
                staged_sha=f["output_sha"],
                rank=i + 1,
                score=f["score"],
            )
            for k, (winner, costs) in picks.items():
                row[f"cost{k}"] = costs[i] if i < len(costs) else ""
                row[f"pick{k}"] = int(i == winner)
            rows.append(row)
    if refs or len(rows) != 263 or len({r["source_sha"] for r in rows}) != 34:
        raise ValueError("incomplete search")
    write(root / "choices.csv", rows)
    print(seal(root))


def seal(root):
    return sha((root / "plan.json").read_bytes() + (root / "choices.csv").read_bytes())


if __name__ == "__main__":
    freeze(Path(sys.argv[1]))
