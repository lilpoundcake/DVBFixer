"""Exploratory line search only for full steps rejected solely by image checks."""

import json
import sys
from pathlib import Path

import numpy as np

from scripts.dec22_refine import (
    NAMES,
    audit,
    image_gap,
    inventory,
    offset,
    pairs,
    rotate,
    staged_bytes,
    terms,
    verify_stage,
    xyz,
)
from scripts.trial_arg_combined import checked
from scripts.trial_transfer import write

SCALES = (0.5, 0.25, 0.125, 0.0)


def step(case, pose, initial, delta, scales=SCALES):
    source = checked(case["input"], case["source_sha"])
    base = inventory(source)
    site = tuple(case["targets"][0]["site"])
    mask = {(*site, n) for n in NAMES}
    verify_stage(case, source, pose, initial.read_bytes())
    frame = {n: xyz(base[*site, n]) for n in ("CA", "CB")} | pose
    contacts = pairs(initial, site)
    start = sum(terms(frame, np.zeros(4), contacts))
    for scale in scales:
        angles = np.array(delta) * scale
        trial = rotate(frame, angles)
        candidate = {n: np.round(trial[n], 3).tolist() for n in NAMES}
        data = staged_bytes(case, source, candidate)
        gap = image_gap(source, data, mask)
        if (
            gap > 0
            and offset(candidate) <= 0.4
            and not audit(str(initial), "ARG", "ARG", site, candidate)
            and sum(terms(frame | candidate, angles, contacts)) <= start
        ):
            return candidate, scale, gap
    return None, None, None


def freeze(root):
    root.mkdir()
    src = Path("tmp/dec22-refine-01")
    manifest = json.loads((src / "freeze.json").read_bytes())
    logs = json.loads(checked(src / "blind.json", manifest["blind.json"]))
    data = json.loads(checked(src / "grid.json", manifest["grid.json"]))
    grid = Path("tmp/trial-plane-grid-01/grid.json")
    rule = json.loads(checked(src / "rule.json", manifest["rule.json"]))
    starts = json.loads(checked(grid, rule["hashes"][str(grid)]))
    rows = []
    for r in logs:
        digest = r["source_sha"]
        row = dict(case=r["case"], source_sha=digest, index=r["index"], scale=1, gap=r["gap_A"])
        if r["refusal"] == "images":
            entry = data[digest]
            pose = starts[digest]["poses"][r["start"]]
            result, scale, gap = step(
                entry["case"], pose, src / "starts" / f"{digest}.pdb", r["delta"]
            )
            if result:
                entry["poses"]["short"] = result
                row.update(index="short", scale=scale, gap=gap)
        rows.append(row)
    (root / "grid.json").write_text(json.dumps(data))
    write(root / "picks.csv", rows)


if __name__ == "__main__":
    freeze(Path(sys.argv[1]))
