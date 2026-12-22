"""Exploratory: set only generated ARG terminal bond lengths before chi refinement."""

import json
import sys
from pathlib import Path

import numpy as np

from scripts.dec22_refine import START, refine, unit
from scripts.pilot_arg_readback import selections
from scripts.pilot_h_audit import _parameters
from scripts.trial_summary import read
from scripts.trial_transfer import write

PAIRS = (("NE", "CZ"), ("CZ", "NH1"), ("CZ", "NH2"))


def rescale(pose):
    if set(pose) != {"CG", "CD", "NE", "CZ", "NH1", "NH2"}:
        raise ValueError("requires exact after-CB ARG mask")
    tree, lengths, _ = _parameters()
    template = tree.find("Residues/Residue[@name='ARG']")
    types = {a.attrib["name"]: a.attrib["type"] for a in template.findall("Atom")}
    scaled = {k: np.array(p, dtype=float) for k, p in pose.items()}
    for a, b in PAIRS:
        axis = unit(np.subtract(pose[b], pose[a]))
        scaled[b] = scaled[a] + axis * lengths[types[a], types[b]]
    return {k: np.round(p, 3).tolist() for k, p in scaled.items()}


def freeze(root):
    root.mkdir()
    (root / "starts").mkdir()
    grid = json.loads((START / "grid.json").read_bytes())
    rows = read(START / "picks.csv")
    logs = []
    result = {}
    for panel, index in selections(grid, rows):
        case = panel["case"]
        log = dict(case=case["label"], source_sha=case["source_sha"], index="", refusal="")
        poses = {}
        pose = rescale(panel["poses"][index])
        try:
            poses[index] = refine(case, pose, log, root=root)
            log["index"] = index
        except ValueError as exc:
            log["refusal"] = str(exc)
        logs.append(log)
        result[case["source_sha"]] = dict(case=case, poses=poses)
    if len(result) != len(grid):
        raise ValueError("incomplete selections")
    (root / "grid.json").write_text(json.dumps(result, allow_nan=False))
    (root / "trace.json").write_text(json.dumps(logs, allow_nan=False))
    write(
        root / "picks.csv",
        [{k: x[k] for k in ("case", "source_sha", "index", "refusal")} for x in logs],
    )


if __name__ == "__main__":
    freeze(Path(sys.argv[1]))
