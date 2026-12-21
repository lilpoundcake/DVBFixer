"""Retrospective ARG plane diagnostic and minimal terminal-pair rotation."""

import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

from scripts.pilot_arg_readback import NAMES
from scripts.probe_grid_strict import inventory, xyz
from scripts.probe_public_branch_panel import sha


def unit(v):
    length = np.linalg.norm(v)
    if not np.isfinite(length) or length < 1e-8:
        raise ValueError("degenerate ARG frame")
    return v / length


def offset(p):
    head = np.array([p[n] for n in ("NE", "CZ", "NH1", "NH2")])
    center = head.mean(axis=0)
    normal = np.linalg.svd(head - center)[2][-1]
    return float(abs((p["CD"] - center) @ normal))


def planarize(p):
    """Preserve label order, choose the smaller rotation modulo 180 degrees."""
    origin = np.asarray(p["NE"])
    axis = unit(p["CZ"] - origin)
    current = unit(np.cross(axis, np.subtract(p["NH1"], p["NH2"])))
    desired = unit(np.cross(axis, p["CD"] - origin))
    angle = np.arctan2(axis @ np.cross(current, desired), current @ desired)
    angle = (angle + np.pi / 2) % np.pi - np.pi / 2
    rotation = Rotation.from_rotvec(axis * angle)
    pose = dict(p)
    for n in ("NH1", "NH2"):
        pose[n] = np.round(origin + rotation.apply(p[n] - origin), 3).tolist()
    return pose


def main(root, out):
    panels = json.loads((root / "grid.json").read_bytes())
    with (root / "contacts.csv").open() as f:
        rows = list(csv.DictReader(f))
    picks = []
    for row in rows:
        panel = panels[row["source_sha"]]
        pose = panel["poses"][row["index"]]
        if offset(pose) <= 0.4:
            continue
        revised = planarize(pose)
        if offset(revised) > 0.01:
            raise ValueError("residual plane error")
        # A separate cache: original index is the precursor, not a grid member.
        panel["poses"] = {row["index"]: revised}
        picks.append(
            dict(
                case=row["case"],
                source_sha=row["source_sha"],
                index=row["index"],
                before=offset(pose),
                after=offset(revised),
            )
        )
    out.mkdir()
    (out / "grid.json").write_text(json.dumps(panels))
    with (out / "picks.csv").open("x") as f:
        writer = csv.DictWriter(f, fieldnames=picks[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(picks)
    # Native comparison only after choices are frozen.
    for row in rows:
        case = panels[row["source_sha"]]["case"]
        site = case["targets"][0]["site"]
        parent = Path(case["parent"]).read_bytes()
        if sha(parent) != case["parent_sha"]:
            raise ValueError("parent changed")
        for label, data in (
            ("parent", parent),
            ("start", (Path(case["input"]).parent / "shared-heavy/prepared.pdb").read_bytes()),
        ):
            atoms = inventory(data)
            row[label] = offset({n: xyz(atoms[*site, n]) for n in NAMES})
    with (out / "offsets.csv").open("x") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=["case", "source_sha", "parent", "start"],
            extrasaction="ignore",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
