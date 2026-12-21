"""Single private paired ARG pilot on the three previously studied panels."""

import csv
import json
from pathlib import Path

import numpy as np

from scripts.probe_arg_coverage import NAMES, errors, freeze
from scripts.probe_crystal_colony import support
from scripts.probe_grid_strict import inventory
from scripts.probe_public_branch_panel import sha, xyz

OUT = Path("tmp/pilot-water-01")
PANELS = (
    ("holdout-dec21-new/panel", "crystal-holdout-01"),
    ("expanded-qual-x25/panel", "expanded-qual-x25/grid"),
    ("ab-grid-dec21/panel", "ab-grid-dec21/grid"),
)
RULE = """All freeze.clear indices, original order, first maximum.
control = ln(sum of ARG symmetry-aware support over clear poses).
water = control + strongest single compatible observed HOH O contact (empty: 0).
Use masked asymmetric unit waters, unchanged sterics in both arms.
Ideal donor rays: NE external bisector, NH1/NH2 planar +/-120 deg from N->CZ.
Reward exp(-0.5*((N-O distance - 2.9)/0.3)^2 - 0.5*(ray deviation/20 deg)^2)
within 2.5..3.5 A and 40 degrees. No occupancy or B weighting.
Evaluate six-atom symmetry-aware errors after both choices for all 18 masks.
"""


def unit(v):
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def hydration(points, waters):
    best = np.zeros(len(points))
    if not len(waters):
        return best
    cd, _, cz, ne, nh1, nh2 = points.transpose(1, 0, 2)
    rays = [(ne, unit(unit(ne - cd) + unit(ne - cz)))]
    for n in (nh1, nh2):
        axis = unit(cz - n)
        side = unit(np.cross(np.cross(axis, ne - cz), axis))
        for sign in (-1, 1):
            rays.append((n, -0.5 * axis + sign * np.sqrt(0.75) * side))
    for n, ray in rays:
        delta = waters - n[:, None, :]
        dist = np.linalg.norm(delta, axis=-1)
        i, j = np.where((dist >= 2.5) & (dist <= 3.5))
        cosine = (unit(delta[i, j]) * ray[i]).sum(axis=1)
        angle = np.degrees(np.arccos(cosine.clip(-1, 1)))
        reward = np.exp(-0.5 * (((dist[i, j] - 2.9) / 0.3) ** 2 + (angle / 20) ** 2))
        np.maximum.at(best, i, np.where(angle <= 40, reward, 0))
    return best


def select(points, clear, waters):
    poses = points[clear]
    score = np.log(support(poses, NAMES, "ARG").sum(axis=1))
    bonus = hydration(poses, waters)
    return dict(
        clear=clear,
        control=clear[score.argmax()],
        water=clear[(score + bonus).argmax()],
        waters=len(waters),
        log_support=score.tolist(),
        bonus=bonus.tolist(),
    )


def main():
    OUT.mkdir()
    (OUT / "rule.txt").write_text(RULE)
    (OUT / "pilot_water.py").write_bytes(Path(__file__).read_bytes())
    jobs = {}
    choices = {}
    for panel, grid in PANELS:
        root = Path("tmp") / panel
        for case in json.loads((root / "plan.json").read_bytes()):
            if case["targets"][0]["res"] != "ARG":
                continue
            digest = case["source_sha"]
            source = Path(case["input"]).read_bytes()
            if digest in jobs or sha(source) != digest:
                raise ValueError("duplicate or changed mask")
            waters = np.array(
                [
                    xyz(line)
                    for line in source.splitlines()
                    if line.startswith((b"HETATM", b"ATOM  "))
                    and line[17:20] == b"HOH"
                    and line[12:16].strip() == b"O"
                ]
            )
            points, pools = freeze(root, Path("tmp") / grid, case)
            choice = select(points, pools["clear"], waters)
            if choice["control"] != pools["top"][0]:
                raise ValueError("control changed")
            choices[digest] = dict(case=case["label"], parent_sha=case["parent_sha"], **choice)
            jobs[digest] = case, points
    if len(jobs) != 18:
        raise ValueError("unexpected panel size")
    blind = OUT / "blind.json"
    blind.write_text(json.dumps(choices, allow_nan=False))
    rows = {"control": [], "water": []}
    for digest, choice in json.loads(blind.read_bytes()).items():
        case, points = jobs[digest]
        parent = Path(case["parent"]).read_bytes()
        if sha(parent) != choice["parent_sha"]:
            raise ValueError("parent changed")
        atoms = inventory(parent)
        site = case["targets"][0]["site"]
        err = errors(points, np.array([xyz(atoms[*site, n]) for n in NAMES]))
        for arm, records in rows.items():
            idx = choice[arm]
            records.append((choice["case"], digest, idx, err[idx]))
    for arm, records in rows.items():
        with (OUT / f"{arm}.csv").open("x", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(("case", "source_sha", "index", "sym_rmsd"))
            writer.writerows(records)


if __name__ == "__main__":
    main()
