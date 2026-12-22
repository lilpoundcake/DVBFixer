"""Post-selection ARG side-chain SASA, fixed asymmetric unit and crystal sensitivity."""

import json
import sys
from pathlib import Path

import numpy as np
from scipy.spatial.distance import cdist

from scripts.exposure_audit import reference
from scripts.exposure_panel import checked, local, read, verify_freeze, write
from scripts.next_arg_images import mates
from scripts.pilot_contacts import atoms

RADII = np.array([1.7, 1.55, 1.52, 1.52, 1.52, 1.8, 1.52]) + 1.4
SIDE = RADII[[0, 0, 0, 0, 1, 1, 1]]


def directions(n=8192):
    t = np.arange(n) + 0.5
    z = 1 - 2 * t / n
    a = np.pi * (3 - np.sqrt(5)) * t
    r = np.sqrt(1 - z * z)
    return np.column_stack((r * np.cos(a), r * np.sin(a), z))


def area(side, env, radii, sphere):
    points = np.vstack((side, env))
    sizes = np.r_[SIDE, radii]
    d = cdist(side, points)
    total = 0.0
    for i, r in enumerate(SIDE):
        j = d[i] < r + sizes
        j[i] = False
        # A surface point x+r*u is hidden if inside any expanded sphere.
        bound = (d[i, j] ** 2 + r**2 - sizes[j] ** 2) / (2 * r)
        clear = np.all(sphere @ (points[j] - side[i]).T <= bound, axis=1)
        total += 4 * np.pi * r * r * clear.mean()
    return total


def measure(source, site, poses):
    env = atoms(source)
    fixed = [(p, k) for key, (p, k, _) in env.items() if k != 6 and key != (*site, "CB")]
    if len(fixed) + 1 != sum(line.startswith(b"ATOM  ") for line in source.splitlines()):
        raise ValueError("untyped protein atom")
    side = np.array([[env[*site, "CB"][0], *(p[n] for n in local.NAMES)] for p in poses])
    copies = [(p, k) for p, k, _ in mates(source, side).values() if k != 6]
    sphere = directions()

    def values(context):
        points, types = map(np.asarray, zip(*context, strict=True))
        keep = cdist(side.reshape(-1, 3), points).min(axis=0) < 7
        return [area(s, points[keep], RADII[types[keep]], sphere) for s in side]

    return list(zip(values(fixed), values(fixed + copies), strict=True))


def run(root, out):
    verify_freeze(root)
    panels = json.loads((root / "grid.json").read_bytes())
    choices = read(root / "choices.csv")
    rows = []
    for digest, entry in panels.items():
        case = entry["case"]
        source = checked(case["input"], digest)
        site = tuple(case["targets"][0]["site"])
        poses = {"parent": reference(case)}
        for r in choices:
            if r["source_sha"] == digest and r["index"]:
                poses[r["method"]] = entry["poses"][r["index"]]
        for method, (sasa, crystal) in zip(
            poses, measure(source, site, poses.values()), strict=True
        ):
            rows.append(dict(case=case["label"], method=method, sasa=sasa, crystal=crystal))
    write(out, rows)


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
