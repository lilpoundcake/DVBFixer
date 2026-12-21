"""Retrospective ARG grid coverage; freeze both shortlists before reading parents."""

import csv
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.spatial.distance import cdist

from scripts.probe_crystal_colony import crystal_images, support, xray_cell
from scripts.probe_grid_strict import RADII, checked_start, image_gap, inventory
from scripts.probe_long_rotamer_availability import enumerate_poses
from scripts.probe_public_branch_panel import sha, xyz

NAMES = "CD CG CZ NE NH1 NH2".split()


def shortlists(weights, limit=9):
    """Control by total support; greedy alternate maximizes marginal coverage."""
    ranked = np.argsort(-weights.sum(axis=1), kind="stable")[:limit]
    covered = np.zeros(len(weights))
    diverse = []
    for _ in ranked:
        gain = np.maximum(weights - covered, 0).sum(axis=1)
        gain[diverse] = -1
        i = int(gain.argmax())
        diverse.append(i)
        covered = np.maximum(covered, weights[i])
    return ranked.tolist(), diverse


def clear_indices(source, points, base, site):
    if not xray_cell(source):
        raise ValueError("requires X-ray input")
    center = np.array(xyz(base[*site, "CB"]))
    sizes = np.array([RADII[n[0]] for n in NAMES])
    reach = np.linalg.norm(points - center, axis=2).max() + sizes.max() + max(RADII.values())
    ok = np.ones(len(points), dtype=bool)
    for image, radii in crystal_images(source, center, reach):
        distances = cdist(points.reshape(-1, 3), image).reshape(len(points), len(NAMES), -1)
        ok &= (distances > sizes[:, None] + radii - 0.9).all(axis=(1, 2))
    headers = b"".join(l for l in source.splitlines(True) if l.startswith((b"EXPDTA", b"CRYST1")))
    mask = {(*site, n) for n in NAMES}
    for i in np.flatnonzero(ok):
        data = b"".join(
            base[*site, n][:30]
            + b"".join(f"{v:8.3f}".encode() for v in point)
            + base[*site, n][54:]
            for n, point in zip(NAMES, points[i], strict=True)
        )
        if image_gap(headers, data, mask) > 0:
            yield int(i)


def freeze(panel, grid, case):
    (target,) = case["targets"]
    if target["res"] != "ARG" or sorted(target["names"]) != NAMES:
        raise ValueError("requires ARG after CB")
    source, _, heavy, _, base, _ = checked_start(panel, grid, case)
    poses = list(enumerate_poses(heavy, target, expand=True))
    points = np.array([[p[n] for n in NAMES] for p, _ in poses])
    valid = [i for i, (_, ok) in enumerate(poses) if ok]
    clear = (
        [valid[i] for i in clear_indices(source, points[valid], base, tuple(target["site"]))]
        if valid
        else []
    )
    top, spread = shortlists(support(points[clear], NAMES, "ARG")) if clear else ([], [])
    return points, dict(
        valid=valid, clear=clear, top=[clear[i] for i in top], spread=[clear[i] for i in spread]
    )


def errors(points, ref):
    def rmsd(target):
        return np.sqrt(np.square(points - target).sum(axis=2).mean(axis=1))

    return np.minimum(rmsd(ref), rmsd(ref[[0, 1, 2, 3, 5, 4]]))


def random_hit(n, hits, size):
    """Uniform subset without replacement, over grid indices."""
    return 1 - math.comb(n - hits, size) / math.comb(n, size)


def main(out, paths):
    out.mkdir()
    frozen = {}
    jobs = []
    for panel, grid in zip(paths[::2], paths[1::2], strict=True):
        for case in json.loads((panel / "plan.json").read_bytes()):
            if case["targets"][0]["res"] != "ARG":
                continue
            digest = case["source_sha"]
            if digest in frozen:
                raise ValueError("duplicate mask")
            points, frozen[digest] = freeze(panel, grid, case)
            jobs.append((case, points))
    (out / "blind.json").write_text(json.dumps(frozen))
    rows = []
    for case, points in jobs:
        parent = Path(case["parent"]).read_bytes()
        if sha(parent) != case["parent_sha"]:
            raise ValueError("parent changed")
        base = inventory(parent)
        site = case["targets"][0]["site"]
        err = errors(points, np.array([xyz(base[*site, n]) for n in NAMES]))
        pools = frozen[case["source_sha"]]
        row = dict(case=case["label"], source_sha=case["source_sha"], parent_sha=case["parent_sha"])
        for name, ids in dict(all=list(range(len(err))), **pools, first=pools["top"][:1]).items():
            row[name + "_n"] = len(ids)
            row[name + "_best"] = float(err[ids].min()) if ids else None
        row.update(top=pools["top"], spread=pools["spread"])
        row["clear_hits"] = int((err[pools["clear"]] <= 1).sum())
        row["uniform_probability"] = random_hit(row["clear_n"], row["clear_hits"], row["top_n"])
        rows.append(row)
    with (out / "coverage.csv").open("x") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main(Path(sys.argv[1]), list(map(Path, sys.argv[2:])))
