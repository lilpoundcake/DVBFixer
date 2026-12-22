"""Retrospective ranking ablation: extend frozen radial counts to fixed crystal mates."""

import json
import sys
from pathlib import Path

import numpy as np

from scripts.dec22_audit import rmsd
from scripts.dec22_internal import GRID, GRID_SHA
from scripts.dec22_transfer import verify_freeze
from scripts.pilot_contacts import EDGES, atoms, features, key, records
from scripts.probe_arg_coverage import NAMES
from scripts.probe_crystal_colony import crystal_images, xray_cell
from scripts.probe_grid_strict import inventory, sha, xyz
from scripts.trial_arg_combined import TRAIN, TRAIN_SHA, checked
from scripts.trial_summary import read
from scripts.trial_transfer import validate_frame, write

TRANSFER = Path("tmp/dec22-transfer-01")


def mates(source, points):
    if not xray_cell(source):
        raise ValueError("expected X-ray cell")
    validate_frame(source)
    center = points.reshape(-1, 3).mean(axis=0)
    radius = np.linalg.norm(points - center, axis=2).max() + EDGES[-1]
    typed = atoms(source)
    (header,) = [l for l in source.splitlines() if l.startswith(b"CRYST1")]
    groups = {}
    for line in records(source):
        if key(line) in typed:
            groups.setdefault(typed[key(line)][1], []).append(line.rstrip())
    images = {}
    for kind, lines in groups.items():
        subset = b"\n".join([header, *lines]) + b"\n"
        for coords, _ in crystal_images(subset, center, radius):
            for p in coords:
                images[("image", len(images), None)] = (p, kind, None)
    return images


def choose(case, poses, weights, expected):
    source = checked(case["input"], case["source_sha"])
    (target,) = case["targets"]
    site = tuple(target["site"])
    if target["res"] != "ARG" or sorted(target["names"]) != NAMES:
        raise ValueError("unexpected mask")
    ids = sorted(poses, key=lambda k: int(k.removeprefix("p")))
    points = np.array([[poses[k][n] for n in NAMES] for k in ids])
    env = atoms(source)
    if any((*site, n) in inventory(source) for n in NAMES):
        raise ValueError("unmasked target")
    base = (features(points, env, site) * weights).sum(axis=(1, 2, 3))
    if ids[base.argmax()] != expected:
        raise ValueError("radial control drift")
    images = mates(source, points)
    total = (features(points, env | images, site) * weights).sum(axis=(1, 2, 3))
    if not np.isfinite(total).all():
        raise ValueError("nonfinite score")
    return dict(
        case=case["label"],
        source_sha=case["source_sha"],
        radial=expected,
        index=ids[total.argmax()],
        changed_scores=int(np.count_nonzero(total != base)),
        count=len(ids),
    )


def panels():
    verify_freeze(TRANSFER)
    dev = json.loads(checked(GRID, GRID_SHA))
    other = json.loads((TRANSFER / "grid.json").read_bytes())
    picks = read(GRID.with_name("picks.csv")) + [
        r for r in read(TRANSFER / "choices.csv") if r["method"] == "planar"
    ]
    if len(dev) != 18 or len(other) != 10 or dev.keys() & other.keys():
        raise ValueError("changed panels")
    previous = {r["source_sha"]: r["index"] for r in picks}
    for label, grid in (("development", dev), ("transfer", other)):
        for digest, entry in grid.items():
            poses = entry["poses"]
            if label == "transfer":
                poses = {k: poses[k] for k in entry["corrected"].values()}
            if digest != entry["case"]["source_sha"]:
                raise ValueError("changed source")
            yield label, entry["case"], poses, previous[digest]


def freeze(root):
    root.mkdir()
    weights = np.array(json.loads(checked(TRAIN, TRAIN_SHA))["weights"])
    rows = [dict(panel=p, **choose(c, g, weights, i)) for p, c, g, i in panels()]
    write(root / "choices.csv", rows)
    (root / "sha").write_text(sha((root / "choices.csv").read_bytes()))


def score(root, out):
    checked(root / "choices.csv", (root / "sha").read_text())
    rows = read(root / "choices.csv")
    for row, (label, c, g, i) in zip(rows, panels(), strict=True):
        if (row["panel"], row["source_sha"], row["radial"]) != (label, c["source_sha"], i):
            raise ValueError("changed row")
        parent = inventory(checked(c["parent"], c["parent_sha"]))
        site = c["targets"][0]["site"]
        ref = {n: xyz(parent[*site, n]) for n in NAMES}
        row.update(before=rmsd(g[i], ref), after=rmsd(g[row["index"]], ref))
    write(out, rows)


if __name__ == "__main__":
    if sys.argv[1] == "freeze":
        freeze(Path(sys.argv[2]))
    elif sys.argv[1] == "score":
        score(Path(sys.argv[2]), Path(sys.argv[3]))
