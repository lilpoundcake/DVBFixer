"""Private ARG pilot. Independent SCWRL4-inspired heuristic, no fitted parameters."""

import csv
import json
from pathlib import Path

import numpy as np
from scipy.spatial.distance import cdist

from scripts.probe_arg_coverage import NAMES, errors, freeze
from scripts.probe_grid_strict import RADII, inventory
from scripts.probe_public_branch_panel import sha, xyz

PANELS = (
    ("holdout-dec21-new/panel", "crystal-holdout-01"),
    ("expanded-qual-x25/panel", "expanded-qual-x25/grid"),
    ("ab-grid-dec21/panel", "ab-grid-dec21/grid"),
)
RULE = """Minimize over every clear index; ties by first clear index. Angstroms.
Other residues' observed heavy atoms in the asymmetric unit, waters included.
g = distance - sum of vdW radii. Sum 4*max(0,-g)^2 - 0.06*exp(-((g-0.35)/0.55)^2).
Subtract per oxygen the best of five planar ARG virtual H contacts:
exp(-((NO-2.9)/0.35)^2)*max(0,cos(H-N-O))^8.
No acceptor orientation, donor saturation, explicit H preparation, relaxation,
maps or learned prior. Images and intra-residue geometry only via freeze filters.
Retrospective correlated masks; heavy selection only, no physical acceptance."""


def unit(v):
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def donors(points):
    cd, _, cz, ne, nh1, nh2 = points.transpose(1, 0, 2)
    yield ne, unit(unit(ne - cd) + unit(ne - cz))
    for n in (nh1, nh2):
        axis = unit(n - cz)
        normal = unit(np.cross(axis, ne - cz))
        lateral = np.cross(normal, axis)
        for sign in (-1, 1):
            yield n, 0.5 * axis + sign * np.sqrt(0.75) * lateral


def energy(points, coords, elements):
    radii = np.array([RADII[n[0]] for n in NAMES])
    sizes = np.array([RADII[e] for e in elements])
    gap = cdist(points.reshape(-1, 3), coords).reshape(len(points), len(NAMES), -1)
    gap -= radii[:, None] + sizes
    steric = 4 * np.minimum(gap, 0)**2 - 0.06 * np.exp(-((gap - 0.35) / 0.55)**2)
    oxygen = coords[np.asarray(elements) == "O"]
    best = np.zeros((len(points), len(oxygen)))
    for n, direction in donors(points):
        delta = oxygen - n[:, None, :]
        distance = np.linalg.norm(delta, axis=-1)
        cosine = np.einsum("ijk,ik->ij", delta, direction) / distance
        contact = np.exp(-((distance - 2.9) / 0.35)**2) * np.clip(cosine, 0, 1)**8
        best = np.maximum(best, contact)
    return steric.sum(axis=(1, 2)) - best.sum(axis=1)


def select(panel, grid, case):
    points, pools = freeze(panel, grid, case)
    ids = pools["clear"]
    if not ids:
        return dict(clear=[], index=None, refusal="no clear pose"), None
    source = Path(case["input"]).read_bytes()
    if sha(source) != case["source_sha"]:
        raise ValueError("changed input")
    site = tuple(case["targets"][0]["site"])
    context = [line for key, line in inventory(source).items() if key[:3] != site]
    coords = np.array([xyz(line) for line in context])
    elements = [line[76:78].decode().strip() for line in context]
    scores = energy(points[ids], coords, elements)
    if not np.isfinite(scores).all():
        return dict(clear=ids, index=None, refusal="nonfinite energy"), None
    index = ids[int(scores.argmin())]
    return dict(clear=ids, scores=scores.tolist(), index=index, refusal=None), points[index]


def run(out, jobs):
    out.mkdir()
    rows, selected = [], []
    for panel, grid, case in jobs:
        choice, pose = select(panel, grid, case)
        rows.append(dict(case=case["label"], source_sha=case["source_sha"],
                         parent_sha=case["parent_sha"], **choice))
        selected.append((case, pose))
    if len({r["source_sha"] for r in rows}) != len(rows):
        raise ValueError("duplicate mask")
    blind = dict(rule=RULE, script_sha=sha(Path(__file__).read_bytes()), rows=rows)
    (out / "blind.json").write_text(json.dumps(blind, indent=2, allow_nan=False))
    with (out / "results.csv").open("x", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["case", "source_sha", "index", "sym_rmsd"])
        for row, (case, pose) in zip(rows, selected, strict=True):
            rmsd = None
            if pose is not None:
                parent = Path(case["parent"]).read_bytes()
                if sha(parent) != row["parent_sha"]:
                    raise ValueError("changed parent")
                atoms = inventory(parent)
                site = case["targets"][0]["site"]
                ref = np.array([xyz(atoms[*site, n]) for n in NAMES])
                rmsd = errors(pose[None], ref)[0]
            writer.writerow([row["case"], row["source_sha"], row["index"], rmsd])


if __name__ == "__main__":
    root = Path("tmp")
    jobs = [(root / panel, root / grid, case)
            for panel, grid in PANELS
            for case in json.loads((root / panel / "plan.json").read_bytes())
            if case["targets"][0]["res"] == "ARG"]
    if len(jobs) != 18:
        raise ValueError("expected 18 masks")
    run(root / "pilot-soft-01", jobs)
