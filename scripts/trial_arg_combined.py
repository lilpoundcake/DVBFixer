"""Private single-rule ARG selection. Run once from the repository root."""

import csv
import json
from pathlib import Path

import numpy as np
from scipy.spatial.distance import cdist
from scipy.stats import rankdata

from scripts import pilot_contacts, pilot_soft
from scripts.pilot_arg_h import PARENTS, place
from scripts.probe_arg_coverage import NAMES, errors, inventory
from scripts.probe_public_branch_panel import sha, xyz

OUT = Path("tmp/trial-arg-combined-01")
GRID = Path("tmp/rank-h-01/grid.json")
TRAIN = Path("docs/research/arg-pilot-training-2026-12-21.json")
GRID_SHA = "69387bec984c20464b5a2d473a5a56eda31175d1778a7aa53b3bd5a98594af29"
TRAIN_SHA = "9d44fa82b9b2d62d54389827df21cad6d79ef293e6f95617c013a88f97ddb470"
RULE = """All original clear poses, unchanged. Minimize mean within-mask fractional
midrank of (pilot_soft.energy + analytical H repulsion) and negative frozen
pilot_contacts enrichment. Equal ranks avoid fitting a conversion between
heuristic energies and correlated log counts. Tie: lowest original index.
Use pilot_arg_h.place on CA, CB and each pose. Against other residues' observed
heavy atoms including waters, add 4*sum(max(0, r-d)^2) for all 11 H, where r
is the vdW sum except donor H to oxygen: 2.90-1.01 A, allowing the linear
optimum of pilot_soft. Its five planar directions already score H bonds once.
No new image or intra-residue terms, no coordinate optimization, no retraining.
Refuse empty pools, invalid frames or nonfinite scores. Retrospective ranking only."""


def checked(path, digest):
    data = Path(path).read_bytes()
    if sha(data) != digest:
        raise ValueError(f"changed input: {path}")
    return data


def save(name, value):
    with (OUT / name).open("x") as stream:
        json.dump(value, stream, indent=2, allow_nan=False)


def repulsion(h, coords, elements):
    names = [name for group in PARENTS.values() for name in group]
    polar = np.array([name.startswith(("HE", "HH")) for name in names])
    radii = np.array([pilot_soft.RADII[e] for e in elements])
    cutoff = np.where(polar[:, None] & (elements == "O"), 2.90 - 1.01, radii + 1.20)
    distances = cdist([h[name] for name in names], coords)
    return 4 * np.square(np.maximum(0, cutoff - distances)).sum()


def combine(physical, enrichment):
    if not np.isfinite([physical, enrichment]).all():
        raise ValueError("nonfinite score")
    return (rankdata(physical) + rankdata(-enrichment)) / (2 * len(physical))


def select(entry, weights):
    case = entry["case"]
    target, = case["targets"]
    if target["res"] != "ARG" or sorted(target["names"]) != NAMES:
        raise ValueError("unexpected target")
    site = tuple(target["site"])
    source = checked(case["input"], case["source_sha"])
    base = inventory(source)
    ids = sorted(map(int, entry["poses"]))
    row = dict(case=case["label"], source_sha=case["source_sha"], clear=ids, index=None,
               refusal=None)
    if not ids:
        return dict(row, refusal="no clear pose")
    poses = [entry["poses"][str(i)] for i in ids]
    points = np.array([[pose[n] for n in NAMES] for pose in poses])
    anchors = {n: xyz(base[*site, n]) for n in ("CA", "CB")}
    context = [line for k, line in base.items()
               if k[:3] != site and line[76:78].strip() not in (b"H", b"D")]
    coords = np.array([xyz(line) for line in context])
    elements = np.array([line[76:78].decode().strip() for line in context])
    try:
        h = np.array([repulsion(place(anchors | p, "ARG"), coords, elements) for p in poses])
        soft = pilot_soft.energy(points, coords, elements)
        counts = pilot_contacts.features(points, pilot_contacts.atoms(source), site)
        contacts = (counts * weights).sum(axis=(1, 2, 3))
        scores = combine(soft + h, contacts)
    except ValueError as exc:
        return dict(row, refusal=str(exc))
    return dict(row, index=ids[scores.argmin()], soft=soft.tolist(), hydrogen=h.tolist(),
                contacts=contacts.tolist(), scores=scores.tolist())


def evaluate(grid, rows):
    with (OUT / "results.csv").open("x", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["case", "source_sha", "index", "sym_rmsd"])
        for row in rows:
            index = row["index"]
            rmsd = None
            if index is not None:
                entry = grid[row["source_sha"]]
                case = entry["case"]
                pose = entry["poses"][str(index)]
                parent = inventory(checked(case["parent"], case["parent_sha"]))
                site = case["targets"][0]["site"]
                ref = np.array([xyz(parent[*site, n]) for n in NAMES])
                rmsd = errors(np.array([[pose[n] for n in NAMES]]), ref)[0]
            writer.writerow([row["case"], row["source_sha"], index, rmsd])


def main():
    OUT.mkdir()
    save("rule.json", dict(rule=RULE, grid_sha=GRID_SHA, training_sha=TRAIN_SHA,
                           script_sha=sha(Path(__file__).read_bytes())))
    grid = json.loads(checked(GRID, GRID_SHA))
    training = json.loads(checked(TRAIN, TRAIN_SHA))
    if len(grid) != 18 or any(k != e["case"]["source_sha"] for k, e in grid.items()):
        raise ValueError("unexpected grid")
    if training["edges"] != pilot_contacts.EDGES:
        raise ValueError("changed contact bins")
    weights = np.array(training["weights"])
    rows = [select(entry, weights) for entry in grid.values()]
    save("blind.json", rows)
    save("refusals.json", [r for r in rows if r["refusal"]])
    evaluate(grid, rows)


if __name__ == "__main__":
    main()
