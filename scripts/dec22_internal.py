"""Private retrospective ARG pilot. Run once with python -m scripts.dec22_internal."""

import csv
import json
from itertools import combinations
from pathlib import Path

import numpy as np

from scripts import pilot_arg_h as arg
from scripts import pilot_contacts
from scripts.probe_arg_coverage import NAMES, errors
from scripts.probe_grid_strict import RADII, inventory, sha, xyz
from scripts.trial_arg_combined import TRAIN, TRAIN_SHA, checked

ROOT = Path("tmp/dec22-internal-01")
GRID = Path("tmp/trial-plane-grid-01/grid.json")
GRID_SHA = "36a4d26796162f9871483dde9a801aab21415779379f6091efd2efc2d75306fa"
RULE = """Maximize frozen radial enrichment minus 4 * sum(w * max(0, r-d)^2)
in angstroms. Count each internal pair involving analytical side-chain H once.
Exclude 1-2 and 1-3, half weight 1-4, full beyond. Use vdW sums (H 1.20)
except donor H to O at 1.89. Estimate backbone H and HA by opposite unit
bond sums. Lowest grid index breaks ties. Refuse entire mask for invalid frames,
empty pool or nonfinite scores. No pose edits, retries or reference fitting."""


def pairs():
    edges = [s.split("-") for s in (
        "N-H N-CA CA-HA CA-C C-O CA-CB CB-CG CG-CD CD-NE NE-CZ CZ-NH1 CZ-NH2"
    ).split()]
    edges.extend((p, h) for p, names in arg.PARENTS.items() for h in names)
    graph = {}
    for a, b in edges:
        graph.setdefault(a, set()).add(b)
        graph.setdefault(b, set()).add(a)
    radii = {**RADII, "H": 1.20}
    for a, b in combinations(sorted(graph), 2):
        if not arg.NAMES.intersection((a, b)):
            continue
        near = graph[a].union(*(graph[n] for n in graph[a]))
        if b in near:
            continue
        weight = 0.5 if near & graph[b] else 1.0
        polar = a.startswith(("HE", "HH")) and b == "O"
        yield a, b, weight, 1.89 if polar else radii[a[0]] + radii[b[0]]


PAIRS = tuple(pairs())


def anchors(source, site):
    base = inventory(source)
    rows = {k[-1]: line for k, line in base.items() if k[:3] == site}
    if set(rows) != {"N", "CA", "C", "O", "CB"} or any(
        line[17:20] != b"ARG" for line in rows.values()
    ):
        raise ValueError("unexpected masked residue")
    sites = list(dict.fromkeys(k[:3] for k in base if k[0] == site[0]))
    i = sites.index(site)
    if not i or (*sites[i - 1], "C") not in base:
        raise ValueError("missing previous carbonyl")
    prev = np.asarray(xyz(base[*sites[i - 1], "C"]))
    p = {n: np.asarray(xyz(line)) for n, line in rows.items()}
    n, ca = p["N"], p["CA"]
    if not 1.1 < np.linalg.norm(prev - n) < 1.6:
        raise ValueError("broken peptide")
    p["H"] = n - 1.01 * arg.unit(arg.unit(prev - n) + arg.unit(ca - n))
    p["HA"] = ca - 1.09 * arg.unit(sum(arg.unit(p[k] - ca) for k in ("N", "C", "CB")))
    return p


def penalty(base, pose):
    h = arg.place({"CA": base["CA"], "CB": base["CB"], **pose}, "ARG")
    atoms = base | pose | h
    delta = np.array([atoms[a] - atoms[b] for a, b, _, _ in PAIRS])
    weights, cutoffs = np.array([pair[2:] for pair in PAIRS]).T
    overlap = np.maximum(0, cutoffs - np.linalg.norm(delta, axis=1))
    return 4 * (weights @ overlap**2)


def select(entry, weights):
    case = entry["case"]
    target, = case["targets"]
    if target["res"] != "ARG" or sorted(target["names"]) != NAMES:
        raise ValueError("unexpected target")
    source = checked(case["input"], case["source_sha"])
    site = tuple(target["site"])
    ids = sorted(map(int, entry["poses"]))
    if not ids:
        raise ValueError("empty pool")
    poses = [entry["poses"][str(i)] for i in ids]
    points = np.array([[p[n] for n in NAMES] for p in poses])
    base = anchors(source, site)
    internal = np.array([penalty(base, p) for p in poses])
    counts = pilot_contacts.features(points, pilot_contacts.atoms(source), site)
    radial = (counts * weights).sum(axis=(1, 2, 3))
    scores = radial - internal
    if not np.isfinite(scores).all():
        raise ValueError("nonfinite score")
    return dict(index=ids[scores.argmax()], clear=ids, radial=radial.tolist(),
                penalty=internal.tolist(), scores=scores.tolist())


def save(path, data):
    with path.open("x") as f:
        json.dump(data, f, allow_nan=False, indent=2)
    return sha(path.read_bytes())


def freeze(root, grid, weights):
    rows, refused = [], []
    for digest, entry in grid.items():
        row = dict(case=entry["case"]["label"], source_sha=digest)
        try:
            rows.append(row | select(entry, weights))
        except ValueError as exc:
            refused.append(dict(row, reason=str(exc)))
    digest = save(root / "blind.json", rows)
    save(root / "refusals.json", refused)
    save(root / "freeze.json", dict(blind_sha=digest, grid_sha=GRID_SHA, training_sha=TRAIN_SHA))


def evaluate(root, grid):
    freeze_info = json.loads((root / "freeze.json").read_bytes())
    rows = json.loads(checked(root / "blind.json", freeze_info["blind_sha"]))
    with (root / "results.csv").open("x", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["case", "source_sha", "index", "sym_rmsd"])
        for r in rows:
            entry = grid[r["source_sha"]]
            case = entry["case"]
            site = case["targets"][0]["site"]
            parent = inventory(checked(case["parent"], case["parent_sha"]))
            ref = np.array([xyz(parent[*site, n]) for n in NAMES])
            pose = entry["poses"][str(r["index"])]
            value = errors(np.array([[pose[n] for n in NAMES]]), ref)[0]
            if not np.isfinite(value):
                raise ValueError("nonfinite reference error")
            writer.writerow([r["case"], r["source_sha"], r["index"], value])


def main():
    grid = json.loads(checked(GRID, GRID_SHA))
    training = json.loads(checked(TRAIN, TRAIN_SHA))
    if training["edges"] != pilot_contacts.EDGES:
        raise ValueError("changed radial bins")
    if len(grid) != 18 or sum(len(e["poses"]) for e in grid.values()) != 2137 or any(
        k != e["case"]["source_sha"] for k, e in grid.items()
    ):
        raise ValueError("unexpected grid")
    ROOT.mkdir()
    save(ROOT / "rule.json", dict(rule=RULE, pairs=PAIRS, script_sha=sha(Path(__file__).read_bytes())))
    freeze(ROOT, grid, np.array(training["weights"]))
    evaluate(ROOT, grid)


if __name__ == "__main__":
    main()
