"""Private saved-output pilot. No preparation, reference scoring or resampling in search."""

import csv
import json
from itertools import product
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

from scripts.probe_grid_strict import (
    RADII,
    DatRecord,
    hydrogen_bonds,
    inventory,
    ownership,
    sha,
    topology,
)
from scripts.probe_joint_dec21 import OUT, cases, mask, source_for, strict
from scripts.probe_public_branch_panel import xyz

ROOT = Path("tmp/pilot-joint-h-final").resolve()


def pairs(keys, pos, elements, graph, radius):
    """Unordered local pairs beyond three bonds, in stable order."""
    names = list(pos)
    tree = cKDTree(list(pos.values()))
    found = set()
    for k in keys:
        excluded = {k}
        for _ in range(3):
            excluded |= {v for a in excluded for v in graph[a]}
        for i in tree.query_ball_point(pos[k], radius):
            if names[i] not in excluded:
                found.add(tuple(sorted((k, names[i]))))
    return [(a, b, RADII[elements[a]] + RADII[elements[b]] - 0.9) for a, b in sorted(found)]


def orientations(parent, owned, pos, elements, graph, atoms):
    hs = sorted(h for h in graph[parent] if elements[h] == "H")
    if not hs or not owned.issuperset(hs):
        raise ValueError("unowned sibling")
    center = np.array(pos[parent])
    offsets = np.array([pos[h] for h in hs]) - center
    anchors = graph[parent] - set(hs)
    if atoms[parent][17:20] == b"HOH" and len(hs) == 2 and not anchors:
        rotations = Rotation.create_group("I")
    elif elements[parent] == "N" and len(hs) == 3 and len(anchors) == 1:
        axis = center - pos[next(iter(anchors))]
        rotations = Rotation.from_rotvec(
            np.deg2rad(np.arange(-60, 61, 5))[:, None] * axis / np.linalg.norm(axis)
        )
    elif elements[parent] in {"C", "N"} and anchors:
        # Small angular perturbations only, including amide H. Preserve sibling geometry.
        axes = np.array([a for a in product((-1, 0, 1), repeat=3) if any(a)])
        axes = axes / np.linalg.norm(axes, axis=1)[:, None]
        rotations = Rotation.from_rotvec(np.deg2rad(np.vstack((2 * axes, 4 * axes))))
    else:
        raise ValueError("unsupported parent")
    return hs, np.array(
        [np.round(center + r.apply(offsets), 3) for r in [Rotation.identity(), *rotations]]
    )


def optimize(path, targets, source):
    data = path.read_bytes()
    atoms = inventory(data)
    dat = DatRecord.load(path.with_suffix(".dat"))
    owned = dat.added_keys()
    topology.cache_clear()
    pos, elements, graph = topology(str(path))
    if (
        not ownership(data, dat)
        or owned != atoms.keys() - inventory(source).keys()
        or pos.keys() != atoms.keys()
        or not hydrogen_bonds(pos, elements, graph)
    ):
        raise ValueError("unsafe input")
    tails = mask(targets)
    tails |= {h for a in tails for h in graph[a] if elements[h] == "H"}
    hits = [
        (a, b)
        for a, b, limit in pairs(tails, pos, elements, graph, 4)
        if np.linalg.norm(np.subtract(pos[a], pos[b])) <= limit
    ]
    parents = sorted(
        {p for pair in hits for h in pair if h in owned and elements[h] == "H" for p in graph[h]}
    )
    if not parents:
        return data, dict(hits=hits, moved=[])
    if len(parents) > 2:
        raise ValueError("outside two-group pilot")
    groups = [orientations(p, owned, pos, elements, graph, atoms) for p in parents]
    indices = np.array(list(product(*(range(len(opts)) for _, opts in groups))))
    trial = {
        h: opts[indices[:, i], j] for i, (hs, opts) in enumerate(groups) for j, h in enumerate(hs)
    }
    # 9 A covers two 1.5 A bonds each swinging through 180 degrees plus cutoff.
    worst = np.zeros(len(indices))
    for a, b, limit in pairs(trial, pos, elements, graph, 9):
        distances = np.linalg.norm(np.subtract(trial.get(a, pos[a]), trial.get(b, pos[b])), axis=1)
        worst = np.maximum(worst, limit + 0.003 - distances)
    motion = sum(np.sum((points - points[0]) ** 2, axis=1) for points in trial.values())
    best = int(np.lexsort((motion, worst))[0])
    edits = {
        h: points[best]
        for h, points in trial.items()
        if not np.array_equal(points[best], points[0])
    }
    return rewrite(data, edits, owned), dict(
        hits=hits,
        moved=sorted(edits),
        parents=parents,
        choices=indices[best].tolist(),
        residual=float(worst[best]),
    )


def rewrite(data, edits, owned):
    atoms = inventory(data)
    changes = {}
    for h, point in edits.items():
        line = atoms[h]
        field = "".join(f"{x:8.3f}" for x in point).encode()
        if (
            h not in owned
            or line[76:78].strip() != b"H"
            or len(field) != 24
            or not np.isfinite(point).all()
        ):
            raise ValueError("invalid H edit")
        changes[line] = line[:30] + field + line[54:]
    return b"".join(changes.get(line, line) for line in data.splitlines(True))


def check_edits(data, result, owned, moved):
    baseline, actual = inventory(data), inventory(result)
    if baseline.keys() != actual.keys():
        raise ValueError("inventory changed")
    edits = {k: xyz(line) for k, line in actual.items() if line != baseline[k]}
    if sorted(edits) != moved or rewrite(data, edits, owned) != result:
        raise ValueError("unexpected record change")


def run_case(c, selection, saved, root):
    base = OUT / c["label"]
    path = base / "shared-heavy/prepared.pdb"
    source = source_for(c)
    data, dat = path.read_bytes(), path.with_suffix(".dat").read_bytes()
    if (
        sha(data) != saved["pdb_sha"]
        or sha(dat) != saved["dat_sha"]
        or (base / "masked.pdb").read_bytes() != source
    ):
        raise ValueError("saved input mismatch")
    # Freeze both choices before any reference-dependent verification.
    runs = []
    for name in ("after", "repeat"):
        folder = root / name
        out = folder / "shared-heavy/prepared.pdb"
        out.parent.mkdir(parents=True)
        proposal, trace = optimize(path, c["targets"], source)
        out.write_bytes(proposal)
        out.with_suffix(".dat").write_bytes(dat)
        for rel in ("masked.pdb", "input.pdb", "shared-heavy/execution.json"):
            (folder / rel).write_bytes((base / rel).read_bytes())
        (folder / "search.json").write_text(json.dumps(trace, indent=2))
        runs.append((folder, trace))
    rows = []
    for folder in (base, *[f for f, _ in runs]):
        topology.cache_clear()
        row = strict(c, "joint", dict(selection, folder=str(folder)))
        if folder != base:
            check_edits(
                data,
                Path(row["path"]).read_bytes(),
                DatRecord.load(path.with_suffix(".dat")).added_keys(),
                runs[len(rows) - 1][1]["moved"],
            )
        if (
            row["dat_sha"] != saved["dat_sha"]
            or topology(row["path"])[1:] != topology(str(path))[1:]
        ):
            raise ValueError("chemistry changed")
        rows.append(row)
    before, after, repeat = rows
    (root / "audit.json").write_text(
        json.dumps(dict(before=before, after=after, repeat=repeat), indent=2)
    )
    if before["strict"] != saved["strict"]:
        raise ValueError("baseline changed")
    trace = runs[0][1]
    same = runs[1][1] == trace and dict(repeat, path=after["path"]) == after
    reasons = [after[k] for k in ("failed", "local") if after[k]]
    if after["cross_contacts"] != "[]":
        reasons.append(after["cross_contacts"])
    if trace.get("residual", 0) > 0:
        reasons.append("unresolved H clearance")
    if not same:
        reasons.append("repeat mismatch")
    return dict(
        before=before["strict"],
        before_issue=before["local"] or (before["cross_contacts"] if not before["strict"] else ""),
        after=after["strict"],
        repeat=repeat["strict"],
        identical=same,
        moved=len(trace["moved"]),
        refusal=";".join(reasons),
        before_sha=before["pdb_sha"],
        after_sha=after["pdb_sha"],
    )


def main():
    ROOT.mkdir()
    selection = json.loads((OUT / "assembly.json").read_bytes())
    saved = {
        r["case"]: r
        for r in json.loads((OUT / "audit.json").read_bytes())
        if r["method"] == "joint"
    }
    with (ROOT / "results.csv").open("x") as stream:
        writer = csv.DictWriter(
            stream,
            "case before before_issue after repeat identical moved refusal before_sha after_sha".split(),
        )
        writer.writeheader()
        for c in cases():
            label = c["label"]
            try:
                row = run_case(c, selection[label], saved[label], ROOT / label)
            except Exception as exc:
                row = dict(refusal=repr(exc))
            writer.writerow(dict(case=label, **row))
            stream.flush()


if __name__ == "__main__":
    main()
