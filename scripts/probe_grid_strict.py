"""Reconstruct legacy research choices from the frozen start, then audit saved pairs."""

import csv
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.spatial.distance import cdist

from dvbfixer.diagnose.geometry import VDW_RADII_ANGSTROM as RADII
from dvbfixer.ffutils.dat import DatRecord
from scripts.chemical_reconstruction_geometry_comparison import topology
from scripts.probe_crystal_colony import choose, crystal_images, staged_bytes, xray_cell
from scripts.probe_h_ranked_rotamers import baseline_readback
from scripts.probe_long_rotamer_availability import enumerate_poses
from scripts.probe_public_branch_panel import key, records, sha, xyz


def inventory(data):
    rows = records(data)
    result = {key(l): l for l in rows}
    if len(result) != len(rows):
        raise ValueError("ambiguous PDB identity")
    return result


def ownership(data, record):
    atoms = inventory(data)
    if len(record.added_keys()) != len(record.added_atoms):
        return False
    for a in record.added_atoms:
        k = tuple(a[n].strip() for n in ("chain", "resid", "icode", "atom"))
        if k not in atoms:
            return False
        line = atoms[k]
        if (line[17:20].decode().strip(), line[76:78].decode().strip()) != (
            a["resname"],
            a["element"],
        ):
            return False
    return True


def hydrogen_bonds(coords, elements, graph):
    siblings = {}
    for k, element in elements.items():
        if element != "H":
            continue
        if len(graph.get(k, ())) != 1:
            return False
        (parent,) = graph[k]
        length = math.dist(coords[k], coords[parent])
        if elements[parent] in {"H", "D"} or not 0.7 <= length <= 1.5:
            return False
        for other, distance in siblings.setdefault(parent, []):
            separation = math.dist(coords[k], coords[other])
            cosine = (length**2 + distance**2 - separation**2) / (2 * length * distance)
            # Gross distortion screen: sibling H-X-H must lie within 60–160 degrees.
            if separation < 0.8 or not math.cos(math.radians(160)) <= cosine <= 0.5:
                return False
        siblings[parent].append((k, length))
    return True


def image_gap(source, data, mask):
    """Include images of generated atoms as well as images of the fixed environment."""
    if not xray_cell(source):
        return None
    atoms = inventory(data)
    points = np.array([xyz(atoms[k]) for k in sorted(mask)])
    radii = np.array([RADII[atoms[k][76:78].decode().strip()] for k in sorted(mask)])
    center = points.mean(axis=0)
    radius = np.linalg.norm(points - center, axis=1).max() + radii.max() + max(RADII.values())
    context = source + b"\n" + b"".join(atoms[k] for k in sorted(mask))
    margin = math.inf
    for image, sizes in crystal_images(context, center, radius):
        gap = cdist(points, image) - radii[:, None] - sizes + 0.9
        margin = min(margin, float(gap.min()))
    return margin


def check_pose(data, site, pose):
    atoms = inventory(data)
    return all((*site, n) in atoms and xyz(atoms[*site, n]) == tuple(p) for n, p in pose.items())


def verify_stage(case, source, pose, staged):
    # Historical runs iterated an unordered atom set. Recover only its permutation.
    site = tuple(case["targets"][0]["site"])
    ordered = {k[-1]: pose[k[-1]] for k in inventory(staged) if k[:3] == site and k[-1] in pose}
    if ordered.keys() != pose.keys() or staged != staged_bytes(case, source, ordered):
        raise ValueError("staged pose mismatch")


def checked_start(panel, grid, case):
    label = case["label"]
    (target,) = case["targets"]
    source = Path(case["input"]).read_bytes()
    if sha(source) != case["source_sha"]:
        raise ValueError("input changed")
    site = tuple(target["site"])
    mask = {(*site, n) for n in target["names"]}
    start = (panel / label / "shared-heavy/prepared.pdb").read_bytes()
    heavy = grid / (label + ".pdb")
    stripped = b"".join(
        l
        for l in start.splitlines(True)
        if not (l.startswith((b"ATOM  ", b"HETATM")) and l[76:78].strip() in (b"H", b"D"))
    )
    if stripped != heavy.read_bytes():
        raise ValueError("changed grid start")
    observed, base = inventory(source), inventory(stripped)
    if (
        base.keys() != observed.keys() | mask
        or mask & observed.keys()
        or any(xyz(base[k]) != xyz(l) for k, l in observed.items())
    ):
        raise ValueError("start does not match mask")
    return source, start, heavy, stripped, base, mask


def replay(panel, grid, case, choices):
    label = case["label"]
    (target,) = case["targets"]
    site = tuple(target["site"])
    source, start, heavy, stripped, base, mask = checked_start(panel, grid, case)
    poses = {
        i: p for i, (p, valid) in enumerate(enumerate_poses(heavy, target, expand=True)) if valid
    }
    ids = list(poses)
    plain, crystal, _ = choose(source, target, list(poses.values()))
    expected = {"crystal": None if crystal is None else ids[crystal], "support": ids[plain]}
    selected = None
    for method in ("crystal", "support", "shared"):
        root = panel / label
        if method != "shared":
            entry = choices[label, method]
            i = entry["index"]
            if entry["source_sha"] != sha(source) or i != expected[method]:
                raise ValueError(f"{label}: selection mismatch")
            if i is None:
                continue
            root = grid / label / str(i)
            staged = (root / "input.pdb").read_bytes()
            verify_stage(case, source, poses[i], staged)
            if (
                not ownership(staged, DatRecord.load(root / "input.dat"))
                or DatRecord.load(root / "input.dat").added_keys() != mask
            ):
                raise ValueError("invalid staged ownership")
        else:
            i = 0
            staged = stripped
        path = root / "shared-heavy/prepared.pdb"
        if not path.exists():
            continue
        raw = path.read_bytes()
        if not check_pose(
            raw,
            site,
            poses[i] if method != "shared" else {n: xyz(base[*site, n]) for n in target["names"]},
        ):
            raise ValueError("output pose mismatch")
        checks = baseline_readback(path, source, target)
        checks["metadata"] = ownership(raw, DatRecord.load(path.with_suffix(".dat")))
        checks["hydrogen_bonds"] = hydrogen_bonds(*topology(str(path)))
        gap = image_gap(source, raw, mask)
        checks["crystal"] = gap is None or gap > 0
        accept = selected is None and all(checks.values())
        if accept:
            selected = method
        yield dict(
            case=label,
            source_sha=sha(source),
            method=method,
            index=i,
            start_sha=sha(start),
            grid_sha=sha(stripped),
            staged_sha=sha(staged),
            staged_dat_sha=sha((root / "input.dat").read_bytes()) if method != "shared" else "",
            pdb_sha=sha(raw),
            dat_sha=sha(path.with_suffix(".dat").read_bytes()),
            crystal_margin=gap,
            failed=";".join(k for k, v in checks.items() if not v),
            selected=accept,
        )


def main(panel, grid, out):
    rows = json.loads((grid / "blind.json").read_bytes())
    choices = {(r["case"], r["method"]): r for r in rows}
    if len(rows) != len(choices):
        raise ValueError("duplicate choice")
    cases = json.loads((panel / "plan.json").read_bytes())
    result = [row for c in cases for row in replay(panel, grid, c, choices)]
    with out.open("x") as stream:
        writer = csv.DictWriter(stream, fieldnames=result[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(result)


if __name__ == "__main__":
    main(*(Path(p).resolve() for p in sys.argv[1:]))
