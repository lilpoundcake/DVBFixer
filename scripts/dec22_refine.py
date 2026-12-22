"""Private single-start continuous ARG pilot. Run once from repository root."""

import csv
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation

from scripts import pilot_arg_crosscheck, pilot_arg_probe, pilot_arg_readback
from scripts.chemical_reconstruction_geometry_comparison import audit, topology
from scripts.pilot_arg_h import PARENTS, place, unit
from scripts.pilot_arg_plane import offset
from scripts.probe_arg_coverage import NAMES
from scripts.probe_crystal_colony import staged_bytes
from scripts.probe_grid_strict import RADII, image_gap, inventory, sha, verify_stage, xyz

ROOT = Path("tmp/dec22-refine-01")
START = Path("tmp/trial-plane-grid-01")
PROBE = Path.home() / "claude/dvbfixer/.artifacts/probe-xtb/probe-source/probe"
RULE = """One radial start; L-BFGS-B, chi1..4 within +/-25 degrees.
Minimize sum squared positive overlaps (A), plus sum (delta_deg/40)^2.
All unique pairs involving a new heavy or analytical side H beyond three
bonds, including internal pairs, against the asymmetric unit. vdW sums,
H 1.20 (polar 1.00), donor H/O 1.85, side N/O 2.90. Rebuild H each step.
Accept converged non-worsening PDB-rounded result only, geometry audit clean,
CD plane offset <=0.4 A, crystal gap >0 including self. No fallback."""
AXES = ("CA", "CB", "CG", "CD", "NE", "CZ", "NH1", "NH2")
HYDROGENS = [n for names in PARENTS.values() for n in names]
MOVING = NAMES + HYDROGENS


def rotate(frame, degrees):
    p = {n: np.asarray(frame[n], float) for n in AXES}
    for i, angle in enumerate(degrees):
        a, b = (p[n] for n in AXES[i:i+2])
        rot = Rotation.from_rotvec(unit(b-a) * np.deg2rad(angle))
        for n in AXES[i+2:]:
            p[n] = b + rot.apply(p[n]-b)
    return p


def pairs(path, site):
    coords, elements, graph = topology(str(path))
    adj = {k: v.copy() for k, v in graph.items()}
    keys = [(*site, n) for n in MOVING]
    for center, names in PARENTS.items():
        for n in names:
            k = (*site, n)
            if k in adj:
                raise ValueError("observed H")
            adj[k] = {(*site, center)}
            adj[*site, center].add(k)
    # CB to any generated H is <9 A by contour length.
    cb = np.array(coords[*site, "CB"])
    moving = set(keys)
    fixed = [k for k, p in coords.items()
             if k not in moving and np.linalg.norm(cb-p) < 10 + 2*max(RADII.values())]
    keys.extend(fixed)
    radii = [RADII[elements[k]] if k in elements else
             (1.0 if k[-1].startswith(("HE", "HH")) else 1.2) for k in keys]
    rows = []
    for i, n in enumerate(MOVING):
        near = {keys[i]}
        for _ in range(3):
            near |= {b for a in near for b in adj[a]}
        for j in range(i+1, len(keys)):
            if keys[j] in near:
                continue
            cutoff = radii[i]+radii[j]
            if elements.get(keys[j]) == "O":
                if n.startswith(("HE", "HH")):
                    cutoff = 1.85
                elif n.startswith("N"):
                    cutoff = 2.9
            rows.append((i, j, cutoff))
    i, j, cutoff = np.asarray(rows).T
    return i.astype(int), j.astype(int), cutoff, np.array([coords[k] for k in fixed])


def terms(frame, delta, contacts):
    i, j, cutoff, fixed = contacts
    points = frame | place(frame, "ARG")
    p = np.vstack(([points[n] for n in MOVING], fixed))
    clash = np.maximum(0, cutoff-np.linalg.norm(p[i]-p[j], axis=1))**2
    internal = j < len(MOVING)
    return [float(clash[internal].sum()), float(clash[~internal].sum()),
            float(np.sum((delta/40)**2))]


def refine(case, pose, log, *, root=ROOT):
    target, = case["targets"]
    site = tuple(target["site"])
    source = Path(case["input"]).read_bytes()
    base = inventory(source)
    mask = {(*site, n) for n in NAMES}
    if (sha(source) != case["source_sha"] or target["res"] != "ARG"
            or sorted(target["names"]) != NAMES or sorted(pose) != NAMES or mask & base.keys()):
        raise ValueError("invalid input")
    frame = {n: xyz(base[*site, n]) for n in ("CA", "CB")} | pose
    path = root / "starts" / (case["source_sha"] + ".pdb")
    path.write_bytes(staged_bytes(case, source, pose))
    contacts = pairs(path, site)
    log["before"] = terms(frame, np.zeros(4), contacts)
    result = minimize(lambda d: sum(terms(rotate(frame, d), d, contacts)),
                      np.zeros(4), method="L-BFGS-B", bounds=[(-25, 25)]*4,
                      options={"eps": 1e-5, "maxls": 50})
    p = rotate(frame, result.x)
    candidate = {n: np.round(p[n], 3).tolist() for n in NAMES}
    staged = staged_bytes(case, source, candidate)
    verify_stage(case, source, candidate, staged)
    atoms = inventory(staged)
    if atoms.keys() != base.keys() | mask or any(atoms[k] != base[k] for k in base):
        raise ValueError("changed observation")
    issues = list(audit(str(path), "ARG", "ARG", site, candidate))
    gap = image_gap(source, staged, mask)
    plane = offset(candidate)
    after = terms(frame | candidate, result.x, contacts)
    log.update(delta=result.x.tolist(), solver=result.message, after=after, candidate=candidate,
               gap_A=gap if np.isfinite(gap) else "inf", plane_A=plane, issues=issues)
    if not result.success:
        issues.append("solver")
    if not sum(after) <= sum(log["before"]):
        issues.append("worse")
    if not plane <= 0.4:
        issues.append("plane")
    if not gap > 0:
        issues.append("images")
    if issues:
        raise ValueError(";".join(issues))
    return candidate


def save(name, value):
    with (ROOT / name).open("x") as stream:
        json.dump(value, stream, indent=2, allow_nan=False)


def freeze():
    ROOT.mkdir()
    (ROOT / "starts").mkdir()
    files = [Path(__file__), START / "grid.json", START / "picks.csv"]
    save("rule.json", dict(rule=RULE, hashes={str(p): sha(p.read_bytes()) for p in files}))
    panels = json.loads(files[1].read_bytes())
    with files[2].open() as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != len(panels) or len(rows) != 18:
        raise ValueError("incomplete panel")
    grid, logs = {}, []
    for panel, index in pilot_arg_readback.selections(panels, rows):
        case = panel["case"]
        digest = case["source_sha"]
        log = dict(case=case["label"], source_sha=digest, start=index, index="", refusal="")
        poses = {}
        try:
            if not index:
                raise ValueError("no radial start")
            poses[index] = refine(case, panel["poses"][index], log)
            log["index"] = index
        except ValueError as exc:
            log["refusal"] = str(exc)
        grid[digest] = dict(case=case, poses=poses, first=int(index) if poses else None, spread=[])
        logs.append(log)
        print(log["case"], log["refusal"] or "accepted", flush=True)
    save("blind.json", logs)
    save("grid.json", grid)
    with (ROOT / "picks.csv").open("x") as stream:
        writer = csv.DictWriter(stream, "case source_sha index refusal".split(),
                                extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(logs)
    save("freeze.json", {n: sha((ROOT / n).read_bytes())
                         for n in ("rule.json", "grid.json", "blind.json", "picks.csv")})


def replay():
    for n, digest in json.loads((ROOT / "freeze.json").read_bytes()).items():
        if sha((ROOT / n).read_bytes()) != digest:
            raise ValueError("changed freeze")
    pilot_arg_readback.run(ROOT, "refine", ROOT / "picks.csv")
    pilot_arg_probe.main(ROOT, PROBE, [ROOT / "refine.csv"])
    pilot_arg_crosscheck.main(ROOT, PROBE)


if __name__ == "__main__":
    freeze()
    replay()
