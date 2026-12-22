"""Private guarded ARG H fit. Run with an unused output directory and Probe path."""

import csv
import json
import math
import subprocess
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation

from dvbfixer.ffutils.dat import DatRecord
from scripts.chemical_reconstruction_geometry_comparison import topology
from scripts.dec22_audit import expanded
from scripts.pilot_arg_crosscheck import repair
from scripts.pilot_arg_h import HEAVY, PARENTS, place, unit
from scripts.pilot_arg_probe import audit as probe_audit
from scripts.pilot_h_audit import audit
from scripts.probe_grid_strict import hydrogen_bonds, image_gap, inventory, sha, xyz
from scripts.probe_h_ranked_rotamers import baseline_readback

ROOT = Path("tmp/dec22-transfer-01")
NAMES = tuple(h for group in PARENTS.values() for h in group)
LIMIT = np.deg2rad([3] * 9 + [6] * 3)


def frame(p):
    start = place(p, "ARG")
    centers = np.array([p[n] for n, names in PARENTS.items() for _ in names])
    vectors = np.array([start[h] for h in NAMES]) - centers
    normals = np.array(
        [
            unit(np.cross(p[a] - p[n], p["CZ"] - p[n]))
            for n, a in (("NE", "CD"), ("NH1", "NE"), ("NH2", "NE"))
        ]
    )

    def rotate(x):
        rotations = np.vstack((x[:9].reshape(3, 3), normals * x[9:, None]))
        r = Rotation.from_rotvec(np.repeat(rotations, [2, 2, 2, 1, 2, 2], axis=0))
        return centers + r.apply(vectors)

    return rotate


def objective(site, coords, elements, graph, rotate):
    mobile = [(*site, h) for h in NAMES]
    keys = mobile + sorted(coords.keys() - set(mobile))
    fixed = np.array([coords[k] for k in keys[len(mobile) :]])
    cutoffs = {"H": 2.12, "C": 2.65, "N": 2.45, "O": 2.38, "S": 2.75}
    pairs = []
    for i, h in enumerate(mobile):
        (center,) = graph[h]
        if center != (*site, next(n for n, group in PARENTS.items() if h[-1] in group)):
            raise ValueError("unexpected H attachment")
        excluded = {h}
        for _ in range(3):
            excluded |= {b for a in excluded for b in graph[a]}
        radii = cutoffs if elements[center] == "C" else cutoffs | {"N": 1.95, "O": 1.85}
        for j in range(i + 1, len(keys)):
            k = keys[j]
            if k not in excluded and math.dist(coords[h], coords[k]) <= 4:
                pairs.append((i, j, radii[elements[k]]))
    a, b, d = zip(*pairs, strict=True)
    left, right = np.array(a), np.array(b)

    def energy(x):
        points = np.vstack((rotate(x), fixed))
        gaps = d - np.linalg.norm(points[left] - points[right], axis=1)
        return float(np.maximum(gaps, 0) ** 2 @ np.ones(len(gaps)) + 0.08 * (x @ x))

    return energy


def fit(path, site, out):
    data = path.read_bytes()
    dat = path.with_suffix(".dat")
    if repair(data, DatRecord.load(dat), site) != data:
        raise ValueError("expected analytical start")
    atoms = inventory(data)
    rotate = frame({n: np.array(xyz(atoms[*site, n])) for n in HEAVY})
    energy = objective(site, *topology(str(path)), rotate)
    zero = np.zeros(12)
    result = minimize(
        energy,
        zero,
        method="L-BFGS-B",
        bounds=list(zip(-LIMIT, LIMIT, strict=True)),
        options={"maxiter": 100, "ftol": 1e-12, "gtol": 1e-8},
    )
    if not result.success or not np.isfinite(result.fun) or np.any(abs(result.x) > LIMIT):
        raise ValueError(str(result.message))
    changed = data
    for h, point in zip(NAMES, rotate(result.x), strict=True):
        line = atoms[*site, h]
        fields = "".join(f"{v:8.3f}" for v in point).encode()
        if len(fields) != 24:
            raise ValueError("coordinate overflow")
        changed = changed.replace(line, line[:30] + fields + line[54:], 1)
    out.parent.mkdir()
    out.write_bytes(changed)
    out.with_suffix(".dat").write_bytes(dat.read_bytes())
    restored = out.read_bytes()
    after = inventory(restored)
    moves = []
    for h in NAMES:
        old, new = atoms[*site, h], after[*site, h]
        moves.append(math.dist(xyz(old), xyz(new)))
        restored = restored.replace(new, new[:30] + old[30:54] + new[54:], 1)
    if (
        restored != data
        or max(moves) > 0.11
        or topology(str(path))[1:] != topology(str(out))[1:]
        or dat.read_bytes() != out.with_suffix(".dat").read_bytes()
    ):
        raise ValueError("movement, topology or byte invariant")
    return dict(
        sha=sha(changed),
        max_A=max(moves),
        changed=sum(d > 0 for d in moves),
        initial=energy(zero),
        final=result.fun,
        radians=result.x.tolist(),
    )


def evaluate(path, target, source, probe, prefix):
    site = tuple(target["site"])
    checks = baseline_readback(path, source, target)
    checks["hydrogen_bonds"] = hydrogen_bonds(*topology(str(path)))
    mask = {(*site, n) for n in target["names"]}
    checks["images"] = bool(image_gap(source, path.read_bytes(), mask) > 0)
    metrics = audit(path, site)
    counts = probe_audit(probe, path, target, prefix)
    wide = expanded(prefix, site, counts["local"])
    passed = all(checks.values()) and metrics["site_pass"] and wide == 0
    return dict(
        broad=all(checks.values()),
        failed=[k for k, v in checks.items() if not v],
        site=metrics["site_pass"],
        expanded=wide,
        total=counts["total"],
        passed=passed,
        metrics=metrics,
    )


def checked(path, expected):
    data = path.read_bytes()
    if sha(data) != expected:
        raise ValueError(f"changed {path}")
    return data


def main(out, probe):
    out.mkdir()
    panels = json.loads((ROOT / "grid.json").read_bytes())
    with (ROOT / "analytical/paired.csv").open() as stream:
        rows = [r for r in csv.DictReader(stream) if r["method"] == "guarded"]
    if len(rows) != 10 or {r["source_sha"] for r in rows} != panels.keys():
        raise ValueError("incomplete panel")
    report = {}
    jobs = []
    for r in rows:
        case = panels[r["source_sha"]]["case"]
        (target,) = case["targets"]
        path = ROOT / "analytical" / r["pdb_sha"] / "prepared.pdb"
        folder = out / r["case"]
        folder.mkdir()
        entry = report[r["case"]] = dict(source=r["source_sha"], dat=r["dat_sha"])
        try:
            checked(path, r["after_sha"])
            checked(path.with_suffix(".dat"), r["dat_sha"])
            source = checked(Path(case["input"]), r["source_sha"])
        except Exception as exc:
            entry["error"] = repr(exc)
            continue
        entry["analytical"] = dict(sha=r["after_sha"])
        jobs.append((entry["analytical"], path, target, source, folder / "baseline"))
        for tag in ("first", "repeat"):
            dest = folder / tag / "prepared.pdb"
            try:
                entry[tag] = fit(path, tuple(target["site"]), dest)
                jobs.append((entry[tag], dest, target, source, dest.parent / "probe"))
            except Exception as exc:
                entry[tag] = dict(error=repr(exc))
        entry["identical"] = "sha" in entry["first"] and entry["first"] == entry["repeat"]
    (out / "frozen.json").write_text(json.dumps(report, indent=2))
    if subprocess.check_output([probe, "-version"], text=True).strip() != "probe.2.18.211005":
        raise ValueError("unexpected Probe version")
    for row, path, target, source, prefix in jobs:
        try:
            checked(path, row["sha"])
            row.update(evaluate(path, target, source, probe, prefix))
        except Exception as exc:
            row["error"] = repr(exc)
    (out / "results.json").write_text(json.dumps(report, indent=2))


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
