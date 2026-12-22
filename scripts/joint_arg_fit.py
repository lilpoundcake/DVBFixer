"""Private ARG experiment: python -m scripts.joint_arg_fit freeze PANEL OUT
then python -m scripts.joint_arg_fit replay OUT PROBE.
"""

import json
import math
import shutil
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.spatial.distance import cdist

from scripts import dec22_refine as local
from scripts import next_arg_hfit as hf
from scripts.dec22_audit import reconcile
from scripts.dec22_transfer import verify_freeze
from scripts.next_arg_rank import shortlist
from scripts.next_arg_rank_transfer import radial_job
from scripts.probe_grid_strict import ownership
from scripts.trial_arg_combined import TRAIN, TRAIN_SHA, checked
from scripts.trial_summary import read
from scripts.trial_transfer import write

RULE = """First five corrected radial scores, stable order. One joint L-BFGS-B
solve per start from zero, chi1..4 +/-25 deg and next_arg_hfit CH2 group
rotations +/-3 deg per component, planar NH groups +/-6 deg. Recompute the
analytical frame each step. Fixed environment includes H from the prepared
first radial pose, excluding all 11 moving H. Count each pair beyond three
bonds once: local vdW radii (polar H 1, carbon H 1.2), donor H/O 1.85,
side N/O 2.90 A. Sum positive overlap squared plus 8 times squared excess
above 0.30 A, plus sum (chi_delta/40)^2 + 0.08 sum H radians squared.
Require convergence, nonworsening after PDB rounding, <=0.11 A H movement
from rounded analytical, unchanged observed atoms, heavy audit, CD plane
<=0.4 A, positive self-inclusive heavy image gap. Max original radial minus
4 times final objective; ties earlier. No fallback or post-readback changes.
Evaluate prepared, analytical and frozen optimized H separately; expanded
Probe includes CB H. Count <=1 A symmetric and exact hits with all checks."""


def save(path, data):
    with path.open("x") as stream:
        json.dump(data, stream, allow_nan=False, indent=2)


def contacts(site, coords, elements, graph):
    """Dense cutoff matrix: unique internal, same-site fixed and external pairs."""
    mobile = [(*site, n) for n in local.MOVING]
    cb = coords[*site, "CB"]
    fixed = sorted(
        k
        for k in coords.keys() - set(mobile)
        if math.dist(cb, coords[k]) < 10 + 2 * max(local.RADII.values())
    )
    keys = mobile + fixed
    for center, names in local.PARENTS.items():
        for h in names:
            if graph[*site, h] != {(*site, center)}:
                raise ValueError("unexpected ARG hydrogen attachment")

    def radius(k):
        if elements[k] != "H":
            return local.RADII[elements[k]]
        (parent,) = graph[k]
        return 1.2 if elements[parent] == "C" else 1.0

    radii = np.array(list(map(radius, keys)))
    cuts = np.zeros((len(mobile), len(keys)))
    for i, key in enumerate(mobile):
        near = {key}
        for _ in range(3):
            near |= {b for a in near for b in graph[a]}
        for j in range(i + 1, len(keys)):
            if keys[j] in near:
                continue
            cuts[i, j] = radii[i] + radii[j]
            if elements[keys[j]] == "O":
                if key[-1].startswith(("HE", "HH")):
                    cuts[i, j] = 1.85
                elif elements[key] == "N":
                    cuts[i, j] = 2.90
    return keys, cuts, np.array([coords[k] for k in fixed]).reshape(-1, 3)


def terms(points, x, context, log=None):
    keys, cuts, fixed = context
    gap = np.maximum(0, cuts - cdist(points, np.vstack((points, fixed))))
    penalty = gap**2 + 8 * np.maximum(0, gap - 0.30) ** 2
    if log is not None:
        internal = np.array([k[:3] == keys[0][:3] for k in keys])
        log.update(
            internal=float(penalty[:, internal].sum()),
            external=float(penalty[:, ~internal].sum()),
            overlaps=[(keys[i], keys[j], gap[i, j]) for i, j in zip(*np.nonzero(gap), strict=True)],
        )
    return float(penalty.sum() + np.sum((x[:4] / 40) ** 2) + 0.08 * np.sum(np.deg2rad(x[4:]) ** 2))


def points(frame, x):
    h = hf.frame(frame)(np.deg2rad(x[4:]))
    return np.vstack(([frame[n] for n in local.NAMES], h))


def fit(case, source, pose, context, path, log):
    (target,) = case["targets"]
    site = tuple(target["site"])
    base = local.inventory(source)
    mask = {(*site, n) for n in local.NAMES}
    if (
        target["res"] != "ARG"
        or sorted(target["names"]) != local.NAMES
        or sorted(pose) != local.NAMES
        or mask & base.keys()
        or any((*site, h) in base for h in hf.NAMES)
    ):
        raise ValueError("invalid mask")
    frame = {n: np.array(local.xyz(base[*site, n])) for n in ("CA", "CB")} | pose
    path.write_bytes(local.staged_bytes(case, source, pose))
    zero = np.zeros(16)
    limits = np.r_[[25] * 4, np.rad2deg(hf.LIMIT)]

    def objective(x, record=None):
        return terms(points(local.rotate(frame, x[:4]), x), x, context, record)

    log.update(initial={}, final={})
    log["before"] = objective(zero, log["initial"])
    result = minimize(
        objective,
        zero,
        method="L-BFGS-B",
        bounds=list(zip(-limits, limits, strict=True)),
        options={"eps": 1e-5, "maxls": 50, "ftol": 1e-12, "gtol": 1e-7},
    )
    x = result.x
    rotated = local.rotate(frame, x[:4])
    candidate = {n: np.round(rotated[n], 3).tolist() for n in local.NAMES}
    rounded = frame | {n: np.array(p) for n, p in candidate.items()}
    final = points(rounded, x).round(3)
    shift = np.linalg.norm(final - points(rounded, zero).round(3), axis=1).max()
    after = terms(final, x, context, log["final"])
    staged = local.staged_bytes(case, source, candidate)
    local.verify_stage(case, source, candidate, staged)
    atoms = local.inventory(staged)
    if atoms.keys() != base.keys() | mask or any(atoms[k] != base[k] for k in base):
        raise ValueError("observation drift")
    issues = list(local.audit(str(path), "ARG", "ARG", site, candidate))
    gap = local.image_gap(source, staged, mask)
    plane = local.offset(candidate)
    if not result.success or not np.all(abs(x) <= limits):
        issues.append("solver")
    if not after <= log["before"]:
        issues.append("worse")
    if not shift <= 0.11:
        issues.append("H shift")
    if not plane <= 0.4:
        issues.append("plane")
    if not gap > 0:
        issues.append("images")
    log.update(
        candidate=candidate,
        hydrogens=dict(zip(hf.NAMES, final[-11:].tolist(), strict=True)),
        degrees=x.tolist(),
        solver=result.message,
        iterations=result.nit,
        after=after,
        gap_A="inf" if gap == math.inf else gap,
        plane_A=plane,
        shift_A=shift,
        issues=issues,
    )
    if not issues:
        log["score"] = log["radial"] - 4 * after


def environment(folder, case, source, pose):
    staged = (folder / "input.pdb").read_bytes()
    local.verify_stage(case, source, pose, staged)
    path = folder / "shared-heavy/prepared.pdb"
    raw = path.read_bytes()
    old, new = map(local.inventory, (staged, raw))
    if (
        json.loads(path.with_name("execution.json").read_bytes())["rc"]
        or not ownership(raw, hf.DatRecord.load(path.with_suffix(".dat")))
        or old.keys() != {k for k, line in new.items() if line[76:78].strip() != b"H"}
        or any(
            local.xyz(new[k]) != local.xyz(v) or new[k][76:78] != v[76:78] for k, v in old.items()
        )
    ):
        raise ValueError("invalid staged environment")
    return contacts(tuple(case["targets"][0]["site"]), *local.topology(str(path)))


def freeze(panel, root):
    verify_freeze(panel)
    root.mkdir()
    entries = json.loads((panel / "grid.json").read_bytes())
    rows = [r for r in read(panel / "choices.csv") if r["method"] in ("radial", "planar")]
    if len(rows) != len(entries) or {r["source_sha"] for r in rows} != entries.keys():
        raise ValueError("incomplete radial panel")
    files = [Path(__file__), Path(local.__file__), Path(hf.__file__), panel / "freeze.json"]
    for row in rows:
        if row["index"]:
            folder = panel / row["case"] / row["index"]
            files.append(folder / "input.pdb")
            files.extend(folder / "shared-heavy" / n for n in ("prepared.pdb", "prepared.dat"))
    save(
        root / "rule.json",
        dict(
            rule=RULE,
            panel=str(panel),
            weights=TRAIN_SHA,
            hashes={str(p): local.sha(p.read_bytes()) for p in files},
        ),
    )
    weights = np.array(json.loads(checked(TRAIN, TRAIN_SHA))["weights"])
    grid, picks, logs = {}, [], []
    for row in rows:
        digest = row["source_sha"]
        entry = entries[digest]
        case = entry["case"]
        blind = {k: case[k] for k in ("targets", "input", "source_sha")}
        attempts = []
        if row["index"]:
            job, scores = radial_job(dict(entry, case=blind), row, weights)
            source = checked(blind["input"], digest)
            folder = panel / row["case"] / row["index"]
            context = environment(folder, blind, source, entry["poses"][row["index"]])
            (root / "starts" / digest).mkdir(parents=True)
            for i, radial in shortlist(scores, job["poses"]):
                log = dict(index=i, radial=radial)
                fit(
                    blind,
                    source,
                    job["poses"][i],
                    context,
                    root / "starts" / digest / f"{i}.pdb",
                    log,
                )
                attempts.append(log)
        best = max((a for a in attempts if "score" in a), key=lambda a: a["score"], default=None)
        index = best["index"] if best else ""
        grid[digest] = dict(
            case=case,
            poses={index: best["candidate"]} if best else {},
            first=int(index) if index else None,
            spread=[],
        )
        pick = dict(
            case=case["label"],
            source_sha=digest,
            index=index,
            refusal="" if best else "no passing start",
        )
        picks.append(pick)
        logs.append(dict(pick, attempts=attempts))
        print(case["label"], index or "refused", flush=True)
    save(root / "trace.json", logs)
    save(root / "grid.json", grid)
    write(root / "picks.csv", picks)
    save(
        root / "freeze.json",
        {
            n: local.sha((root / n).read_bytes())
            for n in ("trace.json", "rule.json", "grid.json", "picks.csv")
        },
    )


def optimized(path, site, hydrogens, out):
    raw = path.read_bytes()
    dat = path.with_suffix(".dat")
    if hf.repair(raw, hf.DatRecord.load(dat), site) != raw or set(hydrogens) != set(hf.NAMES):
        raise ValueError("invalid analytical input")
    atoms = local.inventory(raw)
    changed = raw
    for name, point in hydrogens.items():
        line = atoms[*site, name]
        fields = "".join(f"{v:8.3f}" for v in point).encode()
        if len(fields) != 24 or not math.dist(local.xyz(line), point) <= 0.11:
            raise ValueError("invalid frozen H shift")
        changed = changed.replace(line, line[:30] + fields + line[54:], 1)
    out.parent.mkdir(parents=True)
    out.write_bytes(changed)
    shutil.copyfile(dat, out.with_suffix(".dat"))
    after = local.inventory(changed)
    if (
        hf.repair(changed, hf.DatRecord.load(out.with_suffix(".dat")), site) != raw
        or any(list(local.xyz(after[*site, n])) != p for n, p in hydrogens.items())
        or local.topology(str(path))[1:] != local.topology(str(out))[1:]
    ):
        raise ValueError("optimized H readback drift")


def replay(root, probe):
    for name, digest in json.loads((root / "freeze.json").read_bytes()).items():
        checked(root / name, digest)
    rule = json.loads((root / "rule.json").read_bytes())
    for name, digest in rule["hashes"].items():
        checked(name, digest)
    grid = json.loads((root / "grid.json").read_bytes())
    logs = {r["source_sha"]: r for r in json.loads((root / "trace.json").read_bytes())}
    reuse = {}
    for digest, entry in grid.items():
        case = entry["case"]
        for index, pose in entry["poses"].items():
            source = checked(case["input"], digest)
            for path in sorted((Path(rule["panel"]) / case["label"]).glob("*/input.pdb")):
                if not (path.parent / "shared-heavy/prepared.pdb").exists():
                    continue
                try:
                    local.verify_stage(case, source, pose, path.read_bytes())
                except ValueError:
                    continue
                environment(path.parent, case, source, pose)
                shutil.copytree(path.parent, root / case["label"] / index)
                reuse[digest] = str(path)
                break
    save(root / "reuse.json", reuse)
    local.pilot_arg_readback.run(root, "joint", root / "picks.csv")
    local.pilot_arg_probe.main(root, probe, [root / "joint.csv"])
    local.pilot_arg_crosscheck.main(root, probe)
    reconcile(root, ["joint"], root / "reconciled.csv")
    results = []
    for row in read(root / "reconciled.csv"):
        digest = row["source_sha"]
        if not row.get("pdb_sha"):
            results.append(dict(row, passed=False))
            continue
        case = grid[digest]["case"]
        (target,) = case["targets"]
        (best,) = [a for a in logs[digest]["attempts"] if a["index"] == row["index"]]
        path = root / "analytical" / row["pdb_sha"] / "prepared.pdb"
        out = root / "optimized" / digest / "prepared.pdb"
        optimized(path, tuple(target["site"]), best["hydrogens"], out)
        metrics = hf.evaluate(
            out, target, checked(case["input"], digest), probe, out.parent / "probe"
        )
        results.append(dict(row, **metrics, optimized_sha=local.sha(out.read_bytes())))
    save(root / "results.json", results)


if __name__ == "__main__":
    mode, a, b = sys.argv[1:]
    {"freeze": freeze, "replay": replay}[mode](Path(a), Path(b))
