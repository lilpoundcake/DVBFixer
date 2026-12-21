"""Private ARG pilot. Freeze corrected grid and radial picks before readback."""

import csv
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from scripts import pilot_arg_crosscheck, pilot_arg_probe, pilot_arg_readback, pilot_contacts
from scripts.chemical_reconstruction_geometry_comparison import audit
from scripts.pilot_arg_plane import offset, planarize
from scripts.probe_arg_coverage import NAMES, clear_indices, errors, shortlists
from scripts.probe_crystal_colony import support
from scripts.probe_grid_strict import checked_start, inventory, sha, xyz
from scripts.probe_long_rotamer_availability import rotated_points

ROOT = Path("tmp/trial-plane-grid-01")
RULE = Path("docs/research/arg-pilot-training-2026-12-21.json")


def correct(pose):
    before = offset(pose)
    if before <= 0.4:
        return pose, before, before
    result = planarize(pose)
    return result, before, offset(result)


def rank(points, ids, source, site, weights):
    if not ids:
        return None, []
    features = pilot_contacts.features(points[ids], pilot_contacts.atoms(source), site)
    scores = (features * weights).sum(axis=(1, 2, 3))
    return ids[int(scores.argmax())], scores.tolist()


def build(job):
    panel, grid, case, weights = job
    (target,) = case["targets"]
    if sorted(target["names"]) != NAMES:
        raise ValueError("unexpected ARG mask")
    site = tuple(target["site"])
    source, _, heavy, _, base, _ = checked_start(panel, grid, case)
    points, valid, offsets, rejected = [], [], [], {}
    for i, (_, raw) in enumerate(rotated_points(heavy, target, expand=True)):
        pose, before, after = correct({n: np.round(raw[n], 3).tolist() for n in NAMES})
        offsets.append((before, after))
        points.append([pose[n] for n in NAMES])
        issues = audit(str(heavy), "ARG", "ARG", site, pose)
        if before > 0.4 and after > 0.01:
            issues = [*issues, "residual-plane"]
        if issues:
            rejected[i] = issues
        else:
            valid.append(i)
    if len(points) != 729:
        raise ValueError("unexpected grid size")
    points = np.asarray(points)
    clear = []
    if valid:
        clear = [valid[j] for j in clear_indices(source, points[valid], base, site)]
    for i in set(valid) - set(clear):
        rejected[i] = ["image"]
    top, spread = shortlists(support(points[clear], NAMES, "ARG")) if clear else ([], [])
    index, scores = rank(points, clear, source, site, weights)
    poses = {str(i): dict(zip(NAMES, points[i].tolist(), strict=True)) for i in clear}
    entry = dict(case=case, poses=poses, first=clear[top[0]] if top else None,
                 spread=[clear[i] for i in spread])
    log = dict(case=case["label"], source_sha=case["source_sha"], index=index,
               refusal="" if clear else "no clear pose", clear=clear, scores=scores,
               offsets=offsets, rejected=rejected, heavy_sha=sha(heavy.read_bytes()))
    return entry, log


def save(name, value):
    with (ROOT / name).open("x") as stream:
        json.dump(value, stream, allow_nan=False)


def freeze():
    ROOT.mkdir()
    rule = json.loads(RULE.read_bytes())
    if rule["edges"] != pilot_contacts.EDGES:
        raise ValueError("radial bins changed")
    weights = np.array(rule["weights"])
    jobs = []
    for folder, grid in pilot_arg_readback.PANELS:
        panel = Path("tmp") / folder
        for case in json.loads((panel / "plan.json").read_bytes()):
            if case["targets"][0]["res"] == "ARG":
                jobs.append((panel, Path("tmp") / grid, case, weights))
    if len(jobs) != 18 or len({job[2]["source_sha"] for job in jobs}) != 18:
        raise ValueError("unexpected panel")
    panels, logs = {}, []
    with ProcessPoolExecutor(3) as pool:
        for entry, log in pool.map(build, jobs):
            panels[log["source_sha"]] = entry
            logs.append(log)
            print(log["case"], len(log["clear"]), log["index"], flush=True)
    save("grid.json", panels)
    save("blind.json", logs)
    with (ROOT / "picks.csv").open("x") as stream:
        writer = csv.DictWriter(stream, "case source_sha index refusal".split(),
                                extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(logs)
    save("freeze.json", {str(p): sha(p.read_bytes()) for p in
                         (RULE, ROOT / "grid.json", ROOT / "blind.json", ROOT / "picks.csv")})


def compare():
    rows = []
    for arm, root in (("original", Path("tmp/rank-h-01")), ("corrected", ROOT)):
        panels = json.loads((root / "grid.json").read_bytes())
        with (root / "analytical/paired.csv").open() as stream:
            for row in csv.DictReader(stream):
                if row["method"] != "contacts":
                    continue
                panel = panels[row["source_sha"]]
                case = panel["case"]
                parent = Path(case["parent"]).read_bytes()
                if sha(parent) != case["parent_sha"]:
                    raise ValueError("parent changed")
                site = case["targets"][0]["site"]
                base = inventory(parent)
                ref = np.array([xyz(base[*site, n]) for n in NAMES])
                poses = panel["poses"]
                points = np.array([[p[n] for n in NAMES] for p in poses.values()])
                err = errors(points, ref)
                if abs(err[list(poses).index(row["index"])] - float(row["sym_rmsd"])) > 1e-10:
                    raise ValueError("selection mismatch")
                rows.append(dict(arm=arm, clear=len(err), best=err.min(),
                                 clear_hits=int((err <= 1).sum()), **row))
    if len(rows) != 36 or any({r["source_sha"] for r in rows[i:i+18]} != set(panels)
                             for i in (0, 18)):
        raise ValueError("incomplete comparison")
    with (ROOT / "comparison.csv").open("x") as stream:
        writer = csv.DictWriter(stream, rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    if sys.argv[1] == "freeze":
        freeze()
    elif sys.argv[1] == "readback":
        for name, digest in json.loads((ROOT / "freeze.json").read_bytes()).items():
            if sha(Path(name).read_bytes()) != digest:
                raise ValueError("changed freeze")
        pilot_arg_readback.run(ROOT, "contacts", ROOT / "picks.csv")
    elif sys.argv[1] == "probe":
        probe = Path(sys.argv[2])
        pilot_arg_probe.main(ROOT, probe, [ROOT / "contacts.csv"])
        pilot_arg_crosscheck.main(ROOT, probe)
    elif sys.argv[1] == "compare":
        compare()
