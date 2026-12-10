"""Freeze and independently read back every eligible heavy pose from a private grid."""
import argparse
import csv
import json
import math
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from scripts.chemical_reconstruction_geometry_comparison import audit, topology
from scripts.probe_long_rotamer_availability import rotated_points
from scripts.probe_matched_coverage import SWAP, evaluate
from scripts.probe_public_branch_panel import sha
from scripts.readback_matched_coverage import readback


def freeze(panel, out):
    jobs = []
    for case in json.loads((panel / "plan.json").read_bytes()):
        label = case["label"]
        folder = out / label
        folder.mkdir()
        source = Path(case["input"]).read_bytes()
        if sha(source) != case["source_sha"]:
            raise ValueError("damaged source digest mismatch")
        dest = folder / "input.pdb"
        dest.write_bytes(source)
        case["input"] = str(dest)
        path, = (panel / label / "trial-1").glob("*shared*/*heavy*/pregrid-*.pdb")
        target, = case["targets"]
        trials = json.loads(path.with_suffix(".json").read_bytes())
        grid = rotated_points(path, target, expand=True)
        for i, ((angles, points), trial) in enumerate(zip(grid, trials, strict=True)):
            if list(angles) != trial["angles"]:
                raise ValueError("grid enumeration changed")
            if trial["issues"]:
                continue
            pose = dict(site=target["site"], angles=angles,
                        points={n: [round(x, 3) for x in p] for n, p in points.items()})
            frozen = folder / f"pose-{i}.json"
            frozen.write_text(json.dumps(pose))
            jobs.append((case, frozen, 1))
    return jobs


def run(job):
    case, frozen, repeat = job
    folder = frozen.parent / f"{frozen.stem}-run-{repeat}"
    folder.mkdir()
    with (folder / "run.log").open("w") as log:
        rc = subprocess.run([sys.executable, "-m", "scripts.probe_pregrid_rescue", case["input"],
                             str(folder / "prepared.pdb"), str(frozen)], stdout=log, stderr=subprocess.STDOUT).returncode
    published = (folder / "prepared.pdb").exists()
    if (rc == 0) != published or published != (folder / "prepared.dat").exists():
        raise ValueError("exit status inconsistent with publication")


def score(job):
    case, frozen, repeat = job
    arm = f"{frozen.stem}-run-{repeat}"
    row = {k: str(v) for k, v in evaluate(case, arm).items()}
    readback(case, row)
    target, = case["targets"]
    site = tuple(target["site"])
    points = json.loads(frozen.read_bytes())["points"]
    truth = topology(case["parent"])[0]
    swap = {a: b for x, y in SWAP.get(target["res"], ()) for a, b in ((x, y), (y, x))}
    row["frozen_rmsd"] = min(math.sqrt(sum(math.dist(p, truth[(*site, m.get(n, n))])**2
                                           for n, p in points.items()) / len(points)) for m in ({}, swap))
    if row["published"] == "True":
        path = str(frozen.parent / arm / "prepared.pdb")
        coords = topology(path)[0]
        row["frozen_retained"] = all(math.dist(coords[(*site, n)], p) < 1e-6 for n, p in points.items())
        if not row["frozen_retained"]:
            raise ValueError("saved heavy pose differs from the frozen trial")
        details = []
        audit(path, target["res"], target["res"], site, points, contact_details=details)
        row["contacts"] = json.dumps(details)
    return row


def main(panel, out):
    out.mkdir()
    jobs = freeze(panel, out)
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(run, jobs))
        rows = [score(job) for job in jobs]
        repeats = [(c, p, i) for (c, p, _), row in zip(jobs, rows, strict=True)
                   if row["frozen_rmsd"] <= 1 and row.get("pass") is not True for i in (2, 3)]
        list(pool.map(run, repeats))
        rows.extend(score(job) for job in repeats)
    with (out / "verified.csv").open("x") as stream:
        writer = csv.DictWriter(stream, fieldnames=dict.fromkeys(k for row in rows for k in row), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    main(args.panel.resolve(), args.out.resolve())
