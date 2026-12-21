"""Private ARG pilot. Run with dvbfixer Python; score in isolated PyRosetta Python."""

import csv
import json
import math
import subprocess
import sys
from pathlib import Path

PANEL = Path("tmp/holdout-dec21-new/panel")
GRID = Path("tmp/crystal-holdout-01")
FROZEN = Path("tmp/arg-coverage-02/blind.json")
PYTHON = Path.home() / "micromamba/envs/pyrosetta/bin/python"
FLAGS = "-constant_seed -jran 17 -mute all -no_optH true -ignore_unrecognized_res false"
RULE = (
    "Reproduce frozen spread (1..9); score each protein once with ref2015, "
    "no waters or crystal mates in score, imported H, no packing or minimization. "
    "Require every named protein heavy coordinate within 1e-5 A; allow added OXT only. "
    "Reject incomplete/nonfinite sets. Minimum total REU, tie by spread order. "
    "After choices: six-atom symmetry RMSD (NH1/NH2), no fit; hit <=1 A."
)


def save(path, data):
    with path.open("x") as f:
        json.dump(data, f, indent=2, allow_nan=False)


def choose(scores):
    if not scores or any(s is None or not math.isfinite(s) for s in scores):
        return None
    return min(range(len(scores)), key=scores.__getitem__)


def audit_import(pose, atoms):
    info = pose.pdb_info()
    seen = set()
    worst = 0.0
    extras = []
    for i in range(1, pose.size() + 1):
        res = pose.residue(i)
        site = (info.chain(i).strip(), str(info.number(i)), info.icode(i).strip())
        for j in range(1, res.nheavyatoms() + 1):
            if res.atom_type(j).is_virtual():
                continue
            key = (*site, res.atom_name(j).strip())
            if key in seen:
                raise ValueError(f"duplicate {key}")
            seen.add(key)
            if key not in atoms and key[-1] == "OXT":
                extras.append(key)
                continue
            name, expected = atoms[key]
            v = res.xyz(j)
            delta = math.dist(expected, (v.x, v.y, v.z))
            if res.name3().strip() != name or not math.isfinite(delta) or delta > 1e-5:
                raise ValueError(f"{key}: {name} -> {res.name3()}, delta={delta}")
            worst = max(worst, delta)
    if missing := atoms.keys() - seen:
        raise ValueError(f"lost {len(missing)} atoms including {min(missing)}")
    return dict(checked=len(atoms), max_shift=worst, added_oxt=extras)


def worker(out):
    import pyrosetta as pr

    pr.init(FLAGS)
    sf = pr.create_score_function("ref2015")
    report = []
    for job in json.load(sys.stdin):
        row = dict(source_sha=job["source_sha"], index=job["index"], score=None)
        try:
            pose = pr.Pose()
            pr.rosetta.core.import_pose.pose_from_pdbstring(pose, job["pdb"])
            atoms = {tuple(k): (name, p) for k, name, p in job["atoms"]}
            row.update(audit_import(pose, atoms))
            energy = float(sf(pose))
            if not math.isfinite(energy):
                raise ValueError("nonfinite score")
            row["score"] = energy
        except Exception as exc:
            row["failure"] = repr(exc)
        report.append(row)
    save(out / "scores.json", dict(version=pr.version(), scores=report))


def main(out):
    import numpy as np

    from scripts.probe_arg_coverage import NAMES, errors, freeze, inventory, sha, xyz
    from scripts.probe_public_branch_panel import key

    out.mkdir()
    cases = [c for c in json.loads((PANEL / "plan.json").read_bytes())
             if c["targets"][0]["res"] == "ARG"]
    frozen = json.loads(FROZEN.read_bytes())
    ids = {c["source_sha"]: frozen[c["source_sha"]]["spread"] for c in cases}
    if len(cases) != 8 or len(ids) != 8:
        raise ValueError("expected eight distinct masks")
    save(out / "rule.json", dict(rule=RULE, flags=FLAGS, spread=ids, python=str(PYTHON),
                                 adapter="Use masked source residue names, ignore virtual atoms"))
    jobs, points, rows = [], {}, []
    for c in cases:
        digest = c["source_sha"]
        row = dict(case=c["label"], source_sha=digest, index=None, sym_rmsd=None,
                   failure="", waters_excluded=None)
        rows.append(row)
        try:
            pts, pools = freeze(PANEL, GRID, c)
            spread = ids[digest]
            if pools["spread"] != spread or not 1 <= len(set(spread)) == len(spread) <= 9:
                raise ValueError("invalid or changed spread")
            points[digest] = pts
            data = (GRID / (c["label"] + ".pdb")).read_bytes()
            hetero = [l for l in inventory(data).values() if l.startswith(b"HETATM")]
            if any(l[17:20] != b"HOH" for l in hetero):
                raise ValueError("non-water heterogen")
            row["waters_excluded"] = len(hetero)
            site = c["targets"][0]["site"]
            original = inventory(Path(c["input"]).read_bytes())
            for idx in spread:
                changes = {(*site, n): p for n, p in zip(NAMES, pts[idx], strict=True)}
                lines = []
                for line in data.splitlines(True):
                    if line.startswith(b"ATOM  "):
                        if key(line) in original:
                            line = line[:17] + original[key(line)][17:20] + line[20:]
                        if key(line) in changes:
                            coords = "".join(f"{v:8.3f}" for v in changes[key(line)])
                            line = line[:30] + coords.encode() + line[54:]
                        lines.append(line)
                    elif line.startswith(b"TER"):
                        lines.append(line)
                pdb = b"".join(lines) + b"END\n"
                atoms = [(k, l[17:20].decode(), xyz(l)) for k, l in inventory(pdb).items()]
                jobs.append(dict(source_sha=digest, index=idx, pdb=pdb.decode(), atoms=atoms))
        except Exception as exc:
            row["failure"] = repr(exc)
    scores = {}
    with (out / "worker.log").open("x") as log:
        try:
            subprocess.run([PYTHON, __file__, "--worker", out], input=json.dumps(jobs),
                           text=True, stdout=log, stderr=subprocess.STDOUT, check=True)
            report = json.loads((out / "scores.json").read_bytes())
            scores = {(s["source_sha"], s["index"]): s["score"] for s in report["scores"]}
        except (OSError, subprocess.CalledProcessError) as exc:
            for row in rows:
                row["failure"] = row["failure"] or repr(exc)
    for row in rows:
        if row["failure"]:
            continue
        digest = row["source_sha"]
        pos = choose([scores.get((digest, i)) for i in ids[digest]])
        if pos is None:
            row["failure"] = "incomplete scores; see scores.json"
        else:
            row["index"] = ids[digest][pos]
    save(out / "choices.json", rows)
    for row, c in zip(rows, cases, strict=True):
        if row["failure"]:
            continue
        try:
            parent = Path(c["parent"]).read_bytes()
            if sha(parent) != c["parent_sha"]:
                raise ValueError("parent changed")
            ref = inventory(parent)
            site = c["targets"][0]["site"]
            target = np.array([xyz(ref[*site, n]) for n in NAMES])
            row["sym_rmsd"] = float(errors(points[row["source_sha"]], target)[row["index"]])
        except Exception as exc:
            row["failure"] = repr(exc)
    with (out / "results.csv").open("x") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    if sys.argv[1] == "--worker":
        worker(Path(sys.argv[2]))
    else:
        main(Path(sys.argv[1]))
