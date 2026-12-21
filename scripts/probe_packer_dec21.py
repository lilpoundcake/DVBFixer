"""Private PULCHRA backbone hints. Run freeze, then score as separate commands."""
import argparse
import csv
import hashlib
import json
import math
import statistics
import subprocess
from pathlib import Path

from scripts.probe_long_rotamer_availability import SWAP, enumerate_poses, topology


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rms(a, b, res):
    if not a or a.keys() != b.keys():
        raise ValueError("incomplete mask")
    swap = {i: j for x, y in SWAP.get(res, ()) for i, j in ((x, y), (y, x))}
    return min(math.sqrt(sum(math.dist(p, b[m.get(n, n)])**2 for n, p in a.items()) / len(a))
               for m in ({}, swap))


def hint(source, target, binary, dest):
    chain, number, ic = target["site"]
    lines = [s for s in source.read_text().splitlines() if s.startswith("ATOM  ")
             and s[21] == chain and s[12:16].strip() in {"N", "CA", "C", "O"}]
    if ic or any(s[26] != " " or s[16] != " " for s in lines):
        raise ValueError("ambiguous PULCHRA numbering")
    (dest / "masked.pdb").write_text("\n".join(lines) + "\nEND\n")
    with (dest / "run.log").open("x") as log:
        subprocess.run([binary, "-v", "-c", "-b", "masked.pdb"], cwd=dest,
                       stdout=log, stderr=subprocess.STDOUT, check=True, timeout=30)

    def extract(records):
        atoms = {}
        for s in records:
            if s.startswith("ATOM  ") and s[22:26].strip() == number:
                n = s[12:16].strip()
                if n in atoms or s[17:20] != target["res"]:
                    raise ValueError("ambiguous PULCHRA site")
                atoms[n] = tuple(float(s[i:i+8]) for i in (30, 38, 46))
        return atoms

    before = extract(lines)
    after = extract((dest / "masked.rebuilt.pdb").read_text().splitlines())
    if len(before) != 4 or any(after[n] != p for n, p in before.items()):
        raise ValueError("backbone mismatch")
    return {n: after[n] for n in target["names"]}


def choose(poses, prediction, res):
    return min((rms(p, prediction, res), i, p)
               for i, (p, valid) in enumerate(poses) if valid)


def freeze(root, out, plan):
    binary = (out / "pulchra").resolve()
    rows = {}
    for case in plan:
        t, = case["targets"]
        label = case["label"]
        source = root / label / "input.pdb"
        grid = root / "expanded" / (label + ".pdb")
        if digest(source) != case["source_sha"] or case["depth"] != "after-CB":
            raise ValueError(label)
        xyz = topology(str(source))[0]
        if any((*t["site"], n) in xyz for n in t["names"]):
            raise ValueError("unmasked input")
        dest = out / label
        dest.mkdir()
        prediction = hint(source, t, binary, dest)
        poses = list(enumerate_poses(grid, t, expand=True))
        distance, idx, chosen = choose(poses, prediction, t["res"])
        rows[label] = dict(target=t, source=digest(source), grid=digest(grid),
                           hint=prediction, distance=distance, index=idx, chosen=chosen,
                           total=len(poses), valid=sum(ok for _, ok in poses))
        print(label, idx, flush=True)
    if len(rows) != len(plan) or len(rows) != 13:
        raise ValueError("incomplete cohort")
    lock = out / "choices.json"
    with lock.open("x") as f:
        json.dump(dict(binary=digest(binary), script=digest(Path(__file__)), rows=rows),
                  f, indent=2, allow_nan=False)
    print(digest(lock))


def score(root, out, plan, sha):
    lock = out / "choices.json"
    if digest(lock) != sha:
        raise ValueError("choices digest mismatch")
    frozen = json.loads(lock.read_bytes())["rows"]
    if len(frozen) != 13 or set(frozen) != {c["label"] for c in plan}:
        raise ValueError("wrong cohort")
    with (root / "expanded/availability.csv").open() as f:
        controls = {r["case"]: r for r in csv.DictReader(f)}
    rows = []
    for case in plan:
        label = case["label"]
        r, base = frozen[label], controls[label]
        t, = case["targets"]
        if (r["target"] != t or r["source"] != base["source_sha"]
                or r["valid"] != int(base["passed_heavy"])
                or digest(Path(case["parent"])) != case["parent_sha"]):
            raise ValueError(label)
        xyz = topology(case["parent"])[0]
        truth = {n: xyz[(*t["site"], n)] for n in t["names"]}
        rows.append(dict(case=label, res=t["res"], selected=float(base["selected"]),
                         packing=float(base["packing"]), hint=rms(r["hint"], truth, t["res"]),
                         chosen=rms(r["chosen"], truth, t["res"]), oracle=float(base["oracle_heavy"])))
    with (out / "scores.csv").open("x") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    for k in list(rows[0])[2:]:
        values = [r[k] for r in rows]
        print(k, statistics.mean(values), statistics.median(values), sum(v <= 2 for v in values))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("freeze", "score"))
    parser.add_argument("out", type=Path)
    parser.add_argument("--sha")
    args = parser.parse_args()
    root = Path("tmp/paired-dec21-01")
    plan = json.loads((root / "plan.json").read_bytes())
    if args.stage == "freeze":
        freeze(root, args.out, plan)
    else:
        score(root, args.out, plan, args.sha)
