"""Private fixed-pose H repeat experiment. Run once per fresh output directory."""
import csv
import hashlib
import itertools
import json
import math
import os
import random
import statistics
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

CASES = {
    "2LYZ-A68": "tmp/crystal-old-02/long-2LYZ-after-CB-A68/61",
    "2LYZ-A114": "tmp/crystal-old-02/long-2LYZ-after-CB-A114/403",
    "1A32-A4": "tmp/crystal-holdout-01/long-1A32-after-CB-A4/19",
}
FLAGS = ["--heavy-backend", "chemical-reconstruction", "--atom-naming", "standard", "--keep-water"]
SEED = 20261221


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def launch(out):
    out.mkdir()
    jobs = []
    for label, src in CASES.items():
        files = {f: digest(Path(src) / f) for f in ("input.pdb", "input.dat")}
        for i in range(1, 4):
            for mode in ("ordinary", "fixed"):
                jobs.append(dict(case=label, src=src, files=files, mode=mode, repeat=i))
    plan = dict(
        jobs=jobs, flags=FLAGS, seed=SEED, python=sys.executable,
        design="Fresh CLI process each; ordinary default entropy; fixed Python random, "
        "numpy and PYTHONHASHSEED. No platform override. No retries or reference selection.",
        checks="All staged heavy keys/elements/residues/coordinates unchanged at PDB precision; "
        "baseline_readback with staged mask removed, local audit with contacts, strict global "
        "H bonds/siblings, DatRecord ownership and exact mask plus H coverage. Record failures.",
        distances="Every within-case pair: exact H keys, no fit or permutation, RMS and max "
        "Cartesian displacement in angstrom globally and on target. Retain all outputs.",
    )
    (out / "protocol.json").write_text(json.dumps(plan, indent=2))
    (out / "launcher.py").write_bytes(Path(__file__).read_bytes())

    def run(job):
        folder = out / job["case"] / (job["mode"] + str(job["repeat"]))
        folder.mkdir(parents=True)
        for name, expected in job["files"].items():
            path = folder / name
            path.write_bytes((Path(job["src"]) / name).read_bytes())
            if digest(path) != expected:
                raise ValueError("input drift")
        env = os.environ.copy()
        env.pop("PYTHONHASHSEED", None)
        cmd = ["dvbfixer"]
        if job["mode"] == "fixed":
            env["PYTHONHASHSEED"] = str(SEED)
            cmd = [sys.executable, str(out / "launcher.py"), "worker"]
        cmd += ["prepare", str(folder / "input.pdb"), "-o", str(folder / "prepared.pdb"), *FLAGS]
        with (folder / "run.log").open("w") as log:
            rc = subprocess.run(cmd, env=env, stdout=log, stderr=subprocess.STDOUT).returncode
        (folder / "execution.json").write_text(json.dumps(dict(command=cmd, rc=rc)))

    with ThreadPoolExecutor(3) as pool:
        list(pool.map(run, jobs))


def sibling_lower_bound(a, b):
    """Diagnostic lower bound, allowing arbitrary permutations at each parent."""
    from scipy.optimize import linear_sum_assignment
    from scipy.spatial.distance import cdist

    if not a or a.keys() != b.keys():
        raise ValueError("hydrogen parents changed")
    costs = []
    for k in a:
        if len(a[k]) != len(b[k]):
            raise ValueError("hydrogen count changed")
        cost = cdist(a[k], b[k], "sqeuclidean")
        costs.extend(cost[linear_sum_assignment(cost)])
    return len(costs), math.sqrt(sum(costs) / len(costs))


def permutation_report(out):
    from collections import defaultdict
    from itertools import combinations

    from scripts.chemical_reconstruction_geometry_comparison import topology

    rows = []
    for case in CASES:
        for mode in ("ordinary", "fixed"):
            groups = []
            for i in (1, 2, 3):
                coords, elements, graph = topology(str(out / case / f"{mode}{i}/prepared.pdb"))
                group = defaultdict(list)
                for k, element in elements.items():
                    if element == "H":
                        parent, = graph[k]
                        group[parent].append(coords[k])
                groups.append(group)
            for (i, a), (j, b) in combinations(enumerate(groups, 1), 2):
                n, rms = sibling_lower_bound(a, b)
                rows.append(dict(case=case, mode=mode, a=i, b=j, n=n, lower_rms=rms))
    with (out / "permutation.csv").open("x") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def differences(a, b):
    if not a or a.keys() != b.keys():
        raise ValueError("unmatched or empty H inventory")
    distances = {k: math.dist(a[k], b[k]) for k in sorted(a)}
    worst = max(distances, key=distances.get)
    return dict(changed=sum(d > 0 for d in distances.values()),
                rms=round(math.sqrt(sum(d*d for d in distances.values()) / len(a)), 6),
                maximum=round(distances[worst], 6), worst=":".join(worst))


def heavy_check(before, after, variants):
    from dvbfixer.ffutils.variants import VARIANT_TO_PARENT
    from scripts.probe_public_branch_panel import xyz

    def heavy(atoms):
        return {k: (l[76:78].strip(), xyz(l)) for k, l in atoms.items()
                if l[76:78].strip() not in (b"H", b"D")}

    changes = {}
    for k, line in before.items():
        if k not in after:
            return False, False, False
        old, new = (v[17:20].decode().strip() for v in (line, after[k]))
        if old != new:
            if VARIANT_TO_PARENT.get(new) != old:
                return heavy(before) == heavy(after), False, False
            changes[":".join(k[:3])] = new
    return heavy(before) == heavy(after), not changes, changes == variants


def h_failures(coords, elements, graph):
    """Explain strict hydrogen_bonds failures; keep its boolean authoritative."""
    siblings = {}
    for k, element in elements.items():
        if element != "H":
            continue
        if len(graph.get(k, ())) != 1:
            yield dict(atom=k, reason="degree")
            continue
        parent, = graph[k]
        length = math.dist(coords[k], coords[parent])
        if elements[parent] in {"H", "D"} or not 0.7 <= length <= 1.5:
            yield dict(atom=k, parent=parent, reason="bond", length=length)
            continue
        for other, d in siblings.setdefault(parent, []):
            sep = math.dist(coords[k], coords[other])
            cos = (length**2 + d**2 - sep**2) / (2 * length * d)
            if sep < 0.8 or not math.cos(math.radians(160)) <= cos <= 0.5:
                yield dict(atom=k, parent=parent, other=other, reason="siblings",
                           separation=sep, degrees=math.degrees(math.acos(max(-1, min(1, cos)))))
        siblings[parent].append((k, length))


def inspect_run(folder):
    from dvbfixer.ffutils.dat import DatRecord
    from scripts.chemical_reconstruction_geometry_comparison import audit, topology
    from scripts.probe_grid_strict import hydrogen_bonds, inventory, ownership
    from scripts.probe_h_ranked_rotamers import baseline_readback
    from scripts.probe_public_branch_panel import xyz

    path = folder / "prepared.pdb"
    staged, raw = (folder / "input.pdb").read_bytes(), path.read_bytes()
    before, after = inventory(staged), inventory(raw)
    initial = DatRecord.load(folder / "input.dat")
    final = DatRecord.load(path.with_suffix(".dat"))
    mask = initial.added_keys()
    (site,) = {k[:3] for k in mask}
    name = initial.added_atoms[0]["resname"]
    target = dict(site=site, res=name, names=sorted(k[-1] for k in mask))
    source = b"".join(l for k, l in before.items() if k not in mask)
    h = {k: xyz(l) for k, l in after.items() if l[76:78].strip() == b"H"}
    local = {k: v for k, v in h.items() if k[:3] == site}
    same, literal, variants = heavy_check(before, after, final.variant_overrides or {})
    checks = baseline_readback(path, source, target)
    coords, elements, graph = topology(str(path))
    contacts = []
    issues = audit(str(path), name, name, site, {k[-1]: coords[k] for k in mask},
                   contact_details=contacts)
    checks.update(heavy=same, variants=variants,
                  metadata=ownership(staged, initial) and ownership(raw, final)
                  and final.added_keys() == mask | h.keys(),
                  global_h=bool(h) and len(h) == sum(e == "H" for e in elements.values())
                  and hydrogen_bonds(coords, elements, graph))
    failures = list(h_failures(coords, elements, graph))
    if bool(failures) == checks["global_h"]:
        raise ValueError("global H diagnostic mismatch")
    details = dict(checks=checks, literal_resnames=literal, overrides=final.variant_overrides,
                   h_failures=failures,
                   contacts=contacts, issues=issues, n_h=len(h), n_local=len(local),
                   pdb=digest(path), dat=digest(path.with_suffix(".dat")))
    return details, h, local


def report(out):
    plan = json.loads((out / "protocol.json").read_text())
    results, rows, pairs = {}, [], []
    for job in plan["jobs"]:
        label, mode, i = job["case"], job["mode"], job["repeat"]
        tag = mode + str(i)
        folder = out / label / tag
        if any(digest(folder / f) != d for f, d in job["files"].items()):
            raise ValueError("input drift")
        rc = json.loads((folder / "execution.json").read_text())["rc"]
        row = dict(case=label, run=tag, rc=rc)
        rows.append(row)
        if rc:
            row["failed"] = "execution"
            continue
        details, h, local = inspect_run(folder)
        (folder / "audit.json").write_text(json.dumps(details, indent=2))
        checks = details["checks"]
        row.update(H=len(h), target_H=len(local), local=int(checks["geometry"]),
                   global_H=int(checks["global_h"]), heavy=int(checks["heavy"]),
                   labels=int(details["literal_resnames"]),
                   metadata=int(checks["metadata"] and checks["variants"] and checks["ownership"]),
                   failed=";".join(k for k, v in checks.items() if not v),
                   issues=";".join(details["issues"]))
        results.setdefault(label, {})[tag] = (h, local)
    for label, group in results.items():
        for a, b in itertools.combinations(group, 2):
            pair = dict(case=label, a=a, b=b)
            for prefix, x, y in zip(("", "target_"), group[a], group[b], strict=True):
                pair.update({prefix+k: v for k, v in differences(x, y).items()})
            pairs.append(pair)
    summary = []
    for label in CASES:
        for mode in ("ordinary", "fixed"):
            runs = [r for r in rows if r["case"] == label and r["run"].startswith(mode)]
            within = [p for p in pairs if p["case"] == label and
                      all(p[k].startswith(mode) for k in ("a", "b"))]
            counts = {k: sum(r.get(k, 0) for r in runs)
                      for k in ("local", "global_H", "heavy", "metadata")}
            medians = {k: statistics.median(p[k] for p in within) if within else None
                       for k in ("rms", "target_rms")}
            summary.append(dict(case=label, mode=mode, n=len(runs), **counts,
                                passed=sum(not r["failed"] for r in runs), **medians,
                                max_A=max((p["maximum"] for p in within), default=None)))
    for name, data in [("runs", rows), ("pairs", pairs), ("summary", summary)]:
        with (out / (name + ".csv")).open("w") as stream:
            writer = csv.DictWriter(stream, fieldnames=dict.fromkeys(k for r in data for k in r))
            writer.writeheader()
            writer.writerows(data)


if __name__ == "__main__" and sys.argv[1] == "worker":
    import numpy as np

    from dvbfixer.cli import main

    random.seed(SEED)
    np.random.seed(SEED)
    sys.argv = ["dvbfixer", *sys.argv[2:]]
    sys.exit(main())

if __name__ == "__main__" and sys.argv[1] == "launch":
    launch(Path(sys.argv[2]).resolve())

if __name__ == "__main__" and sys.argv[1] == "report":
    report(Path(sys.argv[2]).resolve())

if __name__ == "__main__" and sys.argv[1] == "permutation":
    permutation_report(Path(sys.argv[2]).resolve())
