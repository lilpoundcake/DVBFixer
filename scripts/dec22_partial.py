"""Paired private ARG heavy-only replay. Run with a fresh output directory."""

import json
import math
import subprocess
import sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext
from pathlib import Path
from statistics import median
from unittest.mock import patch

from dvbfixer.ffutils.dat import DatRecord
from scripts.chemical_reconstruction_geometry_comparison import authority
from scripts.chemical_reconstruction_shared_heavy import build
from scripts.pilot_arg_plane import offset
from scripts.probe_grid_strict import inventory, ownership, sha, xyz
from scripts.trial_arg_constraint import extended

MASKS = (("NH1",), ("NH2",), ("NH1", "NH2"), ("CZ",), ("CD",))
ARMS = ("shared", "extended")
LIMIT = 25


def save(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def masked(parent, site, names):
    atoms = inventory(parent)
    removed = {atoms[*site, n] for n in names}
    if any(line[17:20] != b"ARG" for line in removed):
        raise ValueError("wrong target")
    if any(line[76:78].strip() in (b"H", b"D") for line in atoms.values()):
        raise ValueError("expected heavy-only parent")
    serials = {int(line[6:11]) for line in removed}
    for line in parent.splitlines():
        if line.startswith(b"CONECT") and serials.intersection(map(int, line[6:].split())):
            raise ValueError("linked mask")
    return b"".join(line for line in parent.splitlines(True) if line not in removed)


def plan(grid, out):
    rows = []
    seen = set()
    for digest, entry in json.loads(grid.read_bytes()).items():
        case = entry["case"]
        target, = case["targets"]
        if target["res"] != "ARG" or case["flags"] or case["parent_sha"] in seen:
            continue
        parent = Path(case["parent"]).read_bytes()
        if sha(parent) != case["parent_sha"] or sha(Path(case["input"]).read_bytes()) != digest:
            raise ValueError("changed panel")
        site = target["site"]
        if masked(parent, site, target["names"]) != Path(case["input"]).read_bytes():
            raise ValueError("different panel masking")
        seen.add(case["parent_sha"])
        for names in MASKS:
            data = masked(parent, site, names)
            for arm in ARMS:
                folder = out / case["label"] / "+".join(names) / arm
                folder.mkdir(parents=True)
                (folder / "snapshot.pdb").write_bytes(data)
                save(folder / "mask.json", [dict(site=site, residue="ARG", state="ARG", atoms=names)])
                rows.append(dict(label=case["label"], parent=case["parent"],
                                 parent_sha=case["parent_sha"], site=site, names=names,
                                 arm=arm, folder=str(folder), snapshot_sha=sha(data)))
        if len(seen) == 5:
            return rows
    raise ValueError("insufficient parents")


def worker(folder):
    cls = type(authority("ARG", "ARG", "A", "1", ""))
    context = patch.object(cls, "constraints", extended(cls.constraints)) \
        if folder.name == "extended" else nullcontext()
    with context:
        try:
            evidence = build(folder)
        except ValueError as exc:
            return dict(status="refused", reason=str(exc))
    return dict(status="accepted", evidence=evidence)


def run(row):
    folder = Path(row["folder"])
    with (folder / "log").open("wb") as log:
        try:
            subprocess.run([sys.executable, __file__, "--worker", str(folder)],
                           stdout=log, stderr=subprocess.STDOUT, timeout=LIMIT, check=True)
        except subprocess.TimeoutExpired:
            return dict(row, status="timeout", seconds=LIMIT)
        except subprocess.CalledProcessError:
            return dict(row, status="error")
    return dict(row, **json.loads((folder / "decision.json").read_bytes()))


def audit(snapshot, candidate, record, expected):
    before, after = inventory(snapshot), inventory(candidate)
    if after.keys() - before.keys() != expected or any(
        after.get(k) != line for k, line in before.items()
    ):
        raise ValueError("changed observation or mask")
    if record.added_keys() != expected or not ownership(candidate, record):
        raise ValueError("incorrect .dat ownership")
    return after


def score(row):
    folder = Path(row["folder"])
    snapshot = (folder / "snapshot.pdb").read_bytes()
    parent = Path(row["parent"]).read_bytes()
    if sha(snapshot) != row["snapshot_sha"] or sha(parent) != row["parent_sha"]:
        raise ValueError("changed inputs")
    site = row["site"]
    expected = {(*site, n) for n in row["names"]}
    after = audit(snapshot, (folder / "candidate.pdb").read_bytes(),
                  DatRecord.load(folder / "candidate.dat"), expected)
    original = inventory(parent)
    distances = [math.dist(xyz(original[k]), xyz(after[k])) for k in expected]
    if len(expected) == 2:
        # Post-selection diagnostic only; keep exact-name RMSD as the primary score.
        a, b = sorted(expected)
        row["swapped_rmsd"] = math.sqrt(sum(
            math.dist(xyz(original[i]), xyz(after[j])) ** 2 for i, j in ((a, b), (b, a))
        ) / 2)

    def plane(atoms):
        return offset({n: xyz(atoms[*site, n]) for n in ("CD", "NE", "CZ", "NH1", "NH2")})

    row.update(rmsd=math.sqrt(sum(d*d for d in distances)/len(distances)),
               cd_offset=plane(after), parent_cd_offset=plane(original), observations_and_dat=True)


def summarize(results):
    summary = {}
    for mask in ("all", *("+".join(m) for m in MASKS)):
        rows = [r for r in results if mask == "all" or "+".join(r["names"]) == mask]
        accepted = {arm: {r["snapshot_sha"]: r for r in rows
                          if r["arm"] == arm and r["status"] == "accepted"} for arm in ARMS}
        paired = accepted["shared"].keys() & accepted["extended"].keys()
        table = summary[mask] = dict(paired=len(paired))
        for arm in ARMS:
            group = [r for r in rows if r["arm"] == arm]
            stats = table[arm] = dict(status=Counter(r["status"] for r in group))
            if mask == "NH1+NH2" and paired:
                pairs = [accepted[arm][k] for k in paired]
                stats["swap_lower"] = sum(r["swapped_rmsd"] < r["rmsd"] for r in pairs)
                stats["median_best_permutation"] = median(
                    min(r["swapped_rmsd"], r["rmsd"]) for r in pairs
                )
            if paired:
                for field in ("rmsd", "cd_offset", "parent_cd_offset"):
                    values = [accepted[arm][k][field] for k in paired]
                    stats[field] = dict(median=median(values), maximum=max(values))
    return summary


def main(out):
    out.mkdir()
    rows = plan(Path("tmp/rank-h-01/grid.json"), out)
    save(out / "plan.json", rows)
    with ThreadPoolExecutor(max_workers=5) as pool:
        results = list(pool.map(run, rows))
    save(out / "decisions.json", results)
    for row in results:
        if row["status"] == "accepted":
            score(row)
    save(out / "results.json", results)
    save(out / "summary.json", summarize(results))
    if any(r["status"] == "error" for r in results):
        raise RuntimeError("inspect worker logs")


if __name__ == "__main__":
    if sys.argv[1] == "--worker":
        directory = Path(sys.argv[2])
        save(directory / "decision.json", worker(directory))
    else:
        main(Path(sys.argv[1]))
