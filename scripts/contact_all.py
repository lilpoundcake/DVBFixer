"""Audit all five frozen final positions on the 34 historical CCD81 masks."""

import json
import shutil
import sys
from pathlib import Path

from dvbfixer.ffutils.dat import DatRecord
from scripts import ccd_rank, pilot_arg_crosscheck, pilot_arg_probe, pilot_arg_readback
from scripts.ccd_pairs import hit, quality
from scripts.chemical_reconstruction_geometry_comparison import topology
from scripts.dec22_audit import reconcile
from scripts.joint_arg_relax import admitted
from scripts.light_arg_seed import panel
from scripts.trial_arg_combined import checked
from scripts.trial_summary import read
from scripts.trial_transfer import write

OLD = Path("tmp/ccd-rank-01")
ROOT = Path("tmp/contact-all-01")
METHODS = tuple(f"position{i}" for i in range(1, 6))
ARCHIVE_SHA = "234af4f54e0a4b86f20565a3965e74e8dd0737a111a34cf9335013fd1fdbd027"
FREEZE_SHA = "8ec40af225537941d937ec6485ce802d772923d1ac6850d40cae40d278edb9ee"


def positions(case, trace):
    ids = trace["lists"]["final"]
    if len(set(ids)) != 5 or ids != ccd_rank.rank(trace["rows"], "final"):
        raise ValueError("shortlist drift")
    poses, rows = {}, []
    for method, i in zip(METHODS, ids, strict=True):
        a = trace["attempts"][i]
        if a["index"] != i:
            raise ValueError("attempt identity")
        if not a["issues"]:
            poses[i] = a["candidate"]
        rows.append(
            dict(
                case=case["label"],
                source_sha=case["source_sha"],
                method=method,
                attempted=i,
                index=i if i in poses else "",
                issues=";".join(a["issues"]),
                output_sha=a["output_sha"],
            )
        )
    return poses, rows


def freeze(root):
    trace = ccd_rank.verify(OLD)
    grid = json.loads((OLD / "grid.json").read_bytes())
    if len(grid) != 34 or grid.keys() != trace.keys():
        raise ValueError("mask coverage")
    rows = []
    for d, entry in grid.items():
        case = entry["case"]
        if case["source_sha"] != d:
            raise ValueError("mask identity")
        entry["poses"], attempts = positions(case, trace[d])
        rows.extend(attempts)
    if len({r["output_sha"] for r in rows if r["index"]}) != 145:
        raise ValueError("unexpected admissible stages")
    root.mkdir()
    (root / "grid.json").write_text(json.dumps(grid, allow_nan=False))
    write(root / "attempts.csv", rows)
    for method in METHODS:
        picks = [
            {k: r[k] for k in ("case", "source_sha", "index")}
            for r in rows
            if r["method"] == method
        ]
        list(pilot_arg_readback.selections(grid, picks))
        write(root / f"{method}-choices.csv", picks)
    hashes = {p.name: panel.sha(p.read_bytes()) for p in sorted(root.iterdir())}
    (root / "freeze.json").write_text(json.dumps(hashes, indent=2))


def frozen(root):
    hashes = json.loads(checked(root / "freeze.json", FREEZE_SHA))
    for name in ("grid.json", "attempts.csv", *(f"{m}-choices.csv" for m in METHODS)):
        checked(root / name, hashes[name])
    return read(root / "attempts.csv")


def reuse(root):
    attempts = frozen(root)
    checked(OLD / "report.csv", ARCHIVE_SHA)
    archive = {}
    for r in read(OLD / "report.csv"):
        if not r["pdb_sha"]:
            continue
        key = r["staged_sha"]
        signature = tuple(r[k] for k in ("case", "source_sha", "index", "pdb_sha", "dat_sha"))
        if archive.setdefault(key, signature) != signature:
            raise ValueError("ambiguous archive")
    if len(archive) != 58:
        raise ValueError("archive size")
    copied = []
    for a in attempts:
        key = a["output_sha"]
        if not a["index"] or key not in archive:
            continue
        case, d, i, pdb, dat = archive[key]
        if (case, d, i) != (a["case"], a["source_sha"], a["index"]):
            raise ValueError("archive identity")
        folder = OLD / case / i
        checked(folder / "input.pdb", key)
        checked(folder / "shared-heavy/prepared.pdb", pdb)
        checked(folder / "shared-heavy/prepared.dat", dat)
        shutil.copytree(folder, root / case / i)
        copied.append(dict(staged_sha=key, pdb_sha=pdb, dat_sha=dat))
    if len(copied) != 52:
        raise ValueError("archive overlap")
    write(root / "reused.csv", copied)


def prepare(root):
    reuse(root)
    for method in METHODS:
        print(method, flush=True)
        pilot_arg_readback.run(root, method, root / f"{method}-choices.csv")
        topology.cache_clear()


def audit(root):
    frozen(root)
    probe = panel.PROBE
    pilot_arg_probe.main(root, probe, [root / f"{m}.csv" for m in METHODS])
    topology.cache_clear()
    pilot_arg_crosscheck.main(root, probe)
    topology.cache_clear()
    reconcile(root, METHODS, root / "readback.csv")


def counts(rows):
    return dict(
        masks=len({r["source_sha"] for r in rows}),
        attempts=len(rows),
        refused=sum(not r["index"] for r in rows),
        admissible=sum(bool(r["index"]) for r in rows),
        published=sum(bool(r["pdb_sha"]) for r in rows),
        quality=sum(map(quality, rows)),
        full=sum(map(hit, rows)),
        masks_quality=len({r["source_sha"] for r in rows if quality(r)}),
        masks_full=len({r["source_sha"] for r in rows if hit(r)}),
    )


def match(r, a):
    if any(r[k] != a[k] for k in ("case", "source_sha", "method", "index")):
        raise ValueError("selection drift")
    if a["issues"]:
        if r["index"] or r["failed"] != "no proposal" or r["pdb_sha"] or r["staged_sha"]:
            raise ValueError("refusal drift")
    elif not r["index"] or r["staged_sha"] != a["output_sha"]:
        raise ValueError("stage drift")


def report(root):
    attempts = {(a["method"], a["source_sha"]): a for a in frozen(root)}
    checked(OLD / "report.csv", ARCHIVE_SHA)
    archive = read(OLD / "report.csv")
    labels = {r["source_sha"]: r["panel"] for r in archive}
    old = {r["staged_sha"]: r for r in archive if r["pdb_sha"]}
    grid = json.loads((root / "grid.json").read_bytes())
    rows = read(root / "readback.csv")
    outcomes = []
    reused = 0
    for r in rows:
        d = r["source_sha"]
        a = attempts.pop((r["method"], d))
        match(r, a)
        r["panel"] = labels[d]
        if r["staged_sha"] in old:
            prev = old[r["staged_sha"]]
            if any(r[k] != prev[k] for k in r if k != "method"):
                raise ValueError("archived readback drift")
            reused += 1
        if r["pdb_sha"]:
            case = grid[d]["case"]
            path = root / "analytical" / r["pdb_sha"] / "prepared.pdb"
            dat = path.with_suffix(".dat")
            checked(dat, r["dat_sha"])
            admitted(
                checked(path, r["after_sha"]),
                checked(case["input"], d),
                case["targets"][0],
                DatRecord.load(dat),
            )
        outcomes.append(
            dict(
                a,
                panel=r["panel"],
                failed=r["failed"],
                after_failed=r["after_failed"],
                quality=quality(r),
                full=hit(r),
            )
        )
    if attempts or len(rows) != 170 or reused != 52:
        raise ValueError("incomplete readback")
    summary = []
    for label, size in (("all", 34), ("development", 18), ("transfer", 10), ("six", 6)):
        stats = counts([r for r in rows if label in ("all", r["panel"])])
        if stats["masks"] != size or stats["attempts"] != size * 5:
            raise ValueError("panel coverage")
        summary.append(dict(panel=label, **stats))
    write(root / "outcomes.csv", outcomes)
    write(root / "summary.csv", summary)
    write(root / "report.csv", rows)
    print((root / "summary.csv").read_text())


if __name__ == "__main__":
    for step in sys.argv[1:]:
        {"freeze": freeze, "prepare": prepare, "audit": audit, "report": report}[step](ROOT)
