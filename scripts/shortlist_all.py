"""Replay the union of frozen CCD81 shortlists on the 34 retrospective masks."""

import json
import shutil
import sys
from pathlib import Path

from dvbfixer.ffutils.dat import DatRecord
from scripts import contact_all as control
from scripts import pilot_arg_crosscheck, pilot_arg_probe
from scripts import pilot_arg_readback as reader
from scripts import shortlist_trial as trial
from scripts.chemical_reconstruction_geometry_comparison import topology
from scripts.dec22_audit import reconcile
from scripts.joint_arg_relax import admitted
from scripts.light_arg_seed import panel
from scripts.trial_arg_combined import checked
from scripts.trial_summary import read
from scripts.trial_transfer import write

ROOT = Path("tmp/shortlist-all-01")
TRIAL = Path("tmp/shortlist-01")
SELECTION = "559b8f62e31f52a2746064b5bff05525850b36327f24c46eebfda41be404c7c1"
CONTACT = "05c39b3591a0c744f45ef00c356b0f80a430f556de8bb4a91d6f9481946b032e"


def positions(case, rows, fits):
    unique = {}
    for row in rows:
        i = row["index"]
        fit = fits[int(i)]["fit"]
        if (fit["index"], fit["output_sha"], ";".join(fit["issues"])) != (
            i,
            row["staged_sha"],
            row["issues"],
        ):
            raise ValueError("fit drift")
        unique[row["arm"], int(row["position"])] = i
    fifteen = [unique["fifteen", p] for p in range(1, 16)]
    ids = list(dict.fromkeys(fifteen + list(unique.values())))
    if len(set(fifteen)) != 15 or len(ids) > 17 or len(unique) != len(rows):
        raise ValueError("position coverage")
    poses, attempts = {}, []
    for pos, i in enumerate(ids, 1):
        fit = fits[int(i)]["fit"]
        if not fit["issues"]:
            poses[i] = fit["candidate"]
        attempts.append(
            dict(
                case=case["label"],
                source_sha=case["source_sha"],
                method=f"position{pos}",
                attempted=i,
                index=i if i in poses else "",
                issues=";".join(fit["issues"]),
                output_sha=fit["output_sha"],
            )
        )
    return poses, attempts


def plan():
    trial.verify(TRIAL, "selection.json", SELECTION)
    control.frozen(control.ROOT)
    grid = json.loads((control.ROOT / "grid.json").read_bytes())
    files = json.loads(checked(trial.FIT / "freeze.json", trial.FIT_SHA))["files"]
    rows = read(TRIAL / "attempts.csv")
    attempts = []
    if set(files) != grid.keys() or {r["source_sha"] for r in rows} != grid.keys():
        raise ValueError("coverage")
    for d, entry in grid.items():
        fits = json.loads(checked(trial.FIT / f"{d}.json", files[d]))
        entry["poses"], selected = positions(
            entry["case"], [r for r in rows if r["source_sha"] == d], fits
        )
        attempts.extend(selected)
    if len({a["output_sha"] for a in attempts if a["index"]}) != sum(
        bool(a["index"]) for a in attempts
    ):
        raise ValueError("duplicate admissible stage")
    return grid, attempts


def archives():
    result = {}
    for base, pin in [(control.ROOT, CONTACT), (control.OLD, control.ARCHIVE_SHA)]:
        checked(base / "report.csv", pin)
        for r in read(base / "report.csv"):
            if not r["pdb_sha"]:
                continue
            _, prev = result.setdefault(r["staged_sha"], (base, r))
            if any(prev[k] != r[k] for k in prev if k not in ("method", "shortlist")):
                raise ValueError("archive conflict")
    return result


def check_protocol(meta, a):
    cmd = meta["command"]
    src = Path(cmd[2])
    if src.parts[-3:] != (a["case"], a["index"], "input.pdb") or cmd != [
        "dvbfixer",
        "prepare",
        str(src),
        "-o",
        str(src.parent / "shared-heavy/prepared.pdb"),
        "--heavy-backend",
        "chemical-reconstruction",
        "--atom-naming",
        "standard",
        "--keep-water",
    ]:
        raise ValueError(f"protocol drift: {src}")


def reuse(root, attempts):
    archive = archives()
    copied = []
    for a in attempts:
        key = a["output_sha"]
        if not a["index"] or key not in archive:
            continue
        base, r = archive[key]
        if any(a[k] != r[k] for k in ("case", "source_sha", "index")):
            raise ValueError("archive identity")
        folder = base / a["case"] / a["index"]
        checked(folder / "input.pdb", key)
        path = folder / "shared-heavy/prepared.pdb"
        checked(path, r["pdb_sha"])
        checked(path.with_suffix(".dat"), r["dat_sha"])
        meta = json.loads(path.with_name("execution.json").read_bytes())
        check_protocol(meta, a)
        if meta["rc"] or path.with_name("platforms.json").exists():
            raise ValueError(f"protocol drift: {folder}")
        shutil.copytree(folder, root / a["case"] / a["index"])
        copied.append(
            dict(archive=str(base), staged_sha=key, pdb_sha=r["pdb_sha"], dat_sha=r["dat_sha"])
        )
    if sum(r["archive"] == str(control.ROOT) for r in copied) != 145:
        raise ValueError("control overlap")
    write(root / "reused.csv", copied)
    print("reused", len(copied), flush=True)


def methods(attempts):
    return list(dict.fromkeys(a["method"] for a in attempts))


def prepare(root):
    grid, attempts = plan()
    root.mkdir()
    with (root / "grid.json").open("x") as f:
        json.dump(grid, f, allow_nan=False)
    write(root / "attempts.csv", attempts)
    run(root)


def verified(root):
    grid, attempts = plan()
    if (
        json.loads((root / "grid.json").read_bytes()) != grid
        or read(root / "attempts.csv") != attempts
    ):
        raise ValueError("saved plan drift")
    return grid, attempts


def run(root):
    grid, attempts = verified(root)
    reuse(root, attempts)
    for method in methods(attempts):
        picks = {a["source_sha"]: a["index"] for a in attempts if a["method"] == method}
        write(
            root / f"{method}-choices.csv",
            [
                dict(case=g["case"]["label"], source_sha=d, index=picks.get(d, ""))
                for d, g in grid.items()
            ],
        )
    for method in methods(attempts)[5:] + methods(attempts)[:5]:
        print(method, flush=True)
        reader.run(root, method, root / f"{method}-choices.csv")
        topology.cache_clear()


def audit(root):
    _, attempts = verified(root)
    names = methods(attempts)
    for step, args in (
        (pilot_arg_probe.main, (panel.PROBE, [root / f"{m}.csv" for m in names])),
        (pilot_arg_crosscheck.main, (panel.PROBE,)),
        (reconcile, (names, root / "readback.csv")),
    ):
        print(step.__module__, flush=True)
        step(root, *args)
        topology.cache_clear()


def compact(grid, attempts, rows):
    expected = {(a["method"], a["source_sha"]): a for a in attempts}
    pending = {(m, d) for m in methods(attempts) for d in grid}
    result = []
    for r in rows:
        key = r["method"], r["source_sha"]
        if key not in pending:
            raise ValueError("unexpected readback")
        pending.remove(key)
        a = expected.get(key)
        if a is None:
            if r["index"] or r["staged_sha"] or r["pdb_sha"] or r["failed"] != "no proposal":
                raise ValueError("nonempty padding")
            continue
        control.match(r, a)
        if r["index"]:
            result.append(r)
    if pending:
        raise ValueError("incomplete readback")
    return result


def report(root):
    grid, attempts = verified(root)
    archive = archives()
    labels = {r["source_sha"]: r["panel"] for r in read(control.ROOT / "report.csv")}
    rows = compact(grid, attempts, read(root / "readback.csv"))
    controls = 0
    for r in rows:
        d = r["source_sha"]
        r["panel"] = labels[d]
        folder = root / r["case"] / r["index"]
        checked(folder / "input.pdb", r["staged_sha"])
        meta = json.loads((folder / "shared-heavy/execution.json").read_bytes())
        check_protocol(meta, r)
        if r["staged_sha"] in archive:
            base, prev = archive[r["staged_sha"]]
            if any(r[k] != prev[k] for k in r if k != "method"):
                raise ValueError("archived readback drift")
            controls += base == control.ROOT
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
    if controls != 145:
        raise ValueError("control coverage")
    write(root / "report.csv", rows)
    print("controls", controls, control.counts(rows), panel.sha((root / "report.csv").read_bytes()))


if __name__ == "__main__":
    for step in sys.argv[1:]:
        {"prepare": prepare, "run": run, "audit": audit, "report": report}[step](ROOT)
