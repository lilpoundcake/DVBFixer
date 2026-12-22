"""Diagnostic replay of frozen radial starts. Run freeze, prepare, audit, then report."""

import json
import math
import shutil
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from dvbfixer.ffutils.dat import DatRecord
from scripts import pilot_arg_crosscheck, pilot_arg_probe, pilot_arg_readback
from scripts.chemical_reconstruction_geometry_comparison import topology
from scripts.dec22_audit import verify
from scripts.dec22_transfer import verify_freeze
from scripts.probe_crystal_colony import stage
from scripts.probe_grid_strict import inventory, ownership, sha, verify_stage
from scripts.probe_shared_heavy_panel import execute
from scripts.trial_arg_combined import checked
from scripts.trial_summary import read
from scripts.trial_transfer import write

OLD = Path("tmp/exposure-run-01")
ROOT = Path("tmp/joint-starts-01")
PROBE = Path.home() / "claude/dvbfixer/.artifacts/probe-xtb/probe-source/probe"


def starts(panel, trace, choice):
    case = panel["case"]
    attempts = trace["attempts"]
    if (trace["case"], trace["source_sha"]) != (case["label"], case["source_sha"]):
        raise ValueError("case drift")
    if len(attempts) != 5 or len({a["index"] for a in attempts}) != 5:
        raise ValueError("expected five distinct starts")
    for rank, a in enumerate(attempts, 1):
        selected = a["index"] == trace["index"]
        valid = not a.get("refusal") and not a["issues"]
        if valid != ("score" in a) or (valid and not math.isfinite(a["score"])):
            raise ValueError("ambiguous refinement")
        if selected and (not valid or a["candidate"] != panel["poses"][choice]):
            raise ValueError("selection drift")
        yield dict(
            case=trace["case"],
            source_sha=trace["source_sha"],
            method=f"radial_{rank}",
            start=a["index"],
            selected=int(selected),
            index=f"r{rank}" if valid else "",
            refusal=a.get("refusal", ""),
            issues=";".join(a["issues"]),
        )


def freeze():
    verify_freeze(OLD)
    grid = json.loads((OLD / "grid.json").read_bytes())
    logs = [t for t in json.loads((OLD / "trace.json").read_bytes()) if t["method"] == "radial"]
    choices = {
        r["source_sha"]: r["index"]
        for r in read(OLD / "choices.csv")
        if r["method"] == "radial_five"
    }
    if len(grid) != 6 or len(logs) != 6 or {t["source_sha"] for t in logs} != grid.keys():
        raise ValueError("incomplete panel")
    ROOT.mkdir()
    rows = []
    panels = {}
    for t in logs:
        d = t["source_sha"]
        case = grid[d]["case"]
        source = checked(case["input"], d)
        poses = {}
        panels[d] = dict(case=case, poses=poses)
        group = list(starts(grid[d], t, choices[d]))
        if sum(r["selected"] for r in group) != 1:
            raise ValueError("missing frozen selection")
        for r, a in zip(group, t["attempts"], strict=True):
            rows.append(r)
            if i := r["index"]:
                poses[i] = a["candidate"]
                path = stage(case, source, poses[i], ROOT / r["case"] / i)
                verify_stage(case, source, poses[i], path.read_bytes())
                r.update(
                    staged_sha=sha(path.read_bytes()),
                    metadata_sha=sha(path.with_suffix(".dat").read_bytes()),
                )
    write(ROOT / "choices.csv", rows)
    (ROOT / "grid.json").write_text(json.dumps(panels, allow_nan=False))
    shutil.copyfile(OLD / "trace.json", ROOT / "trace.json")
    files = ("grid.json", "choices.csv", "trace.json")
    (ROOT / "freeze.json").write_text(json.dumps({f: sha((ROOT / f).read_bytes()) for f in files}))


def prepare():
    verify_freeze(ROOT)
    panels = json.loads((ROOT / "grid.json").read_bytes())
    cache = {}
    for old in read(OLD / "analytical/paired.csv"):
        if old.get("staged_sha"):
            cache.setdefault(old["staged_sha"], old)
    tasks, records, seen = [], [], {}
    for r in read(ROOT / "choices.csv"):
        if not r["index"]:
            continue
        folder = ROOT / r["case"] / r["index"]
        digest = r["staged_sha"]
        checked(folder / "input.pdb", digest)
        checked(folder / "input.dat", r["metadata_sha"])
        dest = folder / "shared-heavy"
        origin = "fresh"
        if digest in seen:
            previous = seen[digest]
            checked(previous / "input.dat", r["metadata_sha"])
            dest.symlink_to((previous / "shared-heavy").resolve(), target_is_directory=True)
            origin = str(previous)
        elif digest in cache:
            old = cache[digest]
            previous = OLD / old["case"] / old["index"]
            checked(previous / "input.pdb", digest)
            checked(previous / "input.dat", r["metadata_sha"])
            for ext in ("pdb", "dat"):
                checked(previous / f"shared-heavy/prepared.{ext}", old[ext + "_sha"])
            shutil.copytree(previous / "shared-heavy", dest)
            origin = str(previous)
        else:
            case = panels[r["source_sha"]]["case"]
            tasks.append(dict(input=str((folder / "input.pdb").resolve()), targets=case["targets"]))
        seen.setdefault(digest, folder)
        records.append(dict(r, origin=origin))
    write(ROOT / "cache.csv", records)
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(execute, tasks))


def audit():
    verify_freeze(ROOT)
    rows = [r for r in read(ROOT / "choices.csv") if r["index"]]
    tables = []
    for method in dict.fromkeys(r["method"] for r in rows):
        picks = ROOT / f"{method}-picks.csv"
        write(picks, [r for r in rows if r["method"] == method])
        pilot_arg_readback.run(ROOT, method, picks)
        tables.append(ROOT / f"{method}.csv")
    pilot_arg_probe.main(ROOT, PROBE, tables)
    pilot_arg_crosscheck.main(ROOT, PROBE)


def outcomes(r):
    hit = float(r["sym_rmsd"]) <= 1
    before = not r["failed"] and int(r["before_site"]) == 1 and not int(r["wide"])
    after = not r["after_failed"] and int(r["after_site"]) == 1 and not int(r["after_wide"])
    return dict(
        hit=int(hit),
        before=int(before),
        after=int(after),
        full=int(hit and after),
        hit_only=int(hit and not after),
        clean_only=int(after and not hit),
        gained=int(after and not before),
        lost=int(before and not after),
    )


def summary(rows):
    (selected,) = [r for r in rows if int(r["selected"])]
    return dict(
        case=selected["case"],
        starts=len(rows),
        published=sum(bool(r.get("pdb_sha")) for r in rows),
        selected=selected["start"],
        selected_full=selected.get("full", 0),
        **{
            k: sum(r.get(k, 0) for r in rows)
            for k in ("hit", "before", "after", "full", "hit_only", "clean_only", "gained", "lost")
        },
    )


def report():
    verify_freeze(ROOT)
    panels = json.loads((ROOT / "grid.json").read_bytes())
    paired = read(ROOT / "analytical/paired.csv")
    index = {(r["source_sha"], r["method"]): r for r in paired}
    if len(index) != len(paired):
        raise ValueError("duplicate readback")
    rows = []
    for r in read(ROOT / "choices.csv"):
        rows.append(r)
        if not r["index"]:
            continue
        d = r["source_sha"]
        case = panels[d]["case"]
        base = ROOT / r["case"] / r["index"]
        checked(base / "input.pdb", r["staged_sha"])
        checked(base / "input.dat", r["metadata_sha"])
        path = base / "shared-heavy/prepared.pdb"
        rc = json.loads(path.with_name("execution.json").read_bytes())["rc"]
        if rc or not path.exists():
            r["failed"] = "unpublished"
            continue
        pair = index.pop((d, r["method"]))
        if any(pair[k] != r[k] for k in ("case", "index", "staged_sha")):
            raise ValueError("stage mismatch")
        r.update(pair)
        r.update(verify(ROOT, r, case))
        after = ROOT / "analytical" / r["pdb_sha"] / "prepared.pdb"
        source = inventory(checked(case["input"], d))
        record = DatRecord.load(path.with_suffix(".dat"))
        r["ownership"] = all(
            ownership(p.read_bytes(), record)
            and record.added_keys() == inventory(p.read_bytes()).keys() - source.keys()
            for p in (path, after)
        )
        r["same_graph"] = topology(str(path))[1:] == topology(str(after))[1:]
        if not all(
            r[k] for k in ("observed", "observed_edges", "full_edges", "ownership", "same_graph")
        ):
            raise ValueError(f"ownership or graph drift: {r['case']} {r['index']}")
        r.update(outcomes(r))
    if index:
        raise ValueError("unaccounted readback")
    table = [summary([r for r in rows if r["source_sha"] == d and r["index"]]) for d in panels]
    write(ROOT / "audit.csv", rows)
    write(ROOT / "summary.csv", table)


if __name__ == "__main__":
    {"freeze": freeze, "prepare": prepare, "audit": audit, "report": report}[sys.argv[1]]()
