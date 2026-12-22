"""CCD81 factorial experiment: initial crystal screening and radial contact ranking."""

import itertools
import json
import math
import shutil
import sys
from pathlib import Path

import numpy as np

from dvbfixer.ffutils.dat import DatRecord
from scripts import light_arg_seed as seed
from scripts import pilot_arg_crosscheck, pilot_arg_probe, pilot_arg_readback
from scripts.chemical_reconstruction_geometry_comparison import topology
from scripts.dec22_audit import reconcile
from scripts.joint_arg_fit import save
from scripts.joint_arg_relax import admitted
from scripts.light_arg_seed import light, panel, staged_bytes, validate_frame
from scripts.pilot_contacts import EDGES, atoms, features
from scripts.probe_arg_coverage import clear_indices
from scripts.trial_arg_combined import TRAIN, TRAIN_SHA, checked
from scripts.trial_summary import read
from scripts.trial_transfer import write

ARMS = ("steric", "screen", "radial", "both", "shortlist", "final")
RULE = """Reuse only 18+10+6 masked sources. Independently build CCD81 as before.
Factorial: initial self-inclusive crystal clearance off/on; frozen radial term off/on.
Top five by initial radial - 4*unrounded steric; radial on PDB-rounded heavy points.
Use original CCD index to break ties. Refine each unique selected start once.
All arms require final heavy and crystal gates. Choose highest INITIAL radial
minus 4*final objective among passing starts, ties by shortlist order.
Do not replace missing or failed starts. No final Probe or parent in selection.
Primary comparison both vs steric, full symmetric hits after analytical H.
Secondary screen and radial, quality, losses, mutual broad errors and exact hits.
With screening on, isolate radial in shortlist only and final choice only.
Preparations identical by staged bytes share results. Retrospective only."""


def masks():
    for folder, count in (("light-seed-history-01", 28), ("light-seed-01", 6)):
        base = Path("tmp") / folder
        manifest = json.loads((base / "freeze.json").read_bytes())
        grid = json.loads(checked(base / "grid.json", manifest["grid.json"]))
        if len(grid) != count:
            raise ValueError("panel size")
        for d, entry in grid.items():
            case = entry["case"]
            (target,) = case["targets"]
            if (
                d != case["source_sha"]
                or sorted(target["names"]) != light.NAMES
                or target["res"] != "ARG"
            ):
                raise ValueError("wrong mask")
            yield case, checked(case["input"], d), tuple(target["site"])


def pool(source, site, case, weights):
    validate_frame(source)
    data = staged_bytes(case, source, seed.seed(source, site))
    frame, cuts, fixed, _, target = light.environment(data, site)
    phase = seed.angles(frame | {"N": target["N"].position})
    transform, score, _ = light.objective(frame, cuts, fixed)
    rows = []
    for i, chi in enumerate(itertools.product((-60, 60, 180), repeat=4)):
        p = transform(np.r_[np.deg2rad(chi - phase), np.zeros(6)])[0]
        rows.append(
            dict(
                index=str(i),
                chi=chi,
                initial=score(p, np.zeros(10))[0],
                points=p[:6].round(3).tolist(),
            )
        )
    points = np.array([r["points"] for r in rows])
    clear = set(clear_indices(source, points, panel.inventory(data), site))
    values = (features(points, atoms(source), site) * weights).sum(axis=(1, 2, 3))
    for i, r in enumerate(rows):
        r.update(clear=i in clear, radial=float(values[i]))
    return rows


def rank(rows, arm):
    if arm not in ARMS or any(not math.isfinite(r[k]) for r in rows for k in ("initial", "radial")):
        raise ValueError("invalid ranking")
    eligible = [r for r in rows if r["clear"] or arm in ("steric", "radial")]

    def key(r):
        radial = r["radial"] if arm in ("radial", "both", "shortlist") else 0
        return 4 * r["initial"] - radial, int(r["index"])

    return [r["index"] for r in sorted(eligible, key=key)[:5]]


def select(ids, attempts, arm):
    def value(a):
        return (a["radial"] if arm in ("radial", "both", "final") else 0) - 4 * a["after"]

    return max(
        (i for i in ids if not attempts[i]["issues"]), key=lambda i: value(attempts[i]), default=""
    )


def freeze(root):
    root.mkdir()
    training = json.loads(checked(TRAIN, TRAIN_SHA))
    if training["edges"] != EDGES:
        raise ValueError("radial bins")
    weights = np.array(training["weights"])
    files = [Path(__file__), Path(light.__file__), Path(panel.__file__), Path(seed.__file__), TRAIN]
    save(
        root / "rule.json",
        dict(rule=RULE, hashes={str(p): panel.sha(p.read_bytes()) for p in files}),
    )
    grid, trace = {}, {}
    picks = {arm: [] for arm in ARMS}
    for case, source, site in masks():
        d = case["source_sha"]
        blind = dict(targets=case["targets"], source_sha=d)
        rows = pool(source, site, blind, weights)
        lists = {arm: rank(rows, arm) for arm in ARMS}
        folder = root / "starts" / d
        folder.mkdir(parents=True)
        attempts = {}
        for i in sorted(set().union(*lists.values()), key=int):
            row = rows[int(i)]
            pose = dict(zip(light.NAMES, row["points"], strict=True))
            path = folder / f"{i}.pdb"
            path.write_bytes(staged_bytes(blind, source, pose))
            start = dict(index=i, radial=row["radial"])
            attempts[i] = panel.step(blind, source, start, path)
        topology.cache_clear()
        winners = {arm: select(ids, attempts, arm) for arm, ids in lists.items()}
        poses = {}
        for arm, i in winners.items():
            picks[arm].append(dict(case=case["label"], source_sha=d, index=i))
            if i:
                poses[i] = attempts[i]["candidate"]
        grid[d] = dict(case=case, poses=poses)
        trace[d] = dict(rows=rows, lists=lists, attempts=attempts, winners=winners)
    if len(grid) != 34:
        raise ValueError("duplicate masks")
    save(root / "trace.json", trace)
    save(root / "grid.json", grid)
    for arm, choices in picks.items():
        write(root / f"{arm}-choices.csv", choices)
    files = ["rule.json", "grid.json", "trace.json", *(f"{a}-choices.csv" for a in ARMS)]
    save(root / "freeze.json", {f: panel.sha((root / f).read_bytes()) for f in files})


def verify(root):
    for f, h in json.loads((root / "freeze.json").read_bytes()).items():
        checked(root / f, h)
    for f, h in json.loads((root / "rule.json").read_bytes())["hashes"].items():
        checked(f, h)
    return json.loads((root / "trace.json").read_bytes())


def replay(root):
    trace = verify(root)
    prior = read(Path("docs/research/arg-light-seed-2026-12-22.csv"))
    if len(prior) != 34 or {r["source_sha"] for r in prior} != trace.keys():
        raise ValueError("missing baseline")
    for r in prior:
        d, i = r["source_sha"], r["index"]
        t = trace[d]
        base = Path("tmp") / ("light-seed-01" if r["panel"] == "six" else "light-seed-history-01")
        if t["winners"]["steric"] != i or t["lists"]["steric"] != [
            a.split(":")[0] for a in r["attempts"].split(";")
        ]:
            raise ValueError("baseline selection drift")
        if not i:
            continue
        if t["attempts"][i]["output_sha"] != r["staged_sha"]:
            raise ValueError("baseline coordinate drift")
        folder = base / r["case"] / i
        checked(folder / "input.pdb", r["staged_sha"])
        for ext in ("pdb", "dat"):
            checked(folder / "shared-heavy" / f"prepared.{ext}", r[f"{ext}_sha"])
        shutil.copytree(folder, root / r["case"] / i)
    for arm in ARMS:
        pilot_arg_readback.run(root, arm, root / f"{arm}-choices.csv")
    pilot_arg_probe.main(root, panel.PROBE, [root / f"{a}.csv" for a in ARMS])
    pilot_arg_crosscheck.main(root, panel.PROBE)
    reconcile(root, ARMS, root / "readback.csv")


def report(root, out):
    trace = verify(root)
    cases = json.loads((root / "grid.json").read_bytes())
    old = {r["source_sha"]: r for r in read(Path("docs/research/arg-light-seed-2026-12-22.csv"))}
    rows = read(root / "readback.csv")
    seen = {}
    if len(rows) != 34 * len(ARMS) or {(r["source_sha"], r["method"]) for r in rows} != set(
        itertools.product(trace, ARMS)
    ):
        raise ValueError("coverage")
    for r in rows:
        d, i, arm = r["source_sha"], r["index"], r["method"]
        t = trace[d]
        ids = t["lists"][arm]
        attempts = t["attempts"]
        if ids != rank(t["rows"], arm) or i != select(ids, attempts, arm):
            raise ValueError("changed choice")
        r.update(
            panel=old[d]["panel"],
            clear=sum(a["clear"] for a in t["rows"]),
            shortlist=";".join(f"{k}:{','.join(attempts[k]['issues']) or 'pass'}" for k in ids),
        )
        if not i:
            continue
        if r["staged_sha"] != attempts[i]["output_sha"]:
            raise ValueError("stage mismatch")
        signature = (r.get("pdb_sha"), r.get("dat_sha"))
        if seen.setdefault(r["staged_sha"], signature) != signature:
            raise ValueError("identical stage diverged")
        if not r.get("pdb_sha"):
            continue
        if arm == "steric" and any(
            r[k] != old[d][k]
            for k in (
                "pdb_sha",
                "dat_sha",
                "after_sha",
                "sym_rmsd",
                "after_failed",
                "after_site",
                "after_wide",
            )
        ):
            raise ValueError("changed control")
        c = cases[d]["case"]
        p = root / "analytical" / r["pdb_sha"] / "prepared.pdb"
        checked(p.with_suffix(".dat"), r["dat_sha"])
        admitted(
            checked(p, r["after_sha"]),
            checked(c["input"], d),
            c["targets"][0],
            DatRecord.load(p.with_suffix(".dat")),
        )
    write(out, rows)


if __name__ == "__main__":
    mode, *args = sys.argv[1:]
    {"freeze": freeze, "replay": replay, "report": report}[mode](*map(Path, args))
