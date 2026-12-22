"""Private CPU replication of sealed refined_bonus choices against CPU final."""

import json
import math
import shutil
import statistics
import sys
from pathlib import Path

from scripts import cis_trial as trial
from scripts.ccd_pairs import FLAGGED, RELATED
from scripts.contact_rank import PIN
from scripts.probe_crystal_colony import stage
from scripts.probe_grid_strict import sha
from scripts.trial_arg_combined import checked
from scripts.trial_summary import read
from scripts.trial_transfer import write

ROOT = Path("tmp/cis-contact-01")
BASE = Path("tmp/cis-trial-01")
SEALED = Path("tmp/contact-rank-01/sealed-winners.csv")
WINNERS = "b6b9d693f859461590b9a348b4a1bfac46ff13858971d494360526c86f558566"
FINAL = "3bc64ea276cae3a8555ad91ad257cde01b879669c0815225a56d50791fe0e484"
FREEZE = "f768e9ba81d016e209cd73b3a2d41d14cad617b5e2ab37fec87f294f2cad7362"
RULE = """Sealed refined_bonus versus CPU final, 34 reused masks. No reselection.
Reuse exactly 25 unchanged SHA-verified CPU pairs. Prepare both variants
of each of nine changed stages with the same CPU worker, seed and flags.
Rebuild analytical H and rerun expanded Probe for all 68. Compare within
naming convention and within ranking. Keep failures in denominators.
Retrospective; automatic H archive excluded. No new deposits."""


def verify_inputs():
    checked(SEALED, WINNERS)
    checked(BASE / "freeze.json", FREEZE)
    trial.verify(BASE)
    checked(BASE / "readback.csv", FINAL)


def freeze():
    verify_inputs()
    checked(trial.OLD / "freeze.json", PIN)
    trace = trial.ccd_rank.verify(trial.OLD)
    grid = json.loads((BASE / "grid.json").read_bytes())
    old = {r["source_sha"]: r for r in read(BASE / "decisions.csv")}
    rows = [r for r in read(SEALED) if r["arm"] == "refined_bonus"]
    if len(rows) != 34 or {r["source_sha"] for r in rows} != grid.keys():
        raise ValueError("coverage")
    ROOT.mkdir()
    decisions = []
    for r in rows:
        d, i, digest = r["source_sha"], r["index"], r["staged_sha"]
        t = trace[d]
        candidate = t["attempts"][i]
        if (
            i not in t["lists"]["final"]
            or candidate["issues"]
            or candidate["output_sha"] != digest
            or t["winners"]["final"] != old[d]["winner"]
        ):
            raise ValueError("unverified winner")
        case = grid[d]["case"]
        pose = candidate["candidate"]
        folder = ROOT / "masks" / d
        stage(case, checked(case["input"], d), pose, folder)
        new, swap, result = trial.normalize(case, pose, folder, digest)
        poses = dict(control=pose, cis=new)
        reuse = i == old[d]["winner"]
        hashes = dict(control=digest, cis=result)
        if any((v == old[d][k]) != reuse for k, v in hashes.items()):
            raise ValueError("inconsistent reuse")
        if reuse and poses != grid[d]["poses"]:
            raise ValueError("changed coordinates")
        grid[d]["poses"] = poses
        decisions.append(
            dict(
                case=case["label"],
                source_sha=d,
                winner=i,
                final=old[d]["winner"],
                swap=swap,
                reuse=reuse,
                control=digest,
                cis=result,
            )
        )
    if sum(r["reuse"] for r in decisions) != 25:
        raise ValueError("unexpected switch count")
    write(ROOT / "decisions.csv", decisions)
    for a in trial.ARMS:
        write(
            ROOT / f"{a}-choices.csv",
            [dict(case=r["case"], source_sha=r["source_sha"], index=a) for r in decisions],
        )
    (ROOT / "grid.json").write_text(json.dumps(grid))
    (ROOT / "protocol.txt").write_text(RULE + "\n" + WINNERS + "\n" + trial.RULE.partition("\n")[2])
    hashes = {p.name: sha(p.read_bytes()) for p in ROOT.iterdir() if p.is_file()}
    (ROOT / "freeze.json").write_text(json.dumps(hashes))


def cpu(base, r, decision):
    path = trial.path_for(base, r)
    a = r["method"]
    if r["index"] != a or r["case"] != decision["case"] or r["staged_sha"] != decision[a]:
        raise ValueError("wrong stage")
    checked(path.parents[1] / "input.pdb", decision[a])
    run = json.loads((path.parent / "execution.json").read_bytes())
    worker = trial.dec22_cpu
    if run["seed"] != worker.SEED or run["command"][-len(worker.FLAGS) :] != worker.FLAGS:
        raise ValueError("CPU protocol drift")
    if r.get("pdb_sha"):
        platforms = json.loads((path.parent / "platforms.json").read_bytes())
        if run["rc"] or not platforms or any(p != ["CPU", "1"] for p in platforms):
            raise ValueError("CPU execution drift")
        checked(path, r["pdb_sha"])
        checked(path.with_suffix(".dat"), r["dat_sha"])
    elif not run["rc"]:
        raise ValueError("missing output")
    return path.parents[1]


def records(base):
    rows = read(base / "readback.csv")
    keyed = {(r["source_sha"], r["method"]): r for r in rows}
    if len(rows) != 68 or len(keyed) != 68:
        raise ValueError("incomplete CPU readback")
    return keyed


def replay():
    verify_inputs()
    trial.verify(ROOT)
    old = records(BASE)
    for decision in read(ROOT / "decisions.csv"):
        for a in trial.ARMS:
            dest = ROOT / decision["case"] / a
            if dest.exists():
                raise ValueError("already staged")
            if decision["reuse"] == "True":
                src = cpu(BASE, old[decision["source_sha"], a], decision)
                shutil.copytree(src, dest)
    trial.replay(ROOT)


def compare(left, right):
    if left.keys() != right.keys():
        raise ValueError("unpaired results")
    summary = {}
    for k in ("broad", "quality", "sym_hit", "exact_hit"):
        for field in (k, "initial_" + k):
            before, after = ({c for c, r in group.items() if r[field]} for group in (left, right))
            summary[field] = dict(
                before=len(before),
                after=len(after),
                gained=sorted(after - before),
                lost=sorted(before - after),
            )
    for field in ("sym_rmsd", "exact_rmsd"):
        for mutual in (False, True):
            pairs = [
                (float(r[field]), float(right[c][field]))
                for c, r in left.items()
                if r[field] and right[c][field] and (not mutual or r["broad"] and right[c]["broad"])
            ]
            if pairs:
                # Ignore summation-order noise using the existing readback tolerance.
                changed = [
                    (x, y) for x, y in pairs if not math.isclose(x, y, rel_tol=0, abs_tol=1e-9)
                ]
                summary[field + ("_mutual_broad" if mutual else "")] = dict(
                    n=len(pairs),
                    before=statistics.median(x for x, y in pairs),
                    after=statistics.median(y for x, y in pairs),
                    better=sum(y < x for x, y in changed),
                    worse=sum(y > x for x, y in changed),
                )
    return summary


def report():
    verify_inputs()
    trial.verify(ROOT)
    grid = json.loads((ROOT / "grid.json").read_bytes())
    old = {r["source_sha"]: r for r in read(BASE / "decisions.csv")}
    previous, current = records(BASE), records(ROOT)
    rows = []
    for decision in read(ROOT / "decisions.csv"):
        d = decision["source_sha"]
        case = grid[d]["case"]
        reuse = decision["reuse"] == "True"
        graph = None
        for ranking, base, data, pick in (
            ("final", BASE, previous, old[d]),
            ("refined_bonus", ROOT, current, decision),
        ):
            for a in trial.ARMS:
                r = data[d, a]
                folder = cpu(base, r, pick)
                if reuse and current[d, a] != previous[d, a]:
                    raise ValueError("replayed analytical result changed")
                if base == ROOT and not reuse:
                    run = json.loads((folder / "shared-heavy/execution.json").read_bytes())
                    if str((folder / "input.pdb").resolve()) not in run["command"]:
                        raise ValueError("missing fresh execution")
                signature = trial.audit_output(base, r, case)
                if signature is not None:
                    if not all(
                        r[k] == "True" for k in ("observed", "observed_edges", "full_edges")
                    ):
                        raise ValueError("observation drift")
                    if graph is None:
                        graph = signature
                    if graph != signature or r["dat_sha"] != data[d, "control"]["dat_sha"]:
                        raise ValueError("paired topology or metadata drift")
                    if not math.isclose(
                        float(r["sym_rmsd"]),
                        float(data[d, "control"]["sym_rmsd"]),
                        rel_tol=0,
                        abs_tol=1e-9,
                    ):
                        raise ValueError("symmetry drift")
                row = dict(
                    case=r["case"],
                    ranking=ranking,
                    naming=a,
                    index=pick["winner"],
                    changed=int(not reuse),
                    dat_graph_ok=int(signature is not None),
                )
                for k in (
                    "sym_rmsd",
                    "exact_rmsd",
                    "failed",
                    "before_site",
                    "wide",
                    "after_failed",
                    "after_site",
                    "after_wide",
                ):
                    row[k] = r.get(k, "")
                row.update({"initial_" + k: v for k, v in trial.outcomes(r, False).items()})
                row.update(trial.outcomes(r, True))
                rows.append(row)
        trial.topology.cache_clear()
    summary = {}
    for label, excluded, expected in (
        ("all", set(), 34),
        ("unflagged", FLAGGED, 29),
        ("restricted", FLAGGED | RELATED, 25),
    ):

        def group(rank, arm, omit=excluded, size=expected):
            subset = {
                r["case"][5:9]: r
                for r in rows
                if r["ranking"] == rank and r["naming"] == arm and r["case"][5:9] not in omit
            }
            if len(subset) != size:
                raise ValueError("unexpected deposit coverage")
            return subset

        summary[label] = {
            **{a: compare(group("final", a), group("refined_bonus", a)) for a in trial.ARMS},
            "naming": compare(group("refined_bonus", "control"), group("refined_bonus", "cis")),
        }
    table = ROOT / "paired.csv"
    if not table.exists():
        write(table, rows)
    elif read(table) != [{k: str(v) for k, v in row.items()} for row in rows]:
        raise ValueError("paired table changed")
    (ROOT / "summary.json").write_text(json.dumps(summary, indent=2))


if __name__ == "__main__":
    {"freeze": freeze, "replay": replay, "report": report}[sys.argv[1]]()
