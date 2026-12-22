"""Private paired replay of the 34 archived CCD81 final winners."""

import json
import math
import statistics
import sys
from pathlib import Path
from unittest.mock import patch

import numpy as np

from dvbfixer.ffutils.dat import DatRecord
from scripts import ccd_rank, dec22_cpu, pilot_arg_crosscheck, pilot_arg_probe, pilot_arg_readback
from scripts.ccd_naming import cis_view
from scripts.chemical_reconstruction_geometry_comparison import topology
from scripts.dec22_audit import path_for, reconcile
from scripts.dec22_audit import verify as audit_saved
from scripts.joint_arg_relax import admitted
from scripts.light_arg_seed import light, panel, staged_bytes
from scripts.probe_arg_coverage import NAMES
from scripts.probe_grid_strict import inventory, ownership, sha, verify_stage
from scripts.trial_arg_combined import checked
from scripts.trial_summary import read
from scripts.trial_transfer import write

OLD = Path("tmp/ccd-rank-01")
ARMS = ("control", "cis")
RULE = """Retrospective final winners only. No reranking or replacement.
Before H exchange generated NH1/NH2 xyz iff CD-NE-CZ-NH2 alone is cis
(absolute torsion <90 vs >90). Refuse ambiguous, observed or linked sites.
CCD NH1 neutral single and NH2 +1 double remain keyed by name.
Full prepare both arms via dec22_cpu, same seed and one CPU thread.
Primary: analytical H broad pass, site pass, zero expanded severe Probe,
symmetric RMSD <=1 A. Also exact hits, pre-rewrite H, paired gains/losses.
Archived final uses automatic H platform: confounded comparison.
Keep failures in denominator. No new deposits."""


def guard(source, site, pose, owned, graph):
    observed = inventory(source)
    local = {k[-1]: v for k, v in observed.items() if k[:3] == site}
    if set(local) != {"N", "CA", "C", "O", "CB"} or any(
        v[17:20] != b"ARG" or v[16:17] != b" " for v in local.values()
    ):
        raise ValueError("unexpected observations")
    if set(pose) != set(NAMES) or owned != {(*site, n) for n in NAMES}:
        raise ValueError("unowned generated atoms")
    serials = {int(v[6:11]) for v in observed.values()}
    if len(serials) != len(observed):
        raise ValueError("duplicate serial")
    for line in source.splitlines():
        if line.startswith((b"LINK", b"HYDBND", b"SLTBRG", b"ANISOU", b"MODEL")):
            raise ValueError("unsupported linkage or observation")
        if line.startswith(b"CONECT"):
            ids = [int(line[i : i + 5]) for i in range(6, len(line.rstrip()), 5)]
            if len(ids) < 2 or not set(ids) <= serials:
                raise ValueError("dangling CONECT")
    points = np.asarray([pose[n] for n in NAMES], dtype=float)
    if points.shape != (6, 3) or not np.isfinite(points).all():
        raise ValueError("invalid pose")
    axis = np.subtract(pose["CZ"], pose["NE"])
    for n in ("CD", "NH1", "NH2"):
        if not np.cross(axis, np.subtract(pose[n], pose["NE"])).any():
            raise ValueError("undefined torsion")
    for n in ("NH1", "NH2"):
        if graph[*site, n] != {(*site, "CZ")}:
            raise ValueError("external terminal bond")
    return cis_view(pose)


def normalize(case, pose, folder, digest):
    (target,) = case["targets"]
    site = tuple(target["site"])
    if target["res"] != "ARG" or set(target["names"]) != set(NAMES) or case["edge"]:
        raise ValueError("unsupported target")
    source = checked(case["input"], case["source_sha"])
    path = folder / "input.pdb"
    raw = checked(path, digest)
    verify_stage(case, source, pose, raw)
    record = DatRecord.load(path.with_suffix(".dat"))
    if not ownership(raw, record):
        raise ValueError("metadata")
    graph = light.authority("ARG", "ARG", *site).state.graph
    for n, charge, order in (("NH1", 0, 1), ("NH2", 1, 2)):
        (atom,) = [a for a in graph.atoms if a.name == n]
        (bond,) = [b for b in graph.bonds if {b.atom1, b.atom2} == {"CZ", n}]
        if (atom.element, atom.formal_charge, bond.order) != ("N", charge, order):
            raise ValueError("CCD authority changed")
    new, swap = guard(source, site, pose, record.added_keys(), topology(str(path))[2])
    expected = raw
    if swap:
        atoms = inventory(raw)
        a, b = (atoms[*site, n] for n in ("NH1", "NH2"))
        for x, y in ((a, b), (b, a)):
            expected = expected.replace(x, x[:30] + y[30:54] + x[54:], 1)
    if staged_bytes(case, source, new) != expected or cis_view(new)[1]:
        raise ValueError("unexpected coordinate edits")
    return new, swap, sha(expected)


def freeze(root):
    root.mkdir()
    trace = ccd_rank.verify(OLD)
    panels = json.loads((OLD / "grid.json").read_bytes())
    rows = read(OLD / "final-choices.csv")
    if len(rows) != 34 or {r["source_sha"] for r in rows} != panels.keys():
        raise ValueError("coverage")
    grid, decisions = {}, []
    for p, i in pilot_arg_readback.selections(panels, rows):
        c = p["case"]
        d = c["source_sha"]
        if not i or trace[d]["winners"]["final"] != i:
            raise ValueError("selection drift")
        digest = trace[d]["attempts"][i]["output_sha"]
        pose = p["poses"][i]
        new, swap, result = normalize(c, pose, OLD / c["label"] / i, digest)
        grid[d] = dict(case=c, poses=dict(control=pose, cis=new))
        decisions.append(
            dict(case=c["label"], source_sha=d, winner=i, swap=swap, control=digest, cis=result)
        )
    (root / "grid.json").write_text(json.dumps(grid))
    (root / "protocol.txt").write_text(RULE)
    write(root / "decisions.csv", decisions)
    for a in ARMS:
        write(root / f"{a}-choices.csv", [dict(r, index=a) for r in rows])
    hashes = {p.name: sha(p.read_bytes()) for p in root.iterdir()}
    (root / "freeze.json").write_text(json.dumps(hashes))


def verify(root):
    for name, digest in json.loads((root / "freeze.json").read_bytes()).items():
        checked(root / name, digest)


def replay(root):
    verify(root)
    with patch.object(pilot_arg_readback, "execute", dec22_cpu.execute):
        for a in ARMS:
            pilot_arg_readback.run(root, a, root / f"{a}-choices.csv")
    pilot_arg_probe.main(root, panel.PROBE, [root / f"{a}.csv" for a in ARMS])
    pilot_arg_crosscheck.main(root, panel.PROBE)
    reconcile(root, ARMS, root / "readback.csv")


def outcomes(r, analytical):
    failure, site, wide = (
        ("after_failed", "after_site", "after_wide")
        if analytical
        else ("failed", "before_site", "wide")
    )
    broad = bool(r.get("pdb_sha")) and not r[failure]
    quality = broad and r[site] == "1" and r[wide] == "0"
    return dict(
        broad=int(broad),
        quality=int(quality),
        sym_hit=int(quality and float(r["sym_rmsd"]) <= 1),
        exact_hit=int(quality and float(r["exact_rmsd"]) <= 1),
    )


def audit_output(base, r, case):
    if not r.get("pdb_sha"):
        return None
    before = path_for(base, r)
    after = base / "analytical" / r["pdb_sha"] / "prepared.pdb"
    source = checked(case["input"], r["source_sha"])
    (target,) = case["targets"]
    site = tuple(target["site"])
    for path, digest in ((before, r["pdb_sha"]), (after, r["after_sha"])):
        dat = path.with_suffix(".dat")
        checked(dat, r["dat_sha"])
        admitted(checked(path, digest), source, target, DatRecord.load(dat))
        _, elements, graph = topology(str(path))
        for i in ("1", "2"):
            if graph[*site, f"NH{i}"] != {(*site, "CZ"), (*site, f"HH{i}1"), (*site, f"HH{i}2")}:
                raise ValueError("unexpected prepared terminal graph")
    if topology(str(before))[1:] != (elements, graph):
        raise ValueError("analytical graph drift")
    return elements, graph


def report(root):
    verify(root)
    panels = json.loads((root / "grid.json").read_bytes())
    decisions = read(root / "decisions.csv")
    records = [r for r in read(OLD / "readback.csv") if r["method"] == "final"]
    records.extend(read(root / "readback.csv"))
    arms = ("final", *ARMS)
    by_key = {(r["source_sha"], r["method"]): r for r in records}
    if len(records) != len(by_key) or len(records) != 34 * len(arms):
        raise ValueError("incomplete or duplicated readback")
    rows = []
    for decision in decisions:
        d = decision["source_sha"]
        case = panels[d]["case"]
        old = by_key[d, "final"]
        for a in arms:
            r = by_key[d, a]
            archive = a == "final"
            base = OLD if archive else root
            if (
                r["case"] != decision["case"]
                or r["index"] != (decision["winner"] if archive else a)
                or r["staged_sha"] != decision["control" if archive else a]
            ):
                raise ValueError("wrong staged choice")
            path = path_for(base, r)
            checked(path.parents[1] / "input.pdb", r["staged_sha"])
            if archive:
                audit = audit_saved(base, r, case)
                if any(str(v) != r[k] for k, v in audit.items()):
                    raise ValueError("archived audit changed")
            elif r.get("pdb_sha"):
                run = json.loads((path.parent / "execution.json").read_bytes())
                platforms = json.loads((path.parent / "platforms.json").read_bytes())
                if (
                    run["rc"]
                    or run["seed"] != dec22_cpu.SEED
                    or not platforms
                    or any(p != ["CPU", "1"] for p in platforms)
                ):
                    raise ValueError("uncontrolled H preparation")
            if r.get("pdb_sha") and not all(
                r[k] == "True" for k in ("observed", "observed_edges", "full_edges")
            ):
                raise ValueError("observation or graph drift")
            graph = audit_output(base, r, case)
            if archive:
                reference = graph
            elif graph is not None:
                if graph != reference or r["dat_sha"] != old["dat_sha"]:
                    raise ValueError("paired topology or metadata drift")
                if not math.isclose(
                    float(r["sym_rmsd"]), float(old["sym_rmsd"]), rel_tol=0, abs_tol=1e-9
                ):
                    raise ValueError("symmetric RMSD changed")
                if a == "control" and r["exact_rmsd"] != old["exact_rmsd"]:
                    raise ValueError("control RMSD changed")
            fields = (
                "case",
                "method",
                "sym_rmsd",
                "exact_rmsd",
                "failed",
                "before_site",
                "wide",
                "after_failed",
                "after_site",
                "after_wide",
            )
            row = {k: r.get(k, "") for k in fields}
            row.update(
                winner=decision["winner"],
                swap=decision["swap"] if a == "cis" else "False",
                dat_graph_ok=int(graph is not None),
            )
            row.update({f"initial_{k}": v for k, v in outcomes(r, False).items()})
            row.update(outcomes(r, True))
            rows.append(row)
    summary = {}
    for a in arms:
        group = [r for r in rows if r["method"] == a]
        stats = {"n": len(group)}
        for k in ("sym_rmsd", "exact_rmsd"):
            values = [float(r[k]) for r in group if r[k]]
            stats[k] = statistics.median(values) if values else None
        if a != "cis":
            paired = [
                (float(by_key[d, a]["exact_rmsd"]), float(by_key[d, "cis"]["exact_rmsd"]))
                for d in panels
                if all(by_key[d, m].get("pdb_sha") for m in (a, "cis"))
            ]
            stats["exact_pairs"] = dict(
                n=len(paired),
                improved=sum(x > y for x, y in paired),
                worsened=sum(x < y for x, y in paired),
                tied=sum(x == y for x, y in paired),
            )
        for k in outcomes(old, True):
            for field in (k, "initial_" + k):
                hits = {r["case"] for r in group if r[field]}
                cis = {r["case"] for r in rows if r["method"] == "cis" and r[field]}
                stats[field] = dict(
                    count=len(hits),
                    gained_by_cis=sorted(cis - hits),
                    lost_by_cis=sorted(hits - cis),
                )
        summary[a] = stats
    write(root / "paired.csv", rows)
    (root / "summary.json").write_text(json.dumps(summary, indent=2))


if __name__ == "__main__":
    {"freeze": freeze, "replay": replay, "report": report}[sys.argv[1]](Path(sys.argv[2]))
