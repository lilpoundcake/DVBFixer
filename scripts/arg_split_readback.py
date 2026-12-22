"""Audit both frozen split-restraint winner sets with one prepare per new stage."""

import csv
import json
import sys
from pathlib import Path

from scripts import arg_medoid as archive
from scripts import shortlist_all as audit
from scripts.shortlist_trial import old

RULE = """Historical 34 ARG masks. Primary distal-only softening vs original ten;
secondary proximal-only and previous joint softening. All winners fixed by
heavy score. Reuse verified analytical readback for identical masked source,
index and staged SHA. Prepare all remaining distinct winners once with water,
verify observations, edges, metadata and expanded Probe. Paired full gains
and losses at symmetric <=1 A; broad, quality, exact, common broad medians,
18/10/6 panels and omission of both related groups. No reselection."""
SOFT = "03e4130e5bcbe05909122c1b33a28df1daf1bd034fd1c754500d92d2add0e58f"
BASE = "0caa6d046c04232cd7130021086931465f38c86d12a7f83e8ad70f1da22a798c"
DOC = Path("docs/research")


def read(name, pin):
    raw = old.checked(DOC / f"arg-curvature-{name}-2026-12-22.csv", pin)
    return list(csv.DictReader(raw.decode().splitlines()))


def key(r):
    return r["source_sha"], r["index"], r["staged_sha"]


def select(rows, arm):
    groups = {}
    for r in rows:
        if r["arm"] == arm:
            groups.setdefault(r["source_sha"], []).append(r)
    if len(groups) != 34:
        raise ValueError("coverage")
    for g in groups.values():
        if [int(r["position"]) for r in g] != list(range(1, 11)) or len(
            {r["index"] for r in g}
        ) != 10:
            raise ValueError("start order")
        passing = [r for r in g if not r["issues"]]
        if not passing:
            raise ValueError("no winner; retain failure before tabulation")
        best = max(passing, key=lambda r: float(r["score"]))
        if [r for r in g if r["winner"] == "1"] != [best]:
            raise ValueError("selection drift")
        yield best


def prepare(folder, rows, cases):
    panels = {}
    choices = []
    for r in rows:
        d, i, _ = key(r)
        case = cases[d]
        if case["parent_sha"] != r["parent_sha"] or d in panels:
            raise ValueError("identity")
        panels[d] = dict(case=case, poses={i: json.loads(r["candidate"])})
        choices.append(dict(source_sha=d, index=i, case=case["label"]))
    folder.mkdir()
    (folder / "grid.json").write_text(json.dumps(panels))
    archive.write(folder / "choices.csv", choices)
    audit.reader.run(folder, "split", folder / "choices.csv")
    for r, w in zip(audit.read(folder / "split.csv"), rows, strict=True):
        if key(r) != key(w):
            raise ValueError("stage drift")
        meta = folder / r["case"] / r["index"] / "shared-heavy/execution.json"
        audit.check_protocol(json.loads(meta.read_bytes()), r)
    audit.pilot_arg_probe.main(folder, audit.panel.PROBE, [folder / "split.csv"])
    audit.pilot_arg_crosscheck.main(folder, audit.panel.PROBE)
    audit.reconcile(folder, ["split"], folder / "readback.csv")
    for r in audit.read(folder / "readback.csv"):
        if r.get("pdb_sha"):
            out = folder / "analytical" / r["pdb_sha"]
            dat = out / "prepared.dat"
            old.checked(dat, r["dat_sha"])
            d = r["source_sha"]
            case = cases[d]
            audit.admitted(
                old.checked(out / "prepared.pdb", r["after_sha"]),
                old.checked(case["input"], d),
                case["targets"][0],
                audit.DatRecord.load(dat),
            )
        yield r
    audit.topology.cache_clear()


def run(table, pin, root, distal, proximal):
    rows = list(csv.DictReader(old.checked(table, pin).decode().splitlines()))
    if len(rows) != 1020 or {r["arm"] for r in rows} != {"control", distal, proximal}:
        raise ValueError("arms")
    base = read("choices", BASE)
    if list(map(key, select(base, "control"))) != list(map(key, select(rows, "control"))):
        raise ValueError("baseline")
    cases = {c["source_sha"]: c for c, _, _ in old.masks()}
    known = {key(r): r for r in archive.read("shortlist-all")}
    for r in read("soft-readback", SOFT):
        known.setdefault(key(r), r)
    seen = {k[2]: k for k in known}
    batches = []
    for arm in (distal, proximal):
        tasks = []
        for r in select(rows, arm):
            k = key(r)
            if k[2] not in seen:
                tasks.append(r)
                seen[k[2]] = k
            elif seen[k[2]] != k:
                raise ValueError("stage collision")
        batches.append(tasks)
    root.mkdir()
    plan = dict(
        rule=RULE,
        script=archive.sha(Path(__file__).read_bytes()),
        table=pin,
        base=BASE,
        soft=SOFT,
        archive=archive.PINS["shortlist-all"],
        arms=[distal, proximal],
        tasks=[list(map(key, b)) for b in batches],
    )
    (root / "plan.json").write_text(json.dumps(plan, indent=2))
    reports = []
    for i, tasks in enumerate(batches):
        if tasks:
            reports.extend(prepare(root / str(i), tasks, cases))
    if list(map(key, reports)) != [key(r) for b in batches for r in b]:
        raise ValueError("readback coverage")
    with (root / "readbacks.csv").open("x") as stream:
        w = csv.DictWriter(
            stream, fieldnames=dict.fromkeys(k for r in reports for k in r), lineterminator="\n"
        )
        w.writeheader()
        w.writerows(reports)
    print(len(reports), archive.sha((root / "readbacks.csv").read_bytes()))


if __name__ == "__main__":
    run(Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3]), *sys.argv[4:])
