"""Prepare only previously unaudited poses in a frozen ARG shortlist union."""

import csv
import json
import sys
from pathlib import Path

from scripts import arg_medoid as archive
from scripts import shortlist_all as audit
from scripts.shortlist_trial import FIT, FIT_SHA, old


def unseen(rows, known):
    seen = {r["staged_sha"]: (r["source_sha"], r["index"]) for r in known}
    for r in rows:
        if r["issues"]:
            continue
        sha = r["staged_sha"]
        key = r["source_sha"], r["index"]
        if sha in seen:
            if seen[sha] != key:
                raise ValueError("archive identity")
            continue
        seen[sha] = key
        yield dict(source_sha=key[0], index=key[1], staged_sha=sha)


def run(root, table, pin):
    source = old.checked(table, pin)
    tasks = list(
        unseen(csv.DictReader(source.decode().splitlines()), archive.read("shortlist-all"))
    )
    if not tasks:
        raise ValueError("no new poses")
    root.mkdir()
    archive.write(root / "tasks.csv", tasks)
    (root / "plan.json").write_text(
        json.dumps(
            dict(
                source=pin,
                code=archive.sha(Path(__file__).read_bytes()),
                tasks=archive.sha((root / "tasks.csv").read_bytes()),
                fit=FIT_SHA,
                archive=archive.PINS["shortlist-all"],
            ),
            indent=2,
        )
    )
    cases = {case["source_sha"]: case for case, _, _ in old.masks()}
    files = json.loads(old.checked(FIT / "freeze.json", FIT_SHA))["files"]
    reports = []
    for pos, r in enumerate(tasks):
        d, i = r["source_sha"], r["index"]
        case = cases[d]
        fit = json.loads(old.checked(FIT / f"{d}.json", files[d]))[int(i)]["fit"]
        if fit["issues"] or fit["index"] != i or fit["output_sha"] != r["staged_sha"]:
            raise ValueError("unverified pose")
        folder = root / str(pos)
        folder.mkdir()
        (folder / "grid.json").write_text(
            json.dumps({d: dict(case=case, poses={i: fit["candidate"]})})
        )
        archive.write(folder / "choices.csv", [dict(case=case["label"], source_sha=d, index=i)])
        print(pos + 1, len(tasks), case["label"], i, flush=True)
        audit.reader.run(folder, "pool", folder / "choices.csv")
        [result] = audit.read(folder / "pool.csv")
        if result["staged_sha"] != r["staged_sha"]:
            raise ValueError("stage drift")
        path = folder / case["label"] / i / "shared-heavy"
        audit.check_protocol(json.loads((path / "execution.json").read_bytes()), result)
        if result.get("pdb_sha"):
            audit.pilot_arg_probe.main(folder, audit.panel.PROBE, [folder / "pool.csv"])
            audit.pilot_arg_crosscheck.main(folder, audit.panel.PROBE)
            audit.reconcile(folder, ["pool"], folder / "readback.csv")
            [result] = audit.read(folder / "readback.csv")
            out = folder / "analytical" / result["pdb_sha"]
            dat = out / "prepared.dat"
            old.checked(dat, result["dat_sha"])
            audit.admitted(
                old.checked(out / "prepared.pdb", result["after_sha"]),
                old.checked(case["input"], d),
                case["targets"][0],
                audit.DatRecord.load(dat),
            )
        reports.append(result)
        audit.topology.cache_clear()
    with (root / "readbacks.csv").open("x") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=dict.fromkeys(k for r in reports for k in r), lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(reports)


if __name__ == "__main__":
    run(Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3])
