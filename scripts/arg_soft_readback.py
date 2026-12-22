"""Post hoc downstream readback of all frozen soft-restraint winners."""

import csv
import json
import sys
from pathlib import Path

from scripts import arg_curvature as trial
from scripts import shortlist_all as audit
from scripts.shortlist_trial import old

PIN = "f0ac6513e8edd3aa63fedefcc83a5aba0946e4cca80a959b49147b7e5bc83ea4"


def run(src, root):
    if trial.archive.seal(src) != PIN:
        raise ValueError("seal")
    with (src / "choices.csv").open() as stream:
        rows = [r for r in csv.DictReader(stream) if r["arm"] == "soft" and r["winner"] == "1"]
    winners = {r["source_sha"]: r for r in rows}
    if len(winners) != len(rows) or len(rows) != 34:
        raise ValueError("coverage")
    panels = {}
    choices = []
    for case, _, _ in old.masks():
        d = case["source_sha"]
        row = winners[d]
        if row["issues"] or case["parent_sha"] != row["parent_sha"]:
            raise ValueError("ineligible")
        i = row["index"]
        panels[d] = dict(case=case, poses={i: json.loads(row["candidate"])})
        choices.append(dict(source_sha=d, index=i, case=case["label"]))
    root.mkdir()
    (root / "grid.json").write_text(json.dumps(panels))
    trial.archive.write(root / "choices.csv", choices)
    audit.reader.run(root, "soft", root / "choices.csv")
    for r in audit.read(root / "soft.csv"):
        if winners[r["source_sha"]]["staged_sha"] != r["staged_sha"]:
            raise ValueError("stage drift")
        path = root / r["case"] / r["index"] / "shared-heavy/execution.json"
        audit.check_protocol(json.loads(path.read_bytes()), r)
    audit.pilot_arg_probe.main(root, audit.panel.PROBE, [root / "soft.csv"])
    audit.pilot_arg_crosscheck.main(root, audit.panel.PROBE)
    audit.reconcile(root, ["soft"], root / "readback.csv")
    for r in audit.read(root / "readback.csv"):
        if r.get("pdb_sha"):
            out = root / "analytical" / r["pdb_sha"]
            dat = out / "prepared.dat"
            old.checked(dat, r["dat_sha"])
            d = r["source_sha"]
            case = panels[d]["case"]
            audit.admitted(
                old.checked(out / "prepared.pdb", r["after_sha"]),
                old.checked(case["input"], d),
                case["targets"][0],
                audit.DatRecord.load(dat),
            )
    print(trial.sha((root / "readback.csv").read_bytes()))


if __name__ == "__main__":
    run(Path(sys.argv[1]), Path(sys.argv[2]))
