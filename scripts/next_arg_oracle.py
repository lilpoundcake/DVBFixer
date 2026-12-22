"""Reference-selected diagnostic only. Never count these as blind predictions."""

import json
import sys
from pathlib import Path

from scripts import pilot_arg_crosscheck, pilot_arg_probe, pilot_arg_readback
from scripts.dec22_audit import reconcile, rmsd
from scripts.dec22_refine import refine
from scripts.dec22_transfer import verify_freeze
from scripts.next_arg_images import TRANSFER
from scripts.probe_arg_coverage import NAMES
from scripts.probe_grid_strict import inventory, xyz
from scripts.trial_arg_combined import checked
from scripts.trial_transfer import write


def nearest(entry):
    case = entry["case"]
    site = case["targets"][0]["site"]
    parent = inventory(checked(case["parent"], case["parent_sha"]))
    ref = {n: xyz(parent[*site, n]) for n in NAMES}
    return min(
        entry["corrected"].values(),
        key=lambda i: (rmsd(entry["poses"][i], ref), int(i.removeprefix("p"))),
    )


def run(root, probe, out):
    verify_freeze(TRANSFER)
    grid = json.loads((TRANSFER / "grid.json").read_bytes())
    root.mkdir()
    (root / "starts").mkdir()
    raw = []
    optimized = []
    for digest, entry in grid.items():
        case = entry["case"]
        i = nearest(entry)
        row = dict(case=case["label"], source_sha=digest, index=i)
        raw.append(row)
        trace = {}
        try:
            p = refine(case, entry["poses"][i], trace, root=root)
        except ValueError as exc:
            if not trace.get("issues"):
                raise
            optimized.append(dict(row, index="", refusal=str(exc)))
        else:
            entry["poses"]["oracle_step"] = p
            optimized.append(dict(row, index="oracle_step", refusal=""))
        for selected in (i, optimized[-1]["index"]):
            if not selected:
                continue
            for idx, pose in entry["poses"].items():
                prior = TRANSFER / case["label"] / idx
                if pose == entry["poses"][selected] and prior.is_dir():
                    folder = root / case["label"]
                    folder.mkdir(exist_ok=True)
                    (folder / selected).symlink_to(prior.resolve(), target_is_directory=True)
                    break
        (root / f"{digest}.json").write_text(json.dumps(trace, allow_nan=False))
    (root / "grid.json").write_text(json.dumps(grid, allow_nan=False))
    methods = {"oracle": raw, "oracle_step": optimized}
    for method, rows in methods.items():
        table = root / f"{method}-picks.csv"
        write(table, rows)
        pilot_arg_readback.run(root, method, table)
    pilot_arg_probe.main(root, probe, [root / f"{m}.csv" for m in methods])
    pilot_arg_crosscheck.main(root, probe)
    reconcile(root, methods, out)


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
