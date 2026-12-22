"""Extend the earlier masked transfer protocol before any reference evaluation."""

import json
import sys
from pathlib import Path

import numpy as np

from scripts.dec22_backtrack import step
from scripts.dec22_internal import select
from scripts.dec22_refine import refine
from scripts.probe_grid_strict import sha
from scripts.trial_arg_combined import TRAIN, TRAIN_SHA, checked
from scripts.trial_summary import read
from scripts.trial_transfer import choose, replay, write


def freeze(panel, grid, root):
    previous = json.loads(Path("tmp/trial-transfer-01/grid.json").read_bytes())
    base = root / "base"
    root.mkdir()
    choose(panel, grid, base, extra_cases=[x["case"] for x in previous.values()], keep_fixed=True)
    weights = np.array(json.loads(checked(TRAIN, TRAIN_SHA))["weights"])
    panels = json.loads((base / "grid.json").read_bytes())
    rows = read(base / "choices.csv")
    (root / "starts").mkdir()
    logs = []
    for r in list(rows):
        if r["method"] != "planar":
            continue
        entry = panels[r["source_sha"]]
        mapping = entry.get("corrected", {})
        fixed = {i: entry["poses"][k] for i, k in mapping.items()}
        log = dict(case=r["case"], start=r["index"])
        logs.append(log)
        for arm in ("internal", "refine"):
            row = dict(r, method=arm, index="")
            rows.append(row)
            if not r["index"]:
                continue
            try:
                if arm == "internal":
                    result = select(dict(case=entry["case"], poses=fixed), weights)
                    row["index"] = mapping[str(result["index"])]
                else:
                    pose = refine(entry["case"], entry["poses"][r["index"]], log, root=root)
                    idx = next((k for k, p in entry["poses"].items() if p == pose), "refined")
                    entry["poses"][idx] = pose
                    row["index"] = idx
            except ValueError as exc:
                row["refusal"] = str(exc)
        guarded = dict(rows[-1], method="guarded")
        if guarded["refusal"] == "images" and log.get("issues") == ["images"]:
            pose, scale, gap = step(
                entry["case"],
                entry["poses"][r["index"]],
                root / "starts" / (r["source_sha"] + ".pdb"),
                log["delta"],
            )
            if pose:
                idx = next((k for k, p in entry["poses"].items() if p == pose), "short")
                entry["poses"][idx] = pose
                guarded.update(index=idx, refusal="")
                log.update(short_scale=scale, short_gap=gap)
        rows.append(guarded)
    write(root / "choices.csv", rows)
    (root / "grid.json").write_text(json.dumps(panels, allow_nan=False))
    (root / "trace.json").write_text(json.dumps(logs, allow_nan=False))
    files = ("choices.csv", "grid.json", "trace.json")
    (root / "freeze.json").write_text(json.dumps({f: sha((root / f).read_bytes()) for f in files}))


def verify_freeze(root):
    manifest = json.loads((root / "freeze.json").read_bytes())
    if set(manifest) != {"choices.csv", "grid.json", "trace.json"}:
        raise ValueError("incomplete freeze")
    for name, digest in manifest.items():
        checked(root / name, digest)


if __name__ == "__main__":
    if sys.argv[1] == "freeze":
        freeze(*map(Path, sys.argv[2:]))
    else:
        root, probe = map(Path, sys.argv[1:])
        verify_freeze(root)
        replay(root, probe)
