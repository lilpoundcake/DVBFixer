"""Replay just the retained starts from the historical five-start selection."""

import json
import sys
from pathlib import Path

from scripts.dec22_audit import reconcile
from scripts.exposure_panel import checked, local, protect, read, write
from scripts.next_arg_images import panels

HISTORY = ("next-arg-rank-01", "next-arg-rank-transfer-01")


def starts():
    logs = {}
    for base in HISTORY:
        root = Path("tmp") / base
        data = json.loads((root / "freeze.json").read_bytes())
        logs.update(
            {
                x["source_sha"]: (root, x["index"])
                for x in json.loads(checked(root / "blind.json", data["blind.json"]))
            }
        )
    for panel, case, poses, _ in panels():
        digest = case["source_sha"]
        root, i = logs[digest]
        (pose,) = [p for k, p in poses.items() if k.removeprefix("p") == i]
        overlap = protect(case, pose, root / digest / i / "starts" / f"{digest}.pdb")
        yield (
            dict(panel=panel, case=case["label"], index=i, overlap=overlap, keep=overlap < 0.4),
            case,
            pose,
        )


def run(root, out):
    root.mkdir()
    grid, picks, rows = {}, [], []
    cache = {}
    for base in ("trial-plane-grid-01", "dec22-transfer-01", *HISTORY):
        prefix = Path("tmp") / base
        for r in read(prefix / "analytical/paired.csv"):
            if r.get("staged_sha"):
                cache.setdefault(r["staged_sha"], prefix / r["case"] / r["index"])
    for decision, case, pose in starts():
        rows.append(decision)
        if not decision["keep"]:
            continue
        d, i = case["source_sha"], decision["index"]
        grid[d] = dict(case=case, poses={i: pose})
        picks.append(dict(case=case["label"], source_sha=d, index=i))
        data = local.staged_bytes(case, checked(case["input"], d), pose)
        prior = cache.get(local.sha(data))
        if prior:
            dest = root / case["label"] / i
            dest.parent.mkdir()
            dest.symlink_to(prior.resolve(), target_is_directory=True)
    write(root / "choices.csv", rows)
    write(root / "picks.csv", picks)
    (root / "grid.json").write_text(json.dumps(grid))
    local.pilot_arg_readback.run(root, "retained", root / "picks.csv")
    local.pilot_arg_probe.main(root, local.PROBE, [root / "retained.csv"])
    local.pilot_arg_crosscheck.main(root, local.PROBE)
    reconcile(root, ["retained"], out)


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
