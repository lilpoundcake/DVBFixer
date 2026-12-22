"""Private paired ARG exposure experiment. Freeze before post-H readback."""

import json
import sys
from pathlib import Path
from unittest.mock import patch

import numpy as np

from scripts import dec22_refine as local
from scripts import next_arg_rank as rank
from scripts.dec22_audit import reconcile
from scripts.dec22_transfer import verify_freeze
from scripts.next_arg_rank_transfer import radial_job
from scripts.trial_arg_combined import TRAIN, TRAIN_SHA, checked
from scripts.trial_summary import read
from scripts.trial_transfer import choose, replay, write

ARMS = ("radial", "exposure")
METHODS = [a + s for a in ARMS for s in ("", "_five", "_retain")]


def worst_overlap(frame, contacts):
    i, j, cutoff, fixed = contacts
    points = frame | local.place(frame, "ARG")
    xyz = np.vstack(([points[n] for n in local.MOVING], fixed))
    margin = cutoff - np.linalg.norm(xyz[i] - xyz[j], axis=1)
    if not np.isfinite(margin).all():
        raise ValueError("nonfinite overlap")
    return float(margin.max(initial=0.0))


def protect(case, pose, path):
    source = checked(case["input"], case["source_sha"])
    data = path.read_bytes()
    local.verify_stage(case, source, pose, data)
    site = tuple(case["targets"][0]["site"])
    base = local.inventory(source)
    frame = {n: local.xyz(base[*site, n]) for n in ("CA", "CB")} | pose
    gap = local.image_gap(source, data, {(*site, n) for n in local.NAMES})
    if gap is None or not gap > 0:
        raise ValueError("invalid initial image margin")
    return worst_overlap(frame, local.pairs(path, site))


def adjusted(job, weights, scoring):
    panel, row = job
    case = panel["case"]
    source = checked(case["input"], case["source_sha"])
    site = tuple(case["targets"][0]["site"])
    points = np.array([[panel["poses"][i][n] for n in local.NAMES] for i in row["clear"]])
    scores = np.asarray(scoring(points, source, site, weights), float)
    if scores.shape != (len(points),) or not np.isfinite(scores).all():
        raise ValueError("invalid exposure scores")
    return panel, dict(row, index=row["clear"][scores.argmax()], scores=scores.tolist())


def add_arm(root, entry, arm, job):
    panel, row = job
    digest = row["source_sha"]
    mapping = entry["corrected"]
    indices = [mapping[row["index"]], "", ""]
    with patch.object(rank, "ROOT", root / arm):
        pick, selected = rank.select(job)
    winner = pick["index"]
    if winner:
        path = root / arm / digest / winner / "starts" / f"{digest}.pdb"
        overlap = protect(panel["case"], panel["poses"][winner], path)
        pick["overlap"] = overlap
        trial = selected["poses"][winner]
        poses = entry["poses"]
        idx = next((k for k, p in poses.items() if p == trial), arm + "_step")
        poses[idx] = trial
        indices[1] = idx
        indices[2] = mapping[winner] if overlap < 0.40 else idx
    return indices, dict(pick, method=arm)


def freeze(panel, grid, root):
    from scripts.exposure_rank import exposure_scores

    root.mkdir()
    previous = [
        v["case"]
        for f in ("trial-transfer-01", "dec22-transfer-01")
        for v in json.loads((Path("tmp") / f / "grid.json").read_bytes()).values()
    ]
    choose(panel, grid, root / "base", extra_cases=previous, keep_fixed=True)
    if any(r["related"] for r in read(root / "base/sequence.csv")):
        raise ValueError("sequence screen mismatch")
    entries = json.loads((root / "base/grid.json").read_bytes())
    weights = np.array(json.loads(checked(TRAIN, TRAIN_SHA))["weights"])
    logs = []
    choices = []
    for r in read(root / "base/choices.csv"):
        if r["method"] != "planar":
            continue
        entry = entries[r["source_sha"]]
        if not r["index"]:
            choices.extend(dict(r, method=m) for m in METHODS)
            continue
        job = radial_job(entry, r, weights)
        for arm, inputs in zip(ARMS, (job, adjusted(job, weights, exposure_scores)), strict=True):
            indices, log = add_arm(root, entry, arm, inputs)
            logs.append(log)
            for suffix, i in zip(("", "_five", "_retain"), indices, strict=True):
                choices.append(
                    dict(r, method=arm + suffix, index=i, refusal="" if i else log["refusal"])
                )
    if not entries or len(choices) != len(entries) * len(METHODS):
        raise ValueError("incomplete choices")
    write(root / "choices.csv", choices)
    (root / "grid.json").write_text(json.dumps(entries, allow_nan=False))
    (root / "trace.json").write_text(json.dumps(logs, allow_nan=False))
    files = ("choices.csv", "grid.json", "trace.json")
    (root / "freeze.json").write_text(
        json.dumps({f: local.sha((root / f).read_bytes()) for f in files})
    )


if __name__ == "__main__":
    mode, *args = sys.argv[1:]
    if mode == "freeze":
        freeze(*map(Path, args))
    elif mode == "replay":
        root, probe, out = map(Path, args)
        verify_freeze(root)
        replay(root, probe)
        reconcile(root, [*METHODS, "controls"], out)
    else:
        raise ValueError(mode)
