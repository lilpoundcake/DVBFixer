"""Adapt the original 18 corrected grids for unchanged joint_arg_fit freeze/replay."""

import json
import sys
from pathlib import Path

from scripts import joint_arg_fit as joint
from scripts import next_arg_rank as rank

PANEL = Path("tmp/joint-starts-dev-panel-01")
OUT = Path("tmp/joint-fit-dev-01")
OLD = joint.local.START


def load(path):
    return json.loads(path.read_bytes())


def verify_starts(logs, previous):
    if len(logs) != 18 or len(previous) != 18:
        raise ValueError("incomplete development set")
    for log in logs:
        pairs = [(a["index"], a["radial"]) for a in log["attempts"]]
        if len(pairs) != 5 or pairs != previous[log["source_sha"]]:
            raise ValueError("changed historical starts")


def freeze():
    for name, digest in load(OLD / "freeze.json").items():
        joint.checked(name, digest)
    for name, digest in load(rank.ROOT / "freeze.json").items():
        joint.checked(rank.ROOT / name, digest)
    grid = load(OLD / "grid.json")
    previous = load(rank.ROOT / "blind.json")
    contexts = {r["source_sha"]: r for r in joint.read(OLD / "contacts.csv")}
    weights = joint.np.array(json.loads(joint.checked(joint.TRAIN, joint.TRAIN_SHA))["weights"])
    starts = {}
    choices = []
    for row in load(OLD / "blind.json"):
        d = row["source_sha"]
        entry = grid[d]
        label = entry["case"]["label"]
        i = str(row["index"])
        context = contexts[d]
        if (context["case"], context["index"], row["case"]) != (label, i, label):
            raise ValueError("wrong first radial context")
        folder = OLD / label / i
        joint.checked(folder / "input.pdb", context["staged_sha"])
        for ext in ("pdb", "dat"):
            joint.checked(folder / f"shared-heavy/prepared.{ext}", context[ext + "_sha"])
        entry["corrected"] = {k: k for k in entry["poses"]}
        choice = dict(
            case=label, source_sha=d, index=i, method="radial", corrected_count=len(entry["poses"])
        )
        job, scores = joint.radial_job(entry, choice, weights)
        starts[d] = joint.shortlist(row, entry["poses"])
        if joint.shortlist(scores, job["poses"]) != starts[d]:
            raise ValueError("radial scores or order changed")
        choices.append(choice)
    verify_starts(previous, starts)
    if len(choices) != 18 or grid.keys() != starts.keys():
        raise ValueError("unexpected grid")
    PANEL.mkdir()
    for row in choices:
        path = PANEL / row["case"] / row["index"]
        path.parent.mkdir()
        path.symlink_to((OLD / row["case"] / row["index"]).resolve(), target_is_directory=True)
    joint.save(PANEL / "grid.json", grid)
    joint.save(PANEL / "trace.json", starts)
    joint.write(PANEL / "choices.csv", choices)
    joint.save(
        PANEL / "freeze.json",
        {
            name: joint.local.sha((PANEL / name).read_bytes())
            for name in ("grid.json", "choices.csv", "trace.json")
        },
    )
    joint.freeze(PANEL, OUT)
    verify_starts(load(OUT / "trace.json"), starts)


def replay():
    joint.verify_freeze(PANEL)
    starts = {d: list(map(tuple, pairs)) for d, pairs in load(PANEL / "trace.json").items()}
    verify_starts(load(OUT / "trace.json"), starts)
    joint.replay(OUT, joint.local.PROBE)


if __name__ == "__main__":
    {"freeze": freeze, "replay": replay}[sys.argv[1]]()
