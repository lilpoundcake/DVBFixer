"""Replay the frozen joint ARG protocol on the historical transfer ten."""

import json
from pathlib import Path
from unittest.mock import patch

from scripts import joint_arg_fit as joint
from scripts.dec22_summary import metrics
from scripts.next_arg_rank_transfer import OLD
from scripts.next_arg_rank_transfer import ROOT as FIVE
from scripts.trial_summary import read

ROOT = Path("tmp/joint-fit-transfer-01")


def corrected_rows(path):
    if path != OLD / "choices.csv":
        raise ValueError("unexpected panel table")
    return [r for r in read(path) if r["method"] == "planar"]


def check_starts():
    frozen = json.loads((FIVE / "freeze.json").read_bytes())
    old = json.loads(joint.checked(FIVE / "blind.json", frozen["blind.json"]))
    logs = json.loads((ROOT / "trace.json").read_bytes())
    if len(old) != 10 or len({r["source_sha"] for r in old}) != 10:
        raise ValueError("incomplete radial_five panel")
    rows = []
    for previous, current in zip(old, logs, strict=True):
        digest = previous["source_sha"]
        if digest != current["source_sha"] or previous["case"] != current["case"]:
            raise ValueError("transfer identity drift")
        if len(previous["attempts"]) != 5:
            raise ValueError("missing radial_five start")
        attempts = zip(previous["attempts"], current["attempts"], strict=True)
        for rank, (a, b) in enumerate(attempts, 1):
            i = a["index"]
            original = FIVE / digest / i / "starts" / f"{digest}.pdb"
            staged = ROOT / "starts" / digest / f"{i}.pdb"
            data = staged.read_bytes()
            if i != b["index"] or a["radial"] != b["radial"] or original.read_bytes() != data:
                raise ValueError(f"radial_five mismatch: {digest} rank {rank}")
            rows.append(
                dict(
                    case=current["case"],
                    source_sha=digest,
                    rank=rank,
                    index=i,
                    radial=b["radial"],
                    staged_sha=joint.local.sha(data),
                    radial_five_start=str(original),
                )
            )
    joint.write(ROOT / "start-comparison.csv", rows)
    print(f"{len(rows)} identical radial_five starts", flush=True)


def summarize():
    rows = read(ROOT / "reconciled.csv")
    optimized = json.loads((ROOT / "results.json").read_bytes())
    previous = read(FIVE / "readback-wide.csv")
    unflagged = {r["case"] for r in read(OLD / "base/sequence.csv") if not r["related"]}
    results = {}
    for label, cases in (("all", {r["case"] for r in rows}), ("unflagged", unflagged)):
        group = [r for r in rows if r["case"] in cases]
        prior = [r for r in previous if r["case"] in cases]
        opt = [r for r in optimized if r["case"] in cases and r.get("pdb_sha")]
        valid = [r for r in opt if r["passed"]]
        results[label] = dict(metrics(group + prior))
        results[label]["joint"]["optimized"] = dict(
            broad=sum(r["broad"] for r in opt),
            clean=len(valid),
            pairs=sum(r["expanded"] for r in opt),
            hits=[r["case"] for r in valid if float(r["sym_rmsd"]) <= 1],
            exact_hits=[r["case"] for r in valid if float(r["exact_rmsd"]) <= 1],
        )
    joint.save(ROOT / "summary.json", results)


if __name__ == "__main__":
    rule = json.loads(Path("tmp/joint-arg-fit-01/rule.json").read_bytes())
    for module in (joint, joint.local, joint.hf):
        joint.checked(module.__file__, rule["hashes"][module.__file__])
    with patch.object(joint, "read", corrected_rows):
        joint.freeze(OLD, ROOT)
    check_starts()
    joint.replay(ROOT, joint.local.PROBE)
    summarize()
