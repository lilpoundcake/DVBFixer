"""Post-freeze exact mask checks, proposal coverage and paired ARG outcomes."""

import json
import statistics
import sys
from pathlib import Path

import numpy as np

from scripts.dec22_audit import rmsd
from scripts.dec22_summary import metrics
from scripts.dec22_transfer import verify_freeze
from scripts.exposure_panel import ARMS, METHODS, checked, local, read, write
from scripts.exposure_rank import choose, training_weights
from scripts.probe_matched_coverage import clean_mask


def reference(case):
    (target,) = case["targets"]
    site = tuple(target["site"])
    if target["res"] != "ARG" or sorted(target["names"]) != local.NAMES or case["flags"]:
        raise ValueError("unexpected chemistry or mask")
    parent = checked(case["parent"], case["parent_sha"])
    background = json.loads(Path(case["parent"]).with_name("preflight.json").read_bytes())
    if str(site) in background["completed_background"]:
        raise ValueError("generated reference")
    mask = {(*site, n) for n in local.NAMES}
    expected = clean_mask(parent, mask)
    expected = b"".join(l for l in expected.splitlines(True) if not l.startswith(b"REMARK 500"))
    if checked(case["input"], case["source_sha"]) != expected:
        raise ValueError("mask drift")
    atoms = local.inventory(parent)
    return {n: local.xyz(atoms[*site, n]) for n in local.NAMES}


def coverage(root):
    verify_freeze(root)
    panels = json.loads((root / "grid.json").read_bytes())
    choices = read(root / "choices.csv")
    starts = {(r["source_sha"], r["method"]): r["index"] for r in choices}
    if len(starts) != len(choices) or set(starts) != {(d, m) for d in panels for m in METHODS}:
        raise ValueError("incomplete choices")
    weights = training_weights()
    for digest, entry in panels.items():
        case = entry["case"]
        if case["source_sha"] != digest:
            raise ValueError("unexpected case")
        ref = reference(case)
        poses = {i: entry["poses"][i] for i in entry.get("corrected", {}).values()}
        row = dict(
            case=case["label"], source_sha=digest, parent_sha=case["parent_sha"], count=len(poses)
        )
        if poses:
            scores = choose(case, poses, weights)
            errors = np.array([rmsd(poses[k], ref) for k in scores["ids"]])
            row.update(best=errors.min(), hits=int((errors <= 1).sum()))
            for arm in ARMS:
                order = np.argsort(-np.array(scores[arm]), kind="stable")
                if scores["ids"][order[0]] != starts[digest, arm]:
                    raise ValueError("ranking drift")
                hits = np.flatnonzero(errors[order] <= 1)
                row[arm + "_first_hit"] = int(hits[0] + 1) if hits.size else ""
        elif any(starts[digest, m] for m in METHODS):
            raise ValueError("selection outside empty grid")
        yield row


def paired(rows, baseline, trial, failure):
    arms = {
        name: {r["source_sha"]: r for r in rows if r["method"] == name}
        for name in (baseline, trial)
    }
    if not arms[baseline] or arms[baseline].keys() != arms[trial].keys():
        raise ValueError("different masks")
    differences = {}
    for digest, a in arms[baseline].items():
        b = arms[trial][digest]
        if a["case"] != b["case"]:
            raise ValueError("case mismatch")
        if all(r.get("pdb_sha") and not r[failure] for r in (a, b)):
            differences[a["case"]] = float(b["sym_rmsd"]) - float(a["sym_rmsd"])
    return dict(
        baseline=baseline,
        trial=trial,
        phase=failure,
        mutual=len(differences),
        wins=sum(d < 0 for d in differences.values()),
        losses=sum(d > 0 for d in differences.values()),
        mean=statistics.mean(differences.values()) if differences else None,
        deltas=differences,
    )


def report(root, table):
    rows = read(table)
    cases = list(coverage(root))
    expected = {r["source_sha"]: r["case"] for r in cases}
    if {r["method"] for r in rows} != set(METHODS) | {"legacy", "shared-heavy"}:
        raise ValueError("missing method")
    if {r["source_sha"] for r in rows} != expected.keys() or any(
        expected[r["source_sha"]] != r["case"] for r in rows
    ):
        raise ValueError("incomplete evaluation")
    stats = dict(metrics(rows))
    for m, s in stats.items():
        s["exact_hits"] = sum(
            r["method"] == m and bool(r.get("pdb_sha")) and float(r["exact_rmsd"]) <= 1
            for r in rows
        )
    comparisons = [
        ("radial_five", "exposure_five"),
        ("legacy", "exposure_five"),
        ("shared-heavy", "exposure_five"),
        ("radial", "exposure"),
        *((a + "_five", a + "_retain") for a in ARMS),
    ]
    pairs = [paired(rows, b, t, f) for b, t in comparisons for f in ("failed", "after_failed")]
    write(root / "coverage.csv", cases)
    (root / "summary.json").write_text(
        json.dumps(dict(metrics=stats, pairs=pairs), allow_nan=False, indent=2)
    )


if __name__ == "__main__":
    report(*map(Path, sys.argv[1:]))
