"""Private fixed-budget ARG head clustering on saved 1SRL candidates."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.spatial.distance import cdist

from scripts.probe_arg_observed_prior import position, rms, table
from scripts.probe_public_branch_panel import sha
from scripts.probe_solvated_pose_rank import rank

LABEL = "long-1SRL-after-CB-A19"
HEAD = ("NE", "CZ", "NH1", "NH2")


def distances(heads):
    flat = heads.reshape(len(heads), 12)
    swapped = heads[:, [0, 1, 3, 2]].reshape(len(heads), 12)
    return np.minimum(cdist(flat, flat), cdist(flat, swapped)) / 2


def cluster(d, zero, size=9):
    """Input rows must be sorted by pose ID. Slot zero is immutable."""
    centers = [zero]
    while len(centers) < size:
        nearest = d[centers].min(axis=0)
        i = int(nearest.argmax())
        if nearest[i] <= 0:
            raise ValueError("insufficient distinct heads")
        centers.append(i)
    seeds = centers.copy()
    for iteration in range(1, 501):
        labels = d[centers].argmin(axis=0)
        updated = [zero]
        for slot in range(1, size):
            members = np.flatnonzero(labels == slot)
            costs = d[np.ix_(members, members)].sum(axis=1)
            updated.append(int(members[costs.argmin()]))
        if updated == centers:
            return centers, labels, seeds, iteration
        centers = updated
    raise ValueError("medoids did not converge")


def freeze(path, data):
    with path.open("x") as stream:
        json.dump(data, stream, indent=2, allow_nan=False)


def compare(panel, out):
    (case,) = [c for c in json.loads((panel / "plan.json").read_bytes()) if c["label"] == LABEL]
    (target,) = case["targets"]
    source = Path(case["input"]).read_bytes()
    if sha(source) != case["source_sha"] or target["site"] != ["A", "19", ""]:
        raise ValueError("source or site mismatch")
    pool = panel / "pool" / LABEL
    paths = {int(p.parent.name.split("-")[1]): p for p in pool.glob("pose-*-run-1/prepared.pdb")}
    ids = sorted(paths)
    if len(ids) != 1995:
        raise ValueError("unexpected saved pool size")
    heads = []
    for i in ids:
        points = position(paths[i], target["site"], HEAD)
        heads.append([points[k] for k in HEAD])
    d = distances(np.asarray(heads))
    centers, labels, seeds, iterations = cluster(d, ids.index(977))
    chosen = [ids[j] for j in centers]
    freeze(out / "cluster.json", dict(
        rule_sha=sha((out / "rule.md").read_bytes()), seeds=[ids[j] for j in seeds],
        members=chosen, sizes=np.bincount(labels).tolist(), iterations=iterations,
    ))
    original = json.loads((panel / "shortlist" / LABEL / "indices.json").read_bytes())
    if len(original) != 9 or len(set(original)) != 9 or 977 not in original:
        raise ValueError("baseline budget mismatch")
    arms = {"original": original, "cluster": chosen}
    union = sorted(original) + sorted(set(chosen) - set(original))
    _, rows = rank([paths[i] for i in union], source, target)
    scores = dict(zip(union, rows, strict=True))
    orders = {
        arm: sorted((i for i in members if not scores[i]["failed"]),
                    key=lambda i: (scores[i]["energy_kj_mol"], i))
        for arm, members in arms.items()
    }
    freeze(out / "blind.json", dict(arms=arms, orders=orders, scores=scores))
    background = next(i for i in union if not scores[i]["failed"])
    parent = Path(case["parent"])
    if sha(parent.read_bytes()) != case["parent_sha"]:
        raise ValueError("parent mismatch")
    truth = position(parent, target["site"], target["names"])
    errors = {i: float(rms(paths[i], truth, target)) for i in ids}
    hits = [i for i in ids if errors[i] < 1]
    omitted = sorted(set(hits) - set(union))
    if omitted:
        _, (control, *extra) = rank([paths[i] for i in [background, *omitted]], source, target)
        if control["failed"] or not np.isclose(
            control["energy_kj_mol"], scores[background]["energy_kj_mol"], atol=1e-5, rtol=0
        ):
            raise ValueError("background replay mismatch")
        scores.update(zip(omitted, extra, strict=True))
        freeze(out / "retrospective.json", dict(control=control, omitted=extra))
    report = []
    for j, i in enumerate(ids):
        slot = int(labels[j])
        row = scores.get(i, {})
        report.append(dict(
            pose=i, slot=slot, representative=chosen[slot], head_distance=d[j, centers[slot]],
            sym_rmsd=errors[i], original=i in original, cluster=i in chosen,
            passed=not row["failed"] if row else "", obc2=row.get("energy_kj_mol"),
            **{f"{arm}_rank": order.index(i) + 1 if i in order else None
               for arm, order in orders.items()},
        ))
    table(out / "pool.csv", report)
    table(out / "comparison.csv", [r for r in report if r["pose"] in scores])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    compare(args.panel, args.out)
