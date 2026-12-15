"""Compare matched ARG shortlists on saved candidates, with common OBC2 scores."""

import argparse
import json
from pathlib import Path

from scripts.probe_arg_observed_prior import position, rms, table
from scripts.probe_public_branch_panel import sha
from scripts.probe_solvated_pose_rank import rank


def diverse(trials, ordered, zero, size):
    chosen = list(dict.fromkeys([zero, ordered[0]]))
    for i in ordered:
        if len(chosen) == size:
            break
        if all(
            max(
                abs((a - b + 180) % 360 - 180)
                for a, b in zip(trials[i]["angles"], trials[j]["angles"], strict=True)
            )
            >= 30
            for j in chosen
        ):
            chosen.append(i)
    if len(chosen) != size:
        raise ValueError("insufficient distinct candidates")
    return chosen


def compare(panel, label, out):
    (case,) = [c for c in json.loads((panel / "plan.json").read_bytes()) if c["label"] == label]
    (target,) = case["targets"]
    source = Path(case["input"]).read_bytes()
    if target["res"] != "ARG" or sha(source) != case["source_sha"]:
        raise ValueError("unexpected source or target")
    pool = panel / "pool" / label
    trials = json.loads((pool / "selection.json").read_bytes())["trials"]
    ordered = sorted(
        (i for i, t in enumerate(trials) if "energy_kj_mol" in t),
        key=lambda i: (trials[i]["energy_kj_mol"], i),
    )
    (zero,) = [i for i in ordered if not any(trials[i]["angles"])]
    original = list(dict.fromkeys([*ordered[:8], zero]))
    if original != json.loads((panel / "shortlist" / label / "indices.json").read_bytes()):
        raise ValueError("original shortlist mismatch")
    lists = {"energy": original, "diverse": diverse(trials, ordered, zero, len(original))}
    out.mkdir()
    (out / "lists.json").write_text(json.dumps(lists))
    # Match the order/background of the original energy ranking, score overlap once.
    indices = sorted(original) + sorted(set(lists["diverse"]) - set(original))
    paths = [pool / f"pose-{i}-run-1/prepared.pdb" for i in indices]
    _, rows = rank(paths, source, target)
    winners = {}
    for arm, members in lists.items():
        winners[arm] = min(
            (row["energy_kj_mol"], i)
            for i, row in zip(indices, rows, strict=True)
            if i in members and not row["failed"]
        )[1]
    (out / "blind.json").write_text(json.dumps({"winners": winners, "rows": rows}, indent=2))
    parent = Path(case["parent"])
    if sha(parent.read_bytes()) != case["parent_sha"]:
        raise ValueError("parent mismatch")
    truth = position(parent, target["site"], target["names"])
    results = []
    for i, path, row in zip(indices, paths, rows, strict=True):
        results.append(
            dict(
                case=label,
                candidate=i,
                energy_list=i in original,
                diverse_list=i in lists["diverse"],
                passed=not row["failed"],
                energy_winner=i == winners["energy"],
                diverse_winner=i == winners["diverse"],
                obc2=row.get("energy_kj_mol"),
                sym_rmsd=rms(path, truth, target),
            )
        )
    table(out / "comparison.csv", results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", type=Path)
    parser.add_argument("label")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    compare(args.panel, args.label, args.output)
