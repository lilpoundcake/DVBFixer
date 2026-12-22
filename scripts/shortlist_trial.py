"""Screened CCD81: freeze start lists separately from final scoring and readback."""

import json
import math
import sys
from pathlib import Path

import numpy as np

from scripts.contact_rank import BASE, PIN, old

FIT = Path("tmp/ccd-availability-01")
FIT_SHA = "4dd5e861b950baf782be31ec876515c38afb02846f9a012dfcda15730744f988"
ARMS = ("five", "rescue", "spread", "fifteen")
RULE = """34 retrospective masks. Rebuild the 81 raw points from masked bytes.
Initial crystal clearance mandatory. Stable order by initial steric then numeric ID.
Primary rescue vs five: first three steric, then best two remaining clear by
initial radial - 0.5*initial steric, ties by steric order. Secondary spread:
same three then greedy maximin direct symmetric six-atom RMSD among the next
twelve. Budget control fifteen. Apply the same frozen refined_bonus to every
passing fit. Ties by list order. No replacements after failures. Full analytical
hits across all masks incl failures; separately measure attainable close poses,
broad and quality, exact, gains/losses, panels and sensitivity to related cases."""


def distance(a, b):
    p, q = np.asarray(a), np.asarray(b)
    if p.shape != (6, 3) or q.shape != p.shape or not np.isfinite([p, q]).all():
        raise ValueError("invalid ARG points")
    return min(np.linalg.norm(p - v) for v in (q, q[[0, 1, 2, 3, 5, 4]])) / math.sqrt(6)


def plans(rows):
    ordered = sorted((r for r in rows if r["clear"]), key=lambda r: (r["initial"], int(r["index"])))
    if len(ordered) < 15 or len({r["index"] for r in ordered}) != len(ordered):
        raise ValueError("incomplete screened grid")
    spread = ordered[:3]
    pool = ordered[3:15]
    for _ in range(2):
        nxt = max(pool, key=lambda r: min(distance(r["points"], v["points"]) for v in spread))
        spread.append(nxt)
        pool.remove(nxt)
    rescue = ordered[:3] + sorted(ordered[3:], key=lambda r: 0.5 * r["initial"] - r["radial"])[:2]
    return {
        arm: [r["index"] for r in subset]
        for arm, subset in zip(ARMS, (ordered[:5], rescue, spread, ordered[:15]), strict=True)
    }


def seal(root, files, name):
    old.save(root / name, {f: old.panel.sha((root / f).read_bytes()) for f in files})
    print(old.panel.sha((root / name).read_bytes()))


def verify(root, name, pin):
    for f, d in json.loads(old.checked(root / name, pin)).items():
        old.checked(root / f, d)
    old.checked(__file__, json.loads((root / "protocol.json").read_bytes())["code"])


def freeze(root):
    root.mkdir()
    old.checked(BASE / "freeze.json", PIN)
    old.save(
        root / "protocol.json",
        dict(
            rule=RULE,
            code=old.panel.sha(Path(__file__).read_bytes()),
            training=old.TRAIN_SHA,
            base=PIN,
            fit=FIT_SHA,
        ),
    )
    weights = np.array(json.loads(old.checked(old.TRAIN, old.TRAIN_SHA))["weights"])
    lists = {}
    for case, source, site in old.masks():
        d = case["source_sha"]
        rows = old.pool(source, site, dict(source_sha=d, targets=case["targets"]), weights)
        lists[d] = plans(rows)
    if len(lists) != 34:
        raise ValueError("coverage")
    old.save(root / "lists.json", lists)
    seal(root, ["lists.json", "protocol.json"], "freeze.json")


def choose(root, pin):
    from scripts import contact_rank

    verify(root, "freeze.json", pin)
    trace = old.verify(BASE)
    lists = json.loads((root / "lists.json").read_bytes())
    manifest = json.loads(old.checked(FIT / "freeze.json", FIT_SHA))
    weights = np.array(json.loads(old.checked(old.TRAIN, old.TRAIN_SHA))["weights"])
    attempts, picks = [], []
    for case, source, site in old.masks():
        d = case["source_sha"]
        rows = json.loads(old.checked(FIT / f"{d}.json", manifest["files"][d]))
        if lists[d] != plans(trace[d]["rows"]) or lists[d]["five"] != trace[d]["lists"]["final"]:
            raise ValueError("changed lists")
        for arm, ids in lists[d].items():
            valid = []
            for pos, i in enumerate(ids):
                row = rows[int(i)]
                a = row["fit"]
                raw = trace[d]["rows"][int(i)]
                if (
                    a["index"] != i
                    or not raw["clear"]
                    or "images" in row["issues"]
                    or [row["raw"][n] for n in old.light.NAMES] != raw["points"]
                    or a["initial_overlap"] != raw["initial"]
                ):
                    raise ValueError("grid drift")
                attempts.append(
                    dict(
                        source_sha=d,
                        arm=arm,
                        position=pos + 1,
                        index=i,
                        issues=";".join(a["issues"]),
                        staged_sha=a["output_sha"],
                        score="",
                    )
                )
            # The frozen scorer consumes five IDs, including refused positions.
            for j in range(0, len(ids), 5):
                part = ids[j : j + 5]
                selected = {
                    i: dict(rows[int(i)]["fit"], radial=trace[d]["rows"][int(i)]["radial"])
                    for i in part
                }
                if all(a["issues"] for a in selected.values()):
                    continue
                valid.extend(
                    contact_rank.evaluate(
                        dict(lists={"final": part}, attempts=selected), source, site, weights
                    )
                )
            scores = {r["index"]: r["refined_bonus"] for r in valid}
            for a in attempts[-len(ids) :]:
                a["score"] = scores.get(a["index"], "")
            best = max(valid, key=lambda r: r["refined_bonus"], default=None)
            picks.append(
                dict(
                    source_sha=d,
                    index=best["index"] if best else "",
                    staged_sha=best["staged_sha"] if best else "",
                    arm=arm,
                )
            )
    old.write(root / "attempts.csv", attempts)
    old.write(root / "winners.csv", picks)
    seal(root, ["protocol.json", "lists.json", "attempts.csv", "winners.csv"], "selection.json")


if __name__ == "__main__":
    {"freeze": freeze, "choose": choose}[sys.argv[1]](Path(sys.argv[2]), *sys.argv[3:])
