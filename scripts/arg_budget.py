"""Retrospective ARG budgets. Run freeze, then report <printed SHA256>."""

import csv
import json
import math
import sys
from pathlib import Path
from statistics import median

import numpy as np

from scripts import contact_rank
from scripts.shortlist_trial import BASE, FIT, FIT_SHA, PIN, old

ROOT = Path("tmp/arg-budget-01")
REF = Path("docs/research/shortlist-attempts-2026-12-22.csv")
REF_SHA = "ecc4f4ccec3ec2c0d9634116b3cf027f4ac7df1f0ba3120b0317e9524371f8ee"
POSE_SHA = "d7843fa06b1b25d4a089fe9912c44f591265b83aefeb1a23c6779711fc85b4fd"
BUDGETS = ("10", "15", "40", "all")


def read(data):
    return list(csv.DictReader(data.decode().splitlines()))


def write(name, rows):
    with (ROOT / name).open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def score(fits, source, site, weights):
    ids = list(fits)
    scores = {}
    for j in range(0, len(ids), 5):
        part = ids[j : j + 5]
        block = part + ids[: 5 - len(part)]
        if all(fits[i]["issues"] for i in block):
            continue
        data = dict(lists={"final": block}, attempts={i: fits[i] for i in block})
        for r in contact_rank.evaluate(data, source, site, weights):
            i = r["index"]
            if i not in part:
                continue
            value = r["refined_bonus"]
            if i in scores or r["staged_sha"] != fits[i]["output_sha"] or not math.isfinite(value):
                raise ValueError("invalid score")
            scores[i] = value
    if scores.keys() != {i for i in ids if not fits[i]["issues"]}:
        raise ValueError("score coverage")
    return scores


def select(rows, budget):
    pool = rows if budget == "all" else rows[: int(budget)]
    valid = [r for r in pool if r["score"] != ""]
    best = max(valid, key=lambda r: r["score"], default={})
    return dict(
        source_sha=rows[0]["source_sha"],
        budget=budget,
        starts=len(pool),
        valid=len(valid),
        index=best.get("index", ""),
        staged_sha=best.get("staged_sha", ""),
    )


def freeze():
    old.checked(BASE / "freeze.json", PIN)
    trace = old.verify(BASE)
    files = json.loads(old.checked(FIT / "freeze.json", FIT_SHA))["files"]
    weights = np.array(json.loads(old.checked(old.TRAIN, old.TRAIN_SHA))["weights"])
    refs = [r for r in read(old.checked(REF, REF_SHA)) if r["arm"] == "fifteen"]
    attempts, choices = [], []
    for case, source, site in old.masks():
        d = case["source_sha"]
        grid = json.loads(old.checked(FIT / f"{d}.json", files.pop(d)))
        raw = trace[d]["rows"]
        if [r["index"] for r in raw] != list(map(str, range(81))):
            raise ValueError("grid")
        fits = {}
        for r in sorted(raw, key=lambda x: (x["initial"], int(x["index"]))):
            if not r["clear"]:
                continue
            i = r["index"]
            a = grid[int(i)]
            f = a["fit"]
            if (
                i != f["index"]
                or f["initial_overlap"] != r["initial"]
                or "images" in a["issues"]
                or [a["raw"][n] for n in old.light.NAMES] != r["points"]
            ):
                raise ValueError("fit drift")
            fits[i] = dict(f, radial=r["radial"])
        if len(fits) < 15:
            raise ValueError("insufficient clear starts")
        scores = score(fits, source, site, weights)
        rows = [
            dict(
                source_sha=d,
                arm="fifteen",
                position=str(j),
                index=i,
                issues=";".join(f["issues"]),
                staged_sha=f["output_sha"],
                score=str(scores.get(i, "")),
            )
            for j, (i, f) in enumerate(fits.items(), 1)
        ]
        if rows[:15] != [r for r in refs if r["source_sha"] == d]:
            raise ValueError(f"shortlist drift {d}")
        for r in rows:
            del r["arm"]
            r["case"] = case["label"]
            if r["score"]:
                r["score"] = float(r["score"])
        attempts.extend(rows)
        choices.extend(select(rows, b) for b in BUDGETS)
    if files or len(choices) != 136 or len(refs) != 510:
        raise ValueError("coverage")
    ROOT.mkdir()
    write("attempts.csv", attempts)
    write("choices.csv", choices)
    write(
        "freeze.csv",
        [
            dict(name=p.name, sha=old.panel.sha(p.read_bytes()))
            for p in (Path(__file__), ROOT / "attempts.csv", ROOT / "choices.csv")
        ],
    )
    print(old.panel.sha((ROOT / "freeze.csv").read_bytes()))


def report(pin):
    pins = {r["name"]: r["sha"] for r in read(old.checked(ROOT / "freeze.csv", pin))}
    old.checked(__file__, pins["arg_budget.py"])
    attempts = read(old.checked(ROOT / "attempts.csv", pins["attempts.csv"]))
    choices = read(old.checked(ROOT / "choices.csv", pins["choices.csv"]))
    poses = {(r["case"], r["index"]): r for r in read(old.checked(FIT / "poses.csv", POSE_SHA))}
    if len(poses) != 34 * 81:
        raise ValueError("pose coverage")
    results = []
    for c in choices:
        pool = [r for r in attempts if r["source_sha"] == c["source_sha"]][: int(c["starts"])]
        valid = {}
        for r in pool:
            p = poses[r["case"], r["index"]]
            if p["fit_fail"] != r["issues"]:
                raise ValueError("pose mismatch")
            if r["score"]:
                valid[r["index"], r["staged_sha"]] = p
        best = valid[c["index"], c["staged_sha"]] if c["index"] else {}
        result = dict(c, case=pool[0]["case"])
        for metric, field in (("sym", "fit"), ("exact", "fit_exact")):
            result[metric] = best.get(field, "")
            result[metric + "_hit"] = int(bool(best) and float(best[field]) <= 1)
            result[metric + "_available"] = int(any(float(p[field]) <= 1 for p in valid.values()))
        results.append(result)
    write("results.csv", results)
    base = {r["source_sha"]: r for r in results if r["budget"] == "10"}
    summary = []
    for b in BUDGETS:
        group = [r for r in results if r["budget"] == b]
        for m in ("sym", "exact"):
            key = m + "_hit"
            changes = [(r["case"][5:9], r[key] - base[r["source_sha"]][key]) for r in group]
            summary.append(
                dict(
                    budget=b,
                    metric=m,
                    masks=len(group),
                    starts=sum(int(r["starts"]) for r in group),
                    valid=sum(int(r["valid"]) for r in group),
                    hits=sum(r[key] for r in group),
                    available=sum(r[m + "_available"] for r in group),
                    median=median(float(r[m]) for r in group if r[m]),
                    gained=";".join(k for k, v in changes if v > 0),
                    lost=";".join(k for k, v in changes if v < 0),
                )
            )
    write("summary.csv", summary)


if __name__ == "__main__":
    {"freeze": freeze, "report": report}[sys.argv[1]](*sys.argv[2:])
