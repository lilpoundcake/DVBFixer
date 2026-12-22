"""Private refined_bonus search from masked bytes and timed sealed replay."""

import csv
import gc
import json
import os
from pathlib import Path
from time import perf_counter_ns

from scripts import contact_fast as fast
from scripts import contact_rank as rank
from scripts.ccd_rank import checked, light, masks, panel, staged_bytes

BASE = Path("tmp/contact-rank-01")
OUT = Path("tmp/contact-rescore-01")
FREEZE = "9ceac48b9d99d95189cd07f7564c5da867bdf245841c05a5b361ba18e2af6741"
SEALED = "b6b9d693f859461590b9a348b4a1bfac46ff13858971d494360526c86f558566"
ARM = "refined_bonus"


def rescore(source, site, result):
    """Reuse the five fits in shortlist order. Preserve the initial score as r0 - 4*after."""
    attempts, initial, output = result
    ids = [a["index"] for a in attempts]
    if len(ids) != 5 or len(set(ids)) != 5:
        raise ValueError("expected five distinct starts")
    if initial is None:
        if output is not None or any(not a["issues"] for a in attempts):
            raise ValueError("inconsistent refusal")
        return result, [], ""
    digest = panel.sha(source)
    trace = {"lists": {"final": ids}, "attempts": {a["index"]: a for a in attempts}}
    rows = [
        dict(source_sha=digest, **row) for row in rank.evaluate(trace, source, site, fast.weights())
    ]
    choice, margin = rank.winners(rows, ARM)[digest]
    scores = {row["index"]: row for row in rows}
    updated = []
    for a in attempts:
        if not a["issues"]:
            row = scores[a["index"]]
            a = dict(
                a, score=row[ARM], initial_score=row["initial"], r1=row["r1"], count=row["count"]
            )
        updated.append(a)
    best = updated[ids.index(choice["index"])]
    if initial["index"] != best["index"]:
        target = dict(res="ARG", site=list(site), names=light.NAMES)
        case = dict(targets=[target], source_sha=digest)
        output = staged_bytes(case, source, best["candidate"])
    if panel.sha(output) != choice["staged_sha"]:
        raise ValueError("refined_bonus winner serialization changed")
    return (updated, best, output), rows, margin


def search(source, site):
    """Return attempts, refined_bonus winner and staged bytes, like contact_fast.search."""
    return rescore(source, site, fast.search(source, site))[0]


def reference():
    manifest = json.loads(checked(BASE / "freeze.json", FREEZE))
    plan = json.loads(checked(BASE / "plan.json", manifest["plan.json"]))
    checked(rank.__file__, plan["code"])
    if plan["training"] != rank.old.TRAIN_SHA:
        raise ValueError("training changed")
    scores = checked(BASE / "scores.csv", manifest["scores.csv"])
    sealed = checked(BASE / "sealed-winners.csv", SEALED)
    groups = {}
    for row in csv.DictReader(scores.decode().splitlines()):
        groups.setdefault(row["source_sha"], []).append(row)
    winners = {}
    for row in csv.DictReader(sealed.decode().splitlines()):
        key = row["source_sha"], row["arm"]
        if key in winners:
            raise ValueError("duplicate decision")
        winners[key] = row
    if len(groups) != 34 or sum(map(len, groups.values())) != 145:
        raise ValueError("score coverage")
    return groups, winners


def benchmark():
    threads = (
        "OPENMM_CPU_THREADS",
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
    )
    if any(os.getenv(k) != "1" for k in threads):
        raise RuntimeError("single-thread environment required")
    expected, sealed = reference()
    panel_masks = list(masks())
    if len(panel_masks) != 34 or {c["source_sha"] for c, _, _ in panel_masks} != expected.keys():
        raise ValueError("mask coverage")
    fast.weights()

    def run(mask, rep):
        case, source, site = mask
        d = case["source_sha"]
        gc.collect()
        start = perf_counter_ns()
        initial = fast.search(source, site)
        middle = perf_counter_ns()
        result, rows, margin = rescore(source, site, initial)
        end = perf_counter_ns()

        if [{k: str(v) for k, v in row.items()} for row in rows] != expected[d]:
            raise ValueError((d, "score mismatch"))
        initial_margin = rank.winners(rows, "initial")[d][1]
        for arm, (_, winner, data), gap in (
            ("initial", initial, initial_margin),
            (ARM, result, margin),
        ):
            decision = dict(
                arm=arm,
                source_sha=d,
                index=winner["index"],
                staged_sha=panel.sha(data),
                margin=str(gap),
            )
            if decision != sealed[d, arm]:
                raise ValueError((d, arm, "decision mismatch"))
        return [
            case["label"],
            rep,
            round((middle - start) / 1e6, 4),
            round((end - middle) / 1e6, 4),
            round((end - start) / 1e6, 4),
            len(rows),
            initial[1]["index"],
            result[1]["index"],
            result[1]["output_sha"],
        ]

    six = panel_masks[28:]
    with (OUT / "runs.csv").open("x") as fp:
        writer = csv.writer(fp, lineterminator="\n")
        writer.writerow(
            "case rep final_ms rescore_ms total_ms matched initial refined_bonus staged_sha".split()
        )
        writer.writerow(run(six[0], "warm"))
        for rep in (1, 2):
            for mask in six:
                writer.writerow(run(mask, rep))
        for mask in panel_masks[:28]:
            writer.writerow(run(mask, "history"))


if __name__ == "__main__":
    benchmark()
