"""Rebuild four shortlist arms from masked bytes. All arms pay full-grid scoring."""

import gc
import os
import sys
from pathlib import Path
from time import perf_counter

from scripts import ccd_fast, contact_rank
from scripts.contact_fast import weights
from scripts.shortlist_trial import ARMS, old, plans, verify


def search(source, site, arm):
    target = dict(res="ARG", site=list(site), names=old.light.NAMES)
    case = dict(source_sha=old.panel.sha(source), targets=[target])
    rows = old.pool(source, site, case, weights())
    ids = plans(rows)[arm]

    def selected(*_):
        for i in ids:
            row = rows[int(i)]
            pose = dict(zip(old.light.NAMES, row["points"], strict=True))
            yield row["initial"], int(i), row["chi"], pose

    fits, _, _ = ccd_fast._bind(ccd_fast.search, _grid=selected)(source, site)
    scores = {}
    for j in range(0, len(ids), 5):
        part = fits[j : j + 5]
        if all(a["issues"] for a in part):
            continue
        trace = dict(lists={"final": ids[j : j + 5]}, attempts={a["index"]: a for a in part})
        for r in contact_rank.evaluate(trace, source, site, weights()):
            scores[r["index"]] = r["refined_bonus"]
    for fit in fits:
        fit["radial"] = rows[int(fit["index"])]["radial"]
        if not fit["issues"]:
            fit["score"] = scores[fit["index"]]
    best = max((f for f in fits if not f["issues"]), key=lambda f: f["score"], default=None)
    result = old.staged_bytes(case, source, best["candidate"]) if best else None
    if best and old.panel.sha(result) != best["output_sha"]:
        raise ValueError("winner bytes")
    return fits, best, result


def run(ref, pin, out):
    if any(
        os.getenv(k) != "1"
        for k in (
            "OMP_NUM_THREADS",
            "OPENBLAS_NUM_THREADS",
            "OPENMM_CPU_THREADS",
            "VECLIB_MAXIMUM_THREADS",
        )
    ):
        raise ValueError("requires one thread")
    verify(ref, "selection.json", pin)
    out.mkdir()
    rule = """Six later masks. Warm up each arm once on first mask.
    Two rounds in rotating order, reversed in round two for each mask.
    Time search from bytes through winner serialization. Same common
    overhead, including evaluating all four lists and a second seed parse.
    No downstream preparation. Verify every decision against sealed archive."""
    old.save(
        out / "plan.json", dict(pin=pin, rule=rule, code=old.panel.sha(Path(__file__).read_bytes()))
    )
    expected = old.read(ref / "attempts.csv")
    choices = {(r["source_sha"], r["arm"]): r for r in old.read(ref / "winners.csv")}
    six = list(old.masks())[28:]
    if len(six) != 6:
        raise ValueError("six required")
    weights()
    rows = []
    for rep in range(3):
        for j, (case, source, site) in enumerate(six if rep else six[:1]):
            d = case["source_sha"]
            order = ARMS[j % 4 :] + ARMS[: j % 4]
            for arm in order[::-1] if rep == 2 else order:
                gc.collect()
                start = perf_counter()
                fits, best, _ = search(source, site, arm)
                ms = (perf_counter() - start) * 1000
                subset = [r for r in expected if (r["source_sha"], r["arm"]) == (d, arm)]
                for a, b in zip(fits, subset, strict=True):
                    if (
                        a["index"],
                        a["output_sha"],
                        ";".join(a["issues"]),
                        str(a.get("score", "")),
                    ) != (b["index"], b["staged_sha"], b["issues"], b["score"]):
                        raise ValueError("fit changed")
                if (best["index"] if best else "") != choices[d, arm]["index"]:
                    raise ValueError("winner changed")
                rows.append(
                    dict(
                        case=case["label"],
                        rep=rep,
                        arm=arm,
                        ms=round(ms, 3),
                        matched=len(fits),
                        winner=choices[d, arm]["index"],
                    )
                )
    old.write(out / "runs.csv", rows)


if __name__ == "__main__":
    run(Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3]))
