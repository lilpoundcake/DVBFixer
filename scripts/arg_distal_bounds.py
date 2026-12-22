"""Private paired historical ARG experiment. Run freeze, then report SHA256."""

import csv
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from scripts import arg_medoid as archive
from scripts import ccd_rank as old
from scripts import ten_combined
from scripts.ten_bench import sha, verify

ROOT = Path("tmp/arg-distal-bounds-01")
RULE = """34 historical ARG masks, paired live ten_combined first ten without replacement.
Control verified against archived ten-attempt traces and shortlist. Only optimize LIMIT
for chi3 and chi4 changes from 25 to 40 degrees. Count either absolute optimizer
delta strictly above 25 degrees, overall, passing and selected. Preserve scoring,
weights, H and admission. Seal both arms before reference readback. Direct six-heavy
RMSD <=1 A exact and symmetric (NH exchange), winner and any passing pose; empty
sets miss. Paired gains and losses by mask. Record all refusal reasons. No H rerun."""


def widened():
    search = ten_combined.search
    fast = SimpleNamespace(**vars(search.__globals__["fast"]))
    light = SimpleNamespace(**vars(fast.search.__globals__["light"]))
    limits = light.optimize.__globals__["LIMIT"].copy()
    if not np.array_equal(limits, np.deg2rad([25] * 4 + [3] * 3 + [6] * 3)):
        raise ValueError("unexpected control limits")
    limits[2:4] = np.deg2rad(40)
    light.optimize = fast._bind(light.optimize, LIMIT=limits)
    fast.search = fast._bind(fast.search, light=light)
    return fast._bind(search, fast=fast)


def seal():
    return sha(b"".join((ROOT / f).read_bytes() for f in ("protocol.csv", "attempts.csv")))


def freeze():
    ROOT.mkdir(exist_ok=True)
    archive.write(
        ROOT / "protocol.csv",
        [
            dict(
                rule=RULE,
                code=sha(Path(__file__).read_bytes()),
                training=old.TRAIN_SHA,
                traces=archive.PINS["ten-runs"],
                attempts=archive.PINS["shortlist-attempts"],
            )
        ],
    )
    variant = widened()
    refs = [r for r in archive.read("ten-runs") if r["arm"] == "combined"]
    starts = archive.read("shortlist-attempts")
    rows = []
    for case, data, site in old.masks():
        d = sha(data)
        expected = [
            r
            for r in starts
            if r["source_sha"] == d and r["arm"] == "fifteen" and int(r["position"]) <= 10
        ]
        control = ten_combined.search(data, site)
        runs = [r for r in refs if r["source_sha"] == d]
        if (
            case["source_sha"] != d
            or not runs
            or any(
                verify(control, expected, r) != r["trace"]
                or sum(not f["issues"] for f in control[0]) != int(r["passed"])
                for r in runs
            )
        ):
            raise ValueError("control drift")
        for bound, (fits, best, _) in ((25, control), (40, variant(data, site))):
            trace = sha(json.dumps(fits, sort_keys=True, allow_nan=False).encode())
            for pos, (base, f) in enumerate(zip(control[0], fits, strict=True), 1):
                if any(
                    base[k] != f[k] for k in ("index", "start_sha", "initial_overlap", "radial")
                ):
                    raise ValueError("shortlist drift")
                a, b = f["degrees"][2:4]
                rows.append(
                    dict(
                        case=case["label"],
                        source_sha=d,
                        parent_sha=case["parent_sha"],
                        bound=bound,
                        position=pos,
                        index=f["index"],
                        start_sha=f["start_sha"],
                        staged_sha=f["output_sha"],
                        trace=trace,
                        issues=";".join(f["issues"]),
                        score=f.get("score", ""),
                        winner=int(f is best),
                        chi3_delta=a,
                        chi4_delta=b,
                        outside=int(max(abs(a), abs(b)) > 25),
                        candidate=json.dumps(f["candidate"]),
                    )
                )
    if len(rows) != 680 or len({r["source_sha"] for r in rows}) != 34:
        raise ValueError("coverage")
    archive.write(ROOT / "attempts.csv", rows)
    print(seal())


def summarize(group):
    valid = [r for r in group if not r["issues"]]
    best = max(valid, key=lambda r: float(r["score"]), default=None)
    if any((r["winner"] == "1") != (r is best) for r in group):
        raise ValueError("winner drift")
    result = dict(
        passing=len(valid),
        outside=sum(int(r["outside"]) for r in group),
        passing_outside=sum(int(r["outside"]) for r in valid),
        winner_outside=int(best["outside"]) if best else 0,
    )
    for m in ("sym", "exact"):
        result[m] = best[m] if best else ""
        result[m + "_hit"] = int(best is not None and best[m] <= 1)
        result[m + "_available"] = int(any(r[m] <= 1 for r in valid))
    return result


def report(pin):
    if seal() != pin:
        raise ValueError("seal")
    with (ROOT / "protocol.csv").open() as stream:
        old.checked(__file__, next(csv.DictReader(stream))["code"])
    from scripts.ccd_availability import distances

    with (ROOT / "attempts.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    results, pairs = [], []
    for case, _, site in old.masks():
        d = case["source_sha"]
        subset = [r for r in rows if r["source_sha"] == d]
        if len(subset) != 20 or any(r["parent_sha"] != case["parent_sha"] for r in subset):
            raise ValueError("parent drift")
        parent = old.panel.inventory(old.checked(case["parent"], case["parent_sha"]))
        ref = {n: old.panel.xyz(parent[*site, n]) for n in old.light.NAMES}
        pair = dict(case=case["label"], source_sha=d)
        for bound in ("25", "40"):
            group = [r for r in subset if r["bound"] == bound]
            for r in group:
                r["exact"] = r["sym"] = ""
                if not r["issues"]:
                    r["exact"], r["sym"] = distances(json.loads(r["candidate"]), ref)
                del r["candidate"]
            results.append(dict(**pair, bound=bound, **summarize(group)))
        before, after = results[-2:]
        for k in ("sym_hit", "exact_hit", "sym_available", "exact_available"):
            pair[k] = after[k] - before[k]
        pairs.append(pair)
    archive.write(ROOT / "heavy.csv", rows)
    archive.write(ROOT / "results.csv", results)
    archive.write(ROOT / "pairs.csv", pairs)


if __name__ == "__main__":
    {"freeze": freeze, "report": report}[sys.argv[1]](*sys.argv[2:])
