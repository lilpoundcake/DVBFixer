"""Private historical ARG diagnostic: plan, freeze, report SHA256."""

import csv
import json
import os
import sys
from collections import Counter
from pathlib import Path

import numpy as np

from scripts import arg_medoid as archive
from scripts import ccd_rank as old
from scripts import ten_combined, ten_kernel
from scripts.ten_bench import THREADS, sha, verify

ROOT = Path("tmp/arg-periodic-fit-01")
FILES = (Path(__file__), Path("tests/test_arg_periodic_fit.py"))
RULE = """34 historical ARG masks only. Paired live ten_combined first ten of fifteen,
no replacement. Check 340 controls against archived shortlist, winners and full
traces. Match ordered start hashes, grid indices, chi, overlap and radial.
Periodic arm only: add 0.25 sum(1-cos(3*x[:4])) to solver, radians from staged
start; gradient 0.75 sin(3*x[:4]), zero elsewhere. Central differences h=1e-6,
max absolute error <1e-8 for added term. Keep rounded original after, admission,
stable max refined_bonus. No downstream H or Probe. Seal choices before parents.
Direct six-heavy RMSD <=1 A exact and symmetric (NH exchange), any passing and
winner. Empty misses. Report paired mask transitions, refusals and reasons."""


def save(name, value):
    with (ROOT / name).open("x") as stream:
        print(json.dumps(value, indent=2, allow_nan=False), file=stream)


def plan():
    ROOT.mkdir(exist_ok=True)
    if (ROOT / "protocol.json").exists():
        raise FileExistsError("already planned")
    for path in FILES:
        (ROOT / path.name).write_bytes(path.read_bytes())
    save(
        "protocol.json",
        dict(
            rule=RULE,
            code={p.name: sha(p.read_bytes()) for p in FILES},
            training=old.TRAIN_SHA,
            pins=archive.PINS,
        ),
    )


def check():
    code = json.loads((ROOT / "protocol.json").read_bytes())["code"]
    for path in FILES:
        old.checked(path, code[path.name])
        old.checked(ROOT / path.name, code[path.name])


def penalty(x):
    phase = 3 * x[:4]
    grad = np.zeros_like(x)
    grad[:4] = 0.75 * np.sin(phase)
    return 0.25 * (1 - np.cos(phase)).sum(), grad


def periodic(frame, cuts, fixed):
    transform, score, original = ten_kernel.objective(frame, cuts, fixed)

    def fun(x):
        value, gradient = original(x)
        delta, extra = penalty(x)
        return value + delta, gradient + extra

    # optimize evaluates before at zero and after via score on rounded points.
    return transform, score, fun


def gradient_error():
    errors = []
    for x in (np.zeros(10), np.linspace(-0.4, 0.4, 10), np.linspace(0.35, -0.5, 10)):
        numeric = [(penalty(x + h)[0] - penalty(x - h)[0]) / 2e-6 for h in np.eye(10) * 1e-6]
        errors.append(float(np.max(np.abs(penalty(x)[1] - numeric))))
    return max(errors)


def seal():
    return sha(
        b"".join(
            (ROOT / f).read_bytes()
            for f in ("protocol.json", "checks.json", "attempts.csv", "choices.csv")
        )
    )


def freeze():
    check()
    error = gradient_error()
    if error >= 1e-8 or any(os.getenv(k) != "1" for k in THREADS):
        raise ValueError("gradient or threads")
    variant = ten_combined.build(periodic)
    runs = [r for r in archive.read("ten-runs") if r["arm"] == "combined"]
    starts = archive.read("shortlist-attempts")
    rows, choices = [], []
    for case, data, site in old.masks():
        d = sha(data)
        expected = [
            r
            for r in starts
            if r["source_sha"] == d and r["arm"] == "fifteen" and int(r["position"]) <= 10
        ]
        refs = [r for r in runs if r["source_sha"] == d]
        control = ten_combined.search(data, site)
        if (
            case["source_sha"] != d
            or not refs
            or any(
                verify(control, expected, r) != r["trace"]
                or sum(not f["issues"] for f in control[0]) != int(r["passed"])
                for r in refs
            )
        ):
            raise ValueError("control drift")
        for arm, (fits, best, output) in (("control", control), ("periodic", variant(data, site))):
            key = dict(case=case["label"], source_sha=d, parent_sha=case["parent_sha"], arm=arm)
            if best is not max(
                (f for f in fits if not f["issues"]), key=lambda f: f["score"], default=None
            ):
                raise ValueError("winner drift")
            choices.append(
                dict(
                    **key,
                    index=best["index"] if best else "",
                    staged_sha=sha(output) if best else "",
                )
            )
            for pos, (base, f) in enumerate(zip(control[0], fits, strict=True), 1):
                if any(
                    base[k] != f[k]
                    for k in ("index", "chi", "start_sha", "initial_overlap", "radial", "before")
                ):
                    raise ValueError("start drift")
                rows.append(
                    dict(
                        **key,
                        position=pos,
                        index=f["index"],
                        start_sha=f["start_sha"],
                        staged_sha=f["output_sha"],
                        issues=";".join(f["issues"]),
                        after=f["after"],
                        score=f.get("score", ""),
                        winner=int(f is best),
                        degrees=json.dumps(f["degrees"]),
                        candidate=json.dumps(f["candidate"]),
                    )
                )
    if len(rows) != 680 or len({r["source_sha"] for r in rows}) != 34:
        raise ValueError("coverage")
    check()
    archive.write(ROOT / "attempts.csv", rows)
    archive.write(ROOT / "choices.csv", choices)
    save(
        "checks.json",
        dict(
            gradient_error=error,
            archived_attempts=len(rows) // 2,
            matched_starts=len(rows) // 2,
            choices_sha=sha((ROOT / "choices.csv").read_bytes()),
        ),
    )
    pin = seal()
    save("seal.json", pin)
    print(pin)


def summarize(group):
    valid = [r for r in group if not r["issues"]]
    best = max(valid, key=lambda r: float(r["score"]), default=None)
    if len(group) != 10 or any((r["winner"] == "1") != (r is best) for r in group):
        raise ValueError("winner mismatch")
    result = dict(passing=len(valid), index=best["index"] if best else "")
    for m in ("sym", "exact"):
        result[m] = best[m] if best else ""
        result[m + "_hit"] = int(best is not None and best[m] <= 1)
        result[m + "_available"] = int(any(r[m] <= 1 for r in valid))
    return result


def report(pin):
    check()
    if pin != seal() or pin != json.loads((ROOT / "seal.json").read_bytes()):
        raise ValueError("seal")
    from scripts.ccd_availability import distances

    with (ROOT / "attempts.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    results, pairs = [], []
    metrics = ("sym_hit", "exact_hit", "sym_available", "exact_available")
    arms = ("control", "periodic")
    for case, _, site in old.masks():
        d = case["source_sha"]
        subset = [r for r in rows if r["source_sha"] == d]
        if len(subset) != 20 or any(r["parent_sha"] != case["parent_sha"] for r in subset):
            raise ValueError("parent mismatch")
        parent = old.panel.inventory(old.checked(case["parent"], case["parent_sha"]))
        ref = {n: old.panel.xyz(parent[*site, n]) for n in old.light.NAMES}
        pair = dict(case=case["label"], source_sha=d)
        for arm in arms:
            group = [r for r in subset if r["arm"] == arm]
            for r in group:
                r["exact"] = r["sym"] = ""
                if not r["issues"]:
                    r["exact"], r["sym"] = distances(json.loads(r["candidate"]), ref)
            results.append(dict(**pair, arm=arm, **summarize(group)))
        a, b = results[-2:]
        pair["changed_index"] = int(a["index"] != b["index"])
        for k in metrics:
            pair[k] = f"{a[k]}->{b[k]}"
        pairs.append(pair)
    summary = dict(
        pairs={k: Counter(p[k] for p in pairs) for k in metrics},
        changed_index=sum(p["changed_index"] for p in pairs),
    )
    for arm in arms:
        masks = [r for r in results if r["arm"] == arm]
        failed = [r for r in rows if r["arm"] == arm and r["issues"]]
        summary[arm] = dict(
            refused=len(failed),
            empty=sum(not r["passing"] for r in masks),
            reasons=Counter(r["issues"] for r in failed),
            **{k: sum(r[k] for r in masks) for k in metrics},
        )
    archive.write(ROOT / "heavy.csv", rows)
    archive.write(ROOT / "results.csv", results)
    archive.write(ROOT / "pairs.csv", pairs)
    save("summary.json", summary)
    print(summary)


if __name__ == "__main__":
    {"plan": plan, "freeze": freeze, "report": report}[sys.argv[1]](*sys.argv[2:])
