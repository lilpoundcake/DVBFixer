"""Reversible process order, one measured pass per fresh macOS worker."""

import csv
import gc
import hashlib
import json
import os
import resource
import subprocess
import sys
from pathlib import Path
from time import perf_counter_ns

import psutil

RULE = """Same 34 historical masked inputs, one warmup on first per process.
Two rounds: reverse arm and mask order in second. Verify all ten attempts
against archived position/index/score/issues/SHA and all winners. Compare
full live traces with control including analytical H, solver and image gaps.
Masked bytes to serialized heavy output. Exclude GC, checks and downstream.
Practical target >=10% reduction in total and median paired time ratio
in each round. Peak RSS includes imports. Background load uncontrolled."""
THREADS = (
    "OPENMM_CPU_THREADS",
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def implementation(arm):
    if arm == "control":
        from scripts import adaptive_live, adaptive_pair, ccd_fast

        run = ccd_fast._bind(adaptive_live.search, plans=adaptive_pair.ten_plans)
        return lambda source, site: run(source, site, "ten")
    if arm == "grid":
        from scripts.ten_grid import search

        return search
    if arm == "kernel":
        from scripts.ten_kernel import search

        return search
    if arm == "combined":
        from scripts.ten_combined import search

        return search
    raise ValueError(arm)


def verify(result, attempts, winner):
    fits, best, output = result
    for pos, (fit, r) in enumerate(zip(fits, attempts, strict=True), 1):
        actual = (
            str(pos),
            fit["index"],
            fit["output_sha"],
            ";".join(fit["issues"]),
            str(fit.get("score", "")),
        )
        if actual != tuple(r[k] for k in ("position", "index", "staged_sha", "issues", "score")):
            raise ValueError((actual, r))
        if len(fit["candidate"]) != 6 or len(fit["hydrogens"]) != 11:
            raise ValueError("unexpected atom count")
    if (
        len(fits) != 10
        or not best
        or (best["index"], sha(output)) != (winner["index"], winner["staged_sha"])
    ):
        raise ValueError("winner")
    return sha(json.dumps(fits, sort_keys=True, allow_nan=False).encode())


def worker(root, arm, rep):
    from scripts import adaptive_live, adaptive_pair
    from scripts.shortlist_trial import old

    process = psutil.Process()
    run = implementation(arm)
    masks = list(old.masks())
    paths = Path("docs/research")
    a = paths / "shortlist-attempts-2026-12-22.csv"
    b = paths / "adaptive-fixed-2026-12-22.csv"
    old.checked(a, adaptive_live.PINS["attempts"])
    old.checked(b, adaptive_pair.PINS["fixed"])
    winners = {r["source_sha"]: r for r in old.read(b) if r["starts"] == "10"}
    if len(masks) != 34 or {m[0]["source_sha"] for m in masks} != winners.keys():
        raise ValueError("coverage")
    attempts = {d: [] for d in winners}
    for r in old.read(a):
        if r["arm"] == "fifteen" and int(r["position"]) <= 10:
            attempts[r["source_sha"]].append(r)
    start_rss = process.memory_info().rss
    with (root / f"{arm}-{rep}.csv").open("x") as stream:
        for i, (case, source, site) in enumerate(masks[:1] + (masks if rep == 1 else masks[::-1])):
            d = case["source_sha"]
            gc.collect()
            start = perf_counter_ns()
            result = run(source, site)
            elapsed = perf_counter_ns() - start
            trace = verify(result, attempts[d], winners[d])
            row = dict(
                arm=arm,
                rep=rep,
                position=i,
                source_sha=d,
                ms=elapsed / 1e6,
                baseline_MiB=start_rss / 2**20,
                peak_MiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**20,
                pid=os.getpid(),
                passed=sum(not f["issues"] for f in result[0]),
                index=result[1]["index"],
                staged_sha=sha(result[2]),
                trace=trace,
            )
            if not i:
                writer = csv.DictWriter(stream, fieldnames=row, lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            stream.flush()
            del result


def bench(root, arms):
    if sys.platform != "darwin" or any(os.environ.get(k) != "1" for k in THREADS):
        raise ValueError("requires single-thread macOS")
    root.mkdir()
    files = [
        Path(__file__),
        *(Path("scripts") / f"ten_{arm}.py" for arm in arms if arm != "control"),
    ]
    plan = dict(
        rule=RULE,
        arms=arms,
        code={p.name: sha(p.read_bytes()) for p in files},
        load=os.getloadavg(),
    )
    (root / "plan.json").write_text(json.dumps(plan, indent=2))
    rows = []
    traces = {}
    for rep in (1, 2):
        for arm in arms if rep == 1 else arms[::-1]:
            subprocess.run(
                [sys.executable, "-m", "scripts.ten_bench", "worker", str(root), arm, str(rep)],
                check=True,
            )
            with (root / f"{arm}-{rep}.csv").open() as stream:
                batch = list(csv.DictReader(stream))
            if len(batch) != 35:
                raise ValueError("incomplete")
            for r in batch:
                if traces.setdefault(r["source_sha"], r["trace"]) != r["trace"]:
                    raise ValueError(("trace drift", r))
            rows.extend(batch)
            print(
                arm, rep, sum(float(r["ms"]) for r in batch[1:]), batch[-1]["peak_MiB"], flush=True
            )
    with (root / "runs.csv").open("x") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    if sys.argv[1] == "worker":
        worker(Path(sys.argv[2]), sys.argv[3], int(sys.argv[4]))
    else:
        bench(Path(sys.argv[1]), ["control", *sys.argv[2:]])
