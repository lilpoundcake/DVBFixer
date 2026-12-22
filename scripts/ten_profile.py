"""Measure the historical ten-start control in two fresh processes."""

import cProfile
import gc
import json
import os
import pstats
import resource
import subprocess
import sys
from pathlib import Path
from statistics import median
from time import perf_counter

from scripts import adaptive_live, ccd_fast
from scripts.adaptive_pair import PINS, PLAN, old, ten_plans

OUT = Path("tmp/ten-profile-01")
FIXED = Path("docs/research/adaptive-fixed-2026-12-22.csv")
MODES = ("plain", "profile")


def label(key):
    filename, line, name = key
    return f"{Path(filename).name}:{line}:{name}"


def report(profiler):
    stats = pstats.Stats(profiler)
    functions, edges = {}, {}
    for key, (cc, nc, tt, ct, callers) in stats.stats.items():
        if key[2] == "<method 'disable' of '_lsprof.Profiler' objects>":
            continue
        functions["", label(key)] = nc, cc, tt, ct
        for caller, values in callers.items():
            # cProfile caller tuples put total calls before primitive calls.
            edges[label(caller), label(key)] = values
    rows = []
    for group in (functions, edges):
        selected = {}
        for metric in (3, 2):
            for key in sorted(group, key=lambda k: group[k][metric], reverse=True)[:20]:
                selected[key] = group[key]
        for (caller, function), (calls, primitive, tt, ct) in selected.items():
            rows.append(
                dict(
                    caller=caller,
                    function=function,
                    calls=calls,
                    primitive=primitive,
                    self_s=round(tt, 6),
                    cum_s=round(ct, 6),
                )
            )
    old.write(OUT / "profile.csv", rows)
    return dict(calls=stats.total_calls, primitive=stats.prim_calls, self_s=stats.total_tt)


def run(mode):
    prior = json.loads(old.checked(Path("tmp/adaptive-live-01/plan.json"), PLAN))
    old.checked(adaptive_live.__file__, prior["code"])
    old.checked(FIXED, PINS["fixed"])
    refs = [r for r in old.read(FIXED) if r["starts"] == "10"]
    expected = {r["source_sha"]: r for r in refs}
    masks = [(case["source_sha"], source, site) for case, source, site in old.masks()]
    ids = [m[0] for m in masks]
    if (
        len(refs) != 34
        or len(expected) != 34
        or ids != prior["sources"]
        or set(ids) != expected.keys()
    ):
        raise ValueError("historical mask mismatch")
    search = ccd_fast._bind(adaptive_live.search, plans=ten_plans)
    adaptive_live.weights()

    def measure(mask, profiler=None):
        digest, source, site = mask
        gc.collect()
        start = perf_counter()
        if profiler is None:
            fits, best, result = search(source, site, "ten")
        else:
            fits, best, result = profiler.runcall(search, source, site, "ten")
        elapsed = perf_counter() - start
        row = dict(
            source_sha=digest,
            starts=len(fits),
            index=best["index"] if best else "",
            staged_sha=old.panel.sha(result) if result is not None else "",
            seconds=elapsed,
        )
        if any(str(row[k]) != expected[digest][k] for k in ("starts", "index", "staged_sha")):
            raise ValueError(f"winner mismatch: {digest}")
        return row

    measure(masks[0])
    profiler = cProfile.Profile() if mode == "profile" else None
    rows = [measure(mask, profiler) for mask in masks]
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    times = [r["seconds"] for r in rows]
    summary = dict(
        verified=len(rows),
        seconds=sum(times),
        median_s=median(times),
        peak_mib=peak / (2**20 if sys.platform == "darwin" else 1024),
    )
    old.write(OUT / f"{mode}-runs.csv", rows)
    if profiler is not None:
        summary.update(report(profiler))
    old.save(OUT / f"{mode}.json", summary)
    print(mode, summary)


if __name__ == "__main__":
    threads = (
        "OPENMM_CPU_THREADS",
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
    )
    if any(os.getenv(k) != "1" for k in threads):
        raise ValueError("requires one thread")
    if len(sys.argv) == 1:
        OUT.mkdir()
        old.save(
            OUT / "plan.json",
            dict(
                prior=PLAN,
                fixed=PINS["fixed"],
                modes=MODES,
                warmup="first mask once unprofiled per process, excluded",
                code=old.panel.sha(Path(__file__).read_bytes()),
            ),
        )
        for mode in MODES:
            subprocess.run([sys.executable, __file__, mode], check=True)
    elif sys.argv[1:] in ([m] for m in MODES):
        run(sys.argv[1])
    else:
        raise SystemExit("usage: python scripts/ten_profile.py")
