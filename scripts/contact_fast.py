"""Private masked ARG search and paired replay of the retained CCD81 panel."""

import csv
import gc
import json
import math
import os
import resource
import sys
from functools import cache
from itertools import islice
from pathlib import Path
from time import perf_counter_ns
from types import SimpleNamespace

import numpy as np
import psutil

from scripts import ccd_fast as fast
from scripts import ccd_rank as rank
from scripts.ccd_fast import light, panel

ARCHIVE = Path("tmp/ccd-rank-01")
FREEZE = "c7dadbcf0146145d4e2e08d14a1a01cfd08a73949a5651e7d22981f596d00d9d"


@cache
def weights():
    training = json.loads(rank.checked(rank.TRAIN, rank.TRAIN_SHA))
    if training["edges"] != rank.EDGES:
        raise ValueError("radial bins")
    values = np.asarray(training["weights"])
    values.flags.writeable = False
    return values


def shortlist(grid, source, site, seed, timings):
    if len(grid) != 81 or any(not math.isfinite(row[0]) for row in grid):
        raise ValueError("invalid CCD81 grid")
    ordered = sorted(grid)
    start = perf_counter_ns()
    points = np.array([[pose[n] for n in light.NAMES] for _, _, _, pose in ordered])
    # clear_indices yields in input order. Keep full-grid reach for fixed images,
    # but stop the individual self-image tests as soon as the shortlist is full.
    clear = rank.clear_indices(source, points, panel.inventory(seed), site)
    ids = list(islice(clear, 5))
    middle = perf_counter_ns()
    selected = [ordered[i] for i in ids]
    radial = {}
    if ids:
        features = rank.features(points[ids], rank.atoms(source), site)
        values = (features * weights()).sum(axis=(1, 2, 3))
        if not np.isfinite(values).all():
            raise ValueError("invalid radial score")
        radial = {str(r[1]): float(v) for r, v in zip(selected, values, strict=True)}
    timings.update(screen_ms=(middle - start) / 1e6, radial_ms=(perf_counter_ns() - middle) / 1e6)
    return selected, radial


def search(source, site, timings=None):
    """Same return contract as ccd_fast.search, using the final-only radial rule."""
    seed = None
    radial = {}

    def environment(data, requested):
        nonlocal seed
        seed = data
        return light.environment(data, requested)

    def screen(grid):
        selected, scores = shortlist(grid, source, site, seed, {} if timings is None else timings)
        radial.update(scores)
        return selected

    # Substitute only the local sort before _grid's [:5]. Reuse the full
    # in-memory solver, including both serialization checks and final audits.
    grid = fast._bind(fast._grid, sorted=screen)
    local = SimpleNamespace(**(vars(light) | {"environment": environment}))
    solve = fast._bind(fast.search, _grid=grid, light=local)
    attempts, steric, output = solve(source, site)
    by_id = {a["index"]: a for a in attempts}
    if list(by_id) != list(radial):
        raise ValueError("shortlist changed")
    for i, a in by_id.items():
        a["radial"] = radial[i]
        if not a["issues"]:
            a["score"] = radial[i] - 4 * a["after"]
    best = by_id.get(rank.select(list(by_id), by_id, "final"))
    if best is not steric:
        target = dict(res="ARG", site=list(site), names=light.NAMES)
        case = dict(targets=[target], source_sha=panel.sha(source))
        output = rank.staged_bytes(case, source, best["candidate"])
    if best and panel.sha(output) != best["output_sha"]:
        raise ValueError("winner serialization changed")
    return attempts, best, output


def verify(result, trace, arm):
    attempts, best, output = result
    ids = trace["lists"][arm]
    if len(ids) != 5 or [a["index"] for a in attempts] != ids:
        raise ValueError("shortlist mismatch")
    for a in attempts:
        expected = trace["attempts"][a["index"]]
        if len(a["candidate"]) != 6 or len(a["hydrogens"]) != 11:
            raise ValueError("atom count")
        for key in ("candidate", "hydrogens", "issues", "start_sha", "output_sha"):
            if a[key] != expected[key]:
                raise ValueError((arm, a["index"], key))
        if arm == "final" and a["radial"] != expected["radial"]:
            raise ValueError("radial mismatch")
    winner = trace["winners"][arm]
    digest = trace["attempts"][winner]["output_sha"] if winner else None
    if (best["index"] if best else "") != winner or (
        panel.sha(output) if output is not None else None
    ) != digest:
        raise ValueError("decision mismatch")


def benchmark(root):
    threads = (
        "OPENMM_CPU_THREADS",
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
    )
    if sys.platform != "darwin" or any(os.getenv(k) != "1" for k in threads):
        raise RuntimeError("requires single-thread macOS")
    rank.checked(ARCHIVE / "freeze.json", FREEZE)
    trace = rank.verify(ARCHIVE)
    masks = list(rank.masks())
    if (
        len(masks) != 34
        or len(trace) != 34
        or {c["source_sha"] for c, _, _ in masks} != trace.keys()
    ):
        raise ValueError("panel coverage")
    six = masks[28:]
    weights()
    process = psutil.Process()

    def run(mask, arm, rep, position):
        case, source, site = mask
        times = {}
        gc.collect()
        pre = process.memory_info().rss
        start = perf_counter_ns()
        result = fast.search(source, site) if arm == "steric" else search(source, site, times)
        elapsed = (perf_counter_ns() - start) / 1e6
        post = process.memory_info().rss
        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        verify(result, trace[case["source_sha"]], arm)
        attempts, best, _ = result
        writer.writerow(
            [
                case["label"],
                rep,
                position,
                arm,
                round(elapsed, 3),
                *(round(times[k], 3) if k in times else "" for k in ("screen_ms", "radial_ms")),
                *(round(v / 2**20, 2) for v in (pre, post, peak)),
                "/".join(a["index"] for a in attempts),
                len(attempts),
                best["index"] if best else "refused",
            ]
        )
        fp.flush()

    with (root / "runs.csv").open("x") as fp:
        writer = csv.writer(fp, lineterminator="\n")
        writer.writerow(
            "case rep pos arm ms screen_ms radial_ms pre_MiB post_MiB peak_MiB starts matched winner".split()
        )
        arms = ("steric", "final")
        for pos, arm in enumerate(arms):
            run(six[0], arm, "warm", pos)
        for rep in range(2):
            for j, mask in enumerate(six):
                for pos, arm in enumerate(arms[::-1] if (rep + j) % 2 else arms):
                    run(mask, arm, rep + 1, pos)
        for mask in masks[:28]:
            run(mask, "final", "history", 0)


if __name__ == "__main__":
    benchmark(Path(sys.argv[1]))
