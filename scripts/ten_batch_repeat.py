"""Paired historical ARG replay. Run as a module with a fresh output directory."""

import csv
import gc
import json
import os
import sys
from pathlib import Path
from time import perf_counter_ns

import numpy as np

from scripts import adaptive_live, adaptive_pair, ccd_fast, ten_batch, ten_combined
from scripts.ccd_fast import light
from scripts.shortlist_trial import old
from scripts.ten_bench import THREADS, sha, verify

PLAN = """Two passes over the original 34 historical ARG masks only, same mask order.
One excluded first-mask pair per pass, one shared process. Combined first on
even zero-based masks in pass one, opposite on odd; invert each pair in pass two.
Full search from bytes through serialization first; isolated grid second in
same order. Collect GC before each call. Exclude preparation of isolated inputs,
validation and I/O. Require exact raw grids and moving coordinates including H,
all ten fits against archived traces, winners and bytes. Abort on mismatch.
Report total and median paired savings, faster counts and order effects.
Practical threshold from ten_bench: >=10% total and median paired savings
in both passes for full search. Shared host; no independent quality claim."""


def references(ids):
    base = Path("docs/research")
    runs = base / "ten-runs-2026-12-22.csv"
    prior = Path("tmp/ten-batch-01/paired.csv")
    starts = base / "shortlist-attempts-2026-12-22.csv"
    fixed = base / "adaptive-fixed-2026-12-22.csv"
    old.checked(runs, "552eb5faa4baf6cb53937eba9ec2e3420f1ea1253d1e87a8c8fff69780842cde")
    old.checked(prior, "2a990021223b4afef8f97069c8c749892bbbe9ed656589f1ab1565cb5e9a78fb")
    old.checked(starts, adaptive_live.PINS["attempts"])
    old.checked(fixed, adaptive_pair.PINS["fixed"])
    previous = list(old.read(prior))
    if len(set(ids)) != 34 or ids != [r["source_sha"] for r in previous]:
        raise ValueError("mask coverage/order")
    winners = {r["source_sha"]: r for r in old.read(fixed) if r["starts"] == "10"}
    attempts = {d: [] for d in ids}
    for r in old.read(starts):
        if r["arm"] == "fifteen" and int(r["position"]) <= 10:
            attempts[r["source_sha"]].append(r)
    traces = {d: set() for d in ids}
    for r in old.read(runs):
        traces[r["source_sha"]].add((r["trace"], r["index"], r["staged_sha"], int(r["passed"])))
    for d, r in zip(ids, previous, strict=True):
        ((_, index, digest, _),) = traces[d]
        if (index, digest) != (r["winner"], r["output_sha"]):
            raise ValueError("prior winner")
    return attempts, winners, traces


def timed(fn, *args):
    gc.collect()
    start = perf_counter_ns()
    result = fn(*args)
    return result, (perf_counter_ns() - start) / 1e6


def grid_pair(source, site, order):
    lines, atoms = light._parse_source(source)
    group = [a for a in atoms if light.identity(a) == site]
    seed = ccd_fast.insert_atoms(lines, atoms, group, ccd_fast.baseline.seed(source, site))
    frame, cuts, fixed, _, target = light.environment(seed, site)
    args = frame, cuts, fixed, target
    grids = {"combined": ccd_fast._grid, "batch": ten_batch._grid}
    times = {k: timed(grids[k], *args)[1] for k in order}
    rows = []
    for fn in grids.values():
        ccd_fast._bind(fn, sorted=lambda raw: rows.append(raw) or raw)(*args)
    phase = ccd_fast.baseline.angles(frame | {"N": target["N"].position})
    transform = light.kinematics(frame)[0]
    if len(rows[0]) != 81:
        raise ValueError("grid size")
    for a, b, (chi, p) in zip(*rows, ten_batch._poses(frame, phase), strict=True):
        ref = transform(np.r_[np.deg2rad(chi - phase), np.zeros(6)])[0]
        if a[2] != chi or repr(a) != repr(b) or ref.tobytes() != p.tobytes():
            raise ValueError("grid drift")
    return times


def pair(mask, rep, pos, refs):
    case, source, site = mask
    d = case["source_sha"]
    attempts, winners, traces = refs
    searches = {"combined": ten_combined.search, "batch": ten_batch.search}
    order = list(searches)
    if (pos + rep - 1) % 2:
        order.reverse()
    results = {k: timed(searches[k], source, site) for k in order}
    grids = grid_pair(source, site, order)
    if results["combined"][0] != results["batch"][0]:
        raise ValueError("live result drift")
    for k in order:
        result, ms = results[k]
        fits, best, output = result
        trace = verify(result, attempts[d], winners[d])
        passed = sum(not f["issues"] for f in fits)
        if (trace, best["index"], sha(output), passed) not in traces[d]:
            raise ValueError(("archive drift", rep, d, k))
        yield dict(
            rep=rep,
            position=pos + 1,
            source_sha=d,
            arm=k,
            first=order[0],
            ms=ms,
            grid_ms=grids[k],
            passed=passed,
            index=best["index"],
            staged_sha=sha(output),
            trace=trace,
        )


def main(root):
    if sys.platform != "darwin" or any(os.environ.get(k) != "1" for k in THREADS):
        raise ValueError("requires single-thread macOS")
    masks = list(old.masks())
    refs = references([m[0]["source_sha"] for m in masks])
    root.mkdir()
    files = [Path(m.__file__) for m in (ten_batch, ten_combined, ccd_fast, light)]
    plan = dict(
        protocol=PLAN,
        load=os.getloadavg(),
        python=sys.version,
        code={p.name: sha(p.read_bytes()) for p in [Path(__file__), *files]},
    )
    (root / "plan.json").write_text(json.dumps(plan, indent=2) + "\n")
    with (root / "runs.csv").open("x") as stream:
        for rep in (1, 2):
            warm = list(pair(masks[0], rep, 0, refs))
            if rep == 1:
                writer = csv.DictWriter(stream, fieldnames=warm[0], lineterminator="\n")
                writer.writeheader()
            for pos, mask in enumerate(masks):
                writer.writerows(list(pair(mask, rep, pos, refs)))
                stream.flush()


if __name__ == "__main__":
    main(Path(sys.argv[1]))
