"""Replay narrow imports with shared grid prefixes and a cache-lifetime control."""

import csv
import gc
import json
import os
import resource
import subprocess
import sys
from pathlib import Path
from time import perf_counter

import psutil

from scripts.rss_trial import THREADS, check, dump, save, sha

PIN = "7543ebcf21b497b11b009f231c671b4202cd7f0a679e3aa42a3fd53e279398b0"
BATCH = "340bece5df548b48ae9071012ecaebb6db4612cda904e02bc8ae0fc5ecad2b57"
RULE = """Narrow imports with original grid, shared-prefix grid, and shared-prefix
grid clearing only geometry.authority after every mask. Same 34 and first
warmup as rss_trial, opposite arm and mask order in round two. No archive
inputs in search. Verify complete fit digests and serialized winners. Report
current and peak RSS and time including explicit cache release."""
HEADER = """from types import SimpleNamespace
import numpy as np
from . import ccd_fast, ten_combined, ten_kernel
from .ccd_fast import _bind, light
"""
FOOTER = """
_fast = SimpleNamespace(**vars(ten_combined.search.__globals__["fast"]))
_fast._grid = _grid
search = _bind(ten_combined.search, fast=_fast)
"""


def worker(root, arm, rep, pin):
    raw = (root / "plan.json").read_bytes()
    if sha(raw) != pin:
        raise ValueError("plan drift")
    plan = json.loads(raw)
    check(root, plan)
    sys.path.insert(0, str(root.resolve()))
    from rss_local import geometry, ten_batch, ten_combined, ten_grid

    if Path(ten_batch.__file__).resolve().parent != (root / "rss_local").resolve():
        raise ValueError("wrong import")
    run = ten_combined.search if arm == "narrow" else ten_batch.search
    cases = []
    for job in plan["jobs"]:
        data = Path(job["path"]).read_bytes()
        if sha(data) != job["source_sha"]:
            raise ValueError("source drift")
        cases.append((job, data))
    ten_grid.weights()
    proc = psutil.Process()
    rows = []
    for i, (job, data) in enumerate(cases[:1] + (cases if rep == 1 else cases[::-1])):
        gc.collect()
        start = perf_counter()
        fits, best, output = run(data, tuple(job["site"]))
        if arm == "clear":
            geometry.authority.cache_clear()
        ms = (perf_counter() - start) * 1000
        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**20
        trace = sha(json.dumps(fits, sort_keys=True, allow_nan=False).encode())
        if (trace, best["index"], sha(output)) != (job["trace"], job["index"], job["staged_sha"]):
            raise ValueError("output drift")
        rows.append(
            dict(
                arm=arm,
                rep=rep,
                position=i,
                source_sha=job["source_sha"],
                trace=trace,
                index=best["index"],
                staged_sha=sha(output),
                ms=ms,
                entries=geometry.authority.cache_info().currsize,
                rss=proc.memory_info().rss / 2**20,
                peak=peak,
            )
        )
        del fits, best, output
    save(root / f"{arm}-{rep}.csv", rows)


def launch(root):
    from scripts import rss_build

    if sys.platform != "darwin" or any(os.getenv(k) != "1" for k in THREADS):
        raise ValueError("one thread on macOS required")
    raw = Path("tmp/rss-trial-01/plan.json").read_bytes()
    source = Path("scripts/ten_batch.py").read_bytes()
    if sha(raw) != PIN or sha(source) != BATCH:
        raise ValueError("input drift")
    base = json.loads(raw)
    root.mkdir()
    generated = rss_build.build(root)
    if generated != base["generated"]:
        raise ValueError("package drift")
    text = HEADER + rss_build.extract(source.decode(), ["_poses", "_score", "_grid"]) + FOOTER
    (root / "rss_local/ten_batch.py").write_text(text)
    generated["ten_batch"] = sha(text.encode())
    dump(
        root / "plan.json",
        dict(
            rule=RULE,
            generated=generated,
            jobs=base["jobs"],
            prior=PIN,
            batch=BATCH,
            code=sha(Path(__file__).read_bytes()),
        ),
    )
    pin = sha((root / "plan.json").read_bytes())
    print(pin, flush=True)
    rows = []
    arms = ("narrow", "batch", "clear")
    for rep, order in enumerate((arms, arms[::-1]), 1):
        for arm in order:
            subprocess.run(
                [
                    sys.executable,
                    "-B",
                    "-m",
                    "scripts.rss_combined",
                    "worker",
                    str(root),
                    arm,
                    str(rep),
                    pin,
                ],
                check=True,
            )
            with (root / f"{arm}-{rep}.csv").open() as stream:
                rows.extend(csv.DictReader(stream))
            print(arm, rep, rows[-1]["peak"], flush=True)
    save(root / "runs.csv", rows)


if __name__ == "__main__":
    if sys.argv[1] == "worker":
        worker(Path(sys.argv[2]), sys.argv[3], int(sys.argv[4]), sys.argv[5])
    else:
        launch(Path(sys.argv[1]))
