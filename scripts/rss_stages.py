"""Fresh macOS processes for the historical ten-start memory study."""

import gc
import os
import resource
import sys
from importlib import import_module

MIB = 2**20
GROUPS = {
    "numpy": ("numpy",),
    "scipy": ("scipy.optimize", "scipy.spatial.distance", "scipy.stats"),
    "openmm": ("openmm.app",),
    "scientific": ("pdbfixer", "Bio.Align", "Bio.SeqUtils", "gemmi"),
}
DIRECT = "scripts.ten_combined"
ARMS = ("stages", DIRECT, *(m for group in GROUPS.values() for m in group), "trace")
RULE = """Two fresh serial macOS workers per arm, reverse arm and measured mask
order in round two. Controls import one module including its dependencies;
never sum controls. Stages are cumulative. RSS = psutil resident bytes;
peak = lifetime Darwin ru_maxrss bytes. Historical 28+6 only, first mask
warmup, GC before each search and after releasing warmup and final output.
Verify ten starts, index and serialized SHA including warmup. Separate trace
workers instrument uncached topology and each full optimize call after warmup.
Traced peak and peak minus live at return estimate per-call allocations and
temporary excess; exclude untraced native memory. Never combine with RSS."""


def verify(result, expected):
    from hashlib import sha256

    fits, best, output = result
    if (
        len(fits) != 10
        or not best
        or best["index"] != expected["index"]
        or sha256(output).hexdigest() != expected["staged_sha"]
    ):
        raise ValueError("winner mismatch")


def inputs():
    from pathlib import Path

    from scripts.adaptive_pair import PINS, old

    path = Path("docs/research/adaptive-fixed-2026-12-22.csv")
    old.checked(path, PINS["fixed"])
    refs = [row for row in old.read(path) if row["starts"] == "10"]
    expected = {r["source_sha"]: r for r in refs}
    masks = [(c["source_sha"], data, site) for c, data, site in old.masks()]
    if (
        len(refs) != 34
        or len(masks) != 34
        or len(expected) != 34
        or {d for d, _, _ in masks} != expected.keys()
    ):
        raise ValueError("mask coverage")
    return masks, expected


def instrument(search, samples):
    import tracemalloc
    from types import SimpleNamespace

    from scripts.ccd_fast import _bind

    def wrap(fn, name):
        def measure(*args, **kwargs):
            tracemalloc.start(1)
            try:
                result = fn(*args, **kwargs)
                live, peak = tracemalloc.get_traced_memory()
            finally:
                tracemalloc.stop()
            samples[name].append((peak, peak - live))
            return result

        return measure

    fast = search.__globals__["fast"]
    optimize = fast.search.__globals__["light"].optimize

    def bind(fn, **dependencies):
        bound = _bind(fn, **dependencies)
        return wrap(bound, "solver") if fn is optimize else bound

    geometry = SimpleNamespace(**vars(fast.geometry))
    geometry.topology = SimpleNamespace(__wrapped__=wrap(geometry.topology.__wrapped__, "topology"))
    local = SimpleNamespace(**vars(fast))
    local.search = _bind(fast.search, geometry=geometry, _bind=bind)
    return _bind(search, fast=local)


def worker(arm, rep):
    import psutil

    process = psutil.Process()
    rows = []

    def record(stage, verified=0):
        rss = process.memory_info().rss
        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        rows.append((stage, round(rss / MIB, 3), round(peak / MIB, 3), verified))

    record("base")
    if arm not in ("stages", "trace"):
        import_module(arm)
        record(arm)
        if arm == DIRECT:
            missing = {m for group in GROUPS.values() for m in group} - sys.modules.keys()
            if missing:
                raise ValueError(missing)
        return rows
    if arm == "stages":
        for name, modules in GROUPS.items():
            for module in modules:
                import_module(module)
            record(name)
    search = import_module(DIRECT).search
    record("combined")
    masks, expected = inputs()
    record("inputs")

    def run(mask):
        digest, data, site = mask
        gc.collect()
        verify(search(data, site), expected[digest])

    run(masks[0])
    gc.collect()
    record("warm", 1)
    samples = {"topology": [], "solver": []}
    if arm == "trace":
        search = instrument(search, samples)
    for mask in masks if rep == 1 else reversed(masks):
        run(mask)
    gc.collect()
    if arm == "trace":
        from statistics import median

        result = []
        for name, count in (("topology", 34), ("solver", 340)):
            if len(samples[name]) != count:
                raise ValueError(name)
            stats = [
                round(fn(column) / MIB, 5)
                for column in zip(*samples[name], strict=True)
                for fn in (median, max)
            ]
            result.append((name, count, *stats, 34))
        return result
    record("all34", 34)
    return rows


def main():
    import csv
    import hashlib
    import json
    import platform
    import subprocess
    from pathlib import Path

    from scripts.ten_bench import THREADS

    if sys.platform != "darwin" or any(os.environ.get(k) != "1" for k in THREADS):
        raise ValueError("single-thread macOS required")
    root = Path("tmp/rss-stages-01")
    root.mkdir()
    plan = dict(
        rule=RULE,
        groups=GROUPS,
        arms=ARMS,
        platform=platform.platform(),
        python=platform.python_version(),
        threads=THREADS,
        code=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        reference=hashlib.sha256(
            Path("docs/research/adaptive-fixed-2026-12-22.csv").read_bytes()
        ).hexdigest(),
    )
    (root / "plan.json").write_text(json.dumps(plan, indent=2) + "\n")
    with (root / "rss.csv").open("x") as rss, (root / "trace.csv").open("x") as trace:
        rss.write("rep,arm,stage,rss_MiB,peak_MiB,verified\n")
        trace.write(
            "rep,arm,phase,calls,median_peak_MiB,max_peak_MiB,"
            "median_temp_MiB,max_temp_MiB,verified\n"
        )
        for rep in (1, 2):
            for arm in ARMS if rep == 1 else reversed(ARMS):
                cmd = [sys.executable, __file__, arm, str(rep)]
                data = json.loads(subprocess.check_output(cmd))
                stream = trace if arm == "trace" else rss
                csv.writer(stream, lineterminator="\n").writerows((rep, arm, *r) for r in data)
                stream.flush()


if __name__ == "__main__":
    if len(sys.argv) == 1:
        main()
    else:
        measurements = worker(sys.argv[1], int(sys.argv[2]))
        import json

        print(json.dumps(measurements))
