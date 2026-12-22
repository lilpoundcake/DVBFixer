"""Fresh-worker RSS experiment for the historical ten-start search on macOS."""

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

from scripts.ten_bench import THREADS, sha

TRACE = "552eb5faa4baf6cb53937eba9ec2e3420f1ea1253d1e87a8c8fff69780842cde"
RULE = """Historical 34, fresh workers full/narrow then narrow/full, reversed masks
in pass two. Common warmup on first mask. Primary: absolute process peak RSS
at completion; useful if >=10% lower in each round with all complete fit
digests and winner bytes identical. Secondary: stage RSS, time, modules.
No downstream H preparation, no warmup or explicit GC in time summaries."""


def dump(path, data):
    with path.open("x") as stream:
        json.dump(data, stream, indent=2, allow_nan=False)


def save(path, rows):
    with path.open("x") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def check(root, plan):
    for module, digest in plan["generated"].items():
        if sha((root / "rss_local" / f"{module}.py").read_bytes()) != digest:
            raise ValueError("package drift")
    if (root / "rss_local/__init__.py").read_bytes():
        raise ValueError("unexpected initializer")


def worker(root, arm, rep, pin):
    process = psutil.Process()

    def rss():
        return process.memory_info().rss / 2**20

    def peak():
        return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**20

    stage = dict(arm=arm, rep=rep, pid=os.getpid(), baseline=rss())
    raw = (root / "plan.json").read_bytes()
    if sha(raw) != pin:
        raise ValueError("plan drift")
    plan = json.loads(raw)
    check(root, plan)
    if "numpy" in sys.modules:
        raise ValueError("preloaded scientific imports")
    start = perf_counter()
    if arm == "narrow":
        sys.path.insert(0, str(root.resolve()))
        from rss_local import ten_combined, ten_grid

        if Path(ten_combined.__file__).resolve().parent != (root / "rss_local").resolve():
            raise ValueError("unexpected package")
    else:
        from scripts import ten_combined, ten_grid
    stage.update(import_ms=(perf_counter() - start) * 1000, imported=rss())
    cases = []
    for job in plan["jobs"]:
        data = Path(job["path"]).read_bytes()
        if sha(data) != job["source_sha"]:
            raise ValueError("source drift")
        cases.append((job, data))
    stage["loaded"] = rss()
    ten_grid.weights()
    stage["weighted"] = rss()
    rows = []
    for i, (job, data) in enumerate(cases[:1] + (cases if rep == 1 else cases[::-1])):
        gc.collect()
        start = perf_counter()
        fits, best, output = ten_combined.search(data, tuple(job["site"]))
        ms = (perf_counter() - start) * 1000
        current, high = rss(), peak()
        trace = sha(json.dumps(fits, sort_keys=True, allow_nan=False).encode())
        if (len(fits), trace, best["index"], sha(output)) != (
            10,
            job["trace"],
            job["index"],
            job["staged_sha"],
        ):
            raise ValueError(("fit drift", i, job["source_sha"]))
        rows.append(
            dict(
                arm=arm,
                rep=rep,
                position=i,
                source_sha=job["source_sha"],
                ms=ms,
                rss=current,
                peak=high,
                trace=trace,
                index=best["index"],
                staged_sha=sha(output),
            )
        )
        del fits, best, output
        if not i:
            stage["warm"] = current
    gc.collect()
    stage.update(
        final=rss(),
        peak=peak(),
        modules=len(sys.modules),
        stats=int("scipy.stats" in sys.modules),
        pdbfixer=int("pdbfixer" in sys.modules),
    )
    if arm == "narrow" and (stage["stats"] or stage["pdbfixer"]):
        raise ValueError("unexpected dependencies")
    tag = f"{arm}-{rep}"
    dump(root / f"{tag}.json", dict(stage=stage, modules=sorted(sys.modules)))
    save(root / f"{tag}.csv", rows)


def launch(root):
    from scripts import rss_build
    from scripts.ccd_rank import masks

    if sys.platform != "darwin" or any(os.getenv(k) != "1" for k in THREADS):
        raise ValueError("one thread on macOS required")
    root.mkdir()
    refs = Path("docs/research/ten-runs-2026-12-22.csv").read_bytes()
    if sha(refs) != TRACE:
        raise ValueError("archive drift")
    rows = [
        r
        for r in csv.DictReader(refs.decode().splitlines())
        if r["arm"] == "combined" and r["rep"] == "1" and r["position"] != "0"
    ]
    jobs = []
    for r, (case, data, site) in zip(rows, masks(), strict=True):
        if sha(data) != r["source_sha"]:
            raise ValueError("mask order")
        jobs.append(
            dict(
                path=str(Path(case["input"]).resolve().relative_to(Path.cwd())),
                site=site,
                **{k: r[k] for k in ("source_sha", "trace", "index", "staged_sha")},
            )
        )
    if len(jobs) != 34 or len({j["source_sha"] for j in jobs}) != 34:
        raise ValueError("mask coverage")
    generated = rss_build.build(root)
    plan = dict(
        rule=RULE,
        generated=generated,
        jobs=jobs,
        archive=TRACE,
        sources=rss_build.sources(),
        python=sys.version,
        load=os.getloadavg(),
        drivers={p.name: sha(p.read_bytes()) for p in (Path(__file__), Path(rss_build.__file__))},
    )
    dump(root / "plan.json", plan)
    pin = sha((root / "plan.json").read_bytes())
    print(pin, flush=True)
    results = []
    stages = []
    for rep, order in enumerate((("full", "narrow"), ("narrow", "full")), 1):
        for arm in order:
            subprocess.run(
                [
                    sys.executable,
                    "-B",
                    "-m",
                    "scripts.rss_trial",
                    "worker",
                    str(root),
                    arm,
                    str(rep),
                    pin,
                ],
                check=True,
            )
            stage = json.loads((root / f"{arm}-{rep}.json").read_bytes())["stage"]
            print(stage, flush=True)
            stages.append(stage)
            with (root / f"{arm}-{rep}.csv").open() as stream:
                results.extend(csv.DictReader(stream))
    save(root / "stages.csv", stages)
    save(root / "runs.csv", results)


if __name__ == "__main__":
    if sys.argv[1] == "worker":
        worker(Path(sys.argv[2]), sys.argv[3], int(sys.argv[4]), sys.argv[5])
    else:
        launch(Path(sys.argv[1]))
