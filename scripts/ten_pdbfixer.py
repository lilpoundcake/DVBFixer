"""Freeze the retrospective panel, then time PDBFixer in one fresh worker."""

import contextlib
import csv
import gc
import io
import json
import os
import resource
import subprocess
import sys
import traceback
from pathlib import Path
from statistics import median
from time import perf_counter

from scripts import light_arg_time as bench

OUT = Path("tmp/ten-pdbfixer-01")
RULE = """One CPU thread. Warm up on source 1, then all 34 forward and reverse.
Inputs resident, collect garbage outside each timed call. Wall includes imports,
chirality and strict original audit; bytes and kernel use pdbfixer_run clocks.
Include completed timings even on rejection. No replacement or tolerance changes.
Compare serialized SHA across measured passes, including refused outputs.
Baseline RSS before warmup, current RSS before each call, process lifetime peak.
Exhaustion is the seeded retry warning, independent of audit status."""


def save(name, value):
    with (OUT / name).open("x") as stream:
        json.dump(value, stream, indent=2, allow_nan=False)
        stream.write("\n")


def launch():
    from scripts.shortlist_trial import old

    jobs = []
    for case, source, site in old.masks():
        sha = case["source_sha"]
        if bench.digest(source) != sha:
            raise ValueError("source digest")
        jobs.append(dict(source_sha=sha, site=site, label=case["label"],
                         source=str(Path(case["input"]).resolve().relative_to(Path.cwd()))))
    if len(jobs) != 34 or len({j["source_sha"] for j in jobs}) != 34:
        raise ValueError("mask coverage")
    OUT.mkdir()
    save("plan.json", dict(rule=RULE, jobs=jobs, threads=bench.THREADS,
                           python=sys.version, platform=sys.platform,
                           code=bench.digest(Path(__file__).read_bytes()),
                           timer=bench.digest(Path(bench.__file__).read_bytes())))
    subprocess.run([sys.executable, __file__, "--worker"], check=True,
                   env={**os.environ, **bench.THREADS})


def measure(data, site):
    log = io.StringIO()
    detail = {}
    with contextlib.redirect_stdout(log), contextlib.redirect_stderr(log):
        start = perf_counter()
        try:
            result = bench.pdbfixer_run(data, site)
        except Exception as exc:
            wall = perf_counter() - start
            frames = list(traceback.walk_tb(exc.__traceback__))
            state, = [f.f_locals for f, _ in frames if f.f_code is bench.pdbfixer_run.__code__]
            audit = any(f.f_code is bench.audit.__code__ for f, _ in frames)
            status = "audit" if audit else "error"
            detail.update(exception=type(exc).__name__, traceback=traceback.format_exc())
            result = {}
            # The original call raises after serialization on audit refusal.
            if "t3" in state:
                result.update(bytes_s=state["t3"] - state["t0"],
                              output_sha=bench.digest(state["output"]))
            if "t2" in state:
                result["kernel_s"] = state["t2"] - state["t1"]
            if audit and str(exc).startswith("Unexpected additions:"):
                added = bench.atoms(state["output"]).keys() - bench.atoms(data).keys()
                expected = {(*site, "ARG", name) for name in bench.MASK}
                detail.update(extra=sorted(added - expected), missing=sorted(expected - added))
        else:
            wall = perf_counter() - start
            status = "pass"
    text = log.getvalue()
    detail.update(log=text, result=result)
    row = dict(status=status, exhausted=int("exhausted " in text),
               extra=len(detail.get("extra", [])), bytes_s=result.get("bytes_s"),
               kernel_s=result.get("kernel_s"), wall_s=wall, output_sha=result.get("output_sha", ""))
    return row, detail


def worker():
    import psutil

    plan = json.loads((OUT / "plan.json").read_bytes())
    if any(os.getenv(k) != v for k, v in plan["threads"].items()):
        raise RuntimeError("thread settings")
    inputs = [(j["source_sha"], bench.checked(j["source"], j["source_sha"]), tuple(j["site"]))
              for j in plan["jobs"]]
    process = psutil.Process()
    baseline = process.memory_info().rss / 2**20
    rows, first = [], {}
    with (OUT / "runs.csv").open("x") as csvfile, (OUT / "details.jsonl").open("x") as details:
        for n, batch in enumerate((inputs[:1], inputs, inputs[::-1])):
            for sha, data, site in batch:
                gc.collect()
                rss = process.memory_info().rss / 2**20
                result, detail = measure(data, site)
                peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
                output = result["output_sha"]
                if n == 1:
                    first[sha] = output
                match = int(first[sha] == output) if n == 2 and output and first[sha] else ""
                row = dict(round=n, source_sha=sha, **result, sha_match=match,
                           baseline_mib=round(rss, 3),
                           peak_mib=round(peak / (2**20 if sys.platform == "darwin" else 1024), 3))
                if not rows:
                    writer = csv.DictWriter(csvfile, fieldnames=list(row))
                    writer.writeheader()
                writer.writerow(row)
                csvfile.flush()
                print(json.dumps(dict(round=n, source_sha=sha, **detail)), file=details, flush=True)
                rows.append(row)
    samples = rows[1:]
    summary = dict(baseline_mib=baseline, warm_mib=rows[1]["baseline_mib"],
                   peak_mib=rows[-1]["peak_mib"], calls=len(samples),
                   exhausted=sum(r["exhausted"] for r in samples),
                   extra_calls=sum(r["extra"] > 0 for r in samples),
                   sha_matches=sum(r["sha_match"] == 1 for r in samples),
                   sha_differences=sum(r["sha_match"] == 0 for r in samples),
                   statuses={s: sum(r["status"] == s for r in samples)
                             for s in ("pass", "audit", "error")})
    for key in ("bytes_s", "kernel_s", "wall_s"):
        values = [r[key] for r in samples if r[key] is not None]
        summary[key] = dict(count=len(values), median=median(values) if values else None)
    save("summary.json", summary)
    print(summary)
    if any(r["status"] == "error" for r in rows):
        raise RuntimeError("Non-audit failures: see details.jsonl")


if __name__ == "__main__":
    if sys.argv[1:] == ["--worker"]:
        worker()
    else:
        launch()
