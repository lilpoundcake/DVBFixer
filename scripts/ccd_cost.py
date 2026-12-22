"""Paired warm costs on the six archived ARG masks. Run once from repo root."""

import contextlib
import csv
import io
import json
import os
import subprocess
import sys
from pathlib import Path
from statistics import median
from time import perf_counter

from scripts.light_arg_warm import ROOT, peak, timing

OUT = Path("tmp/ccd-cost-01")
METHODS = ("pdbfixer", "fast")
FIELDS = "method pid round mask ms peak_MiB status winner issues source_sha output_sha trace_sha"


def schedule():
    plan = json.loads((ROOT / "plan.json").read_bytes())
    jobs = {j["label"]: j for j in plan["jobs"]}
    labels = list(jobs)
    rounds = [labels[:1], labels, labels[1:] + labels[:1]]
    if len(jobs) != 6 or rounds != plan["rounds"][:3] or plan["threads"] != timing.THREADS:
        raise ValueError("Unexpected warm protocol")
    timing.checked("scripts/light_arg_time.py", plan["hashes"]["light_arg_time.py"])
    inputs = {
        k: (timing.checked(j["source"], j["source_sha"]), tuple(j["site"]))
        for k, j in jobs.items()
    }
    return inputs, [(n, k) for n, group in enumerate(rounds) for k in group]


def trace(attempts):
    if len(attempts) != 5:
        raise ValueError("Expected five starts")
    issues = "/".join("+".join(a["issues"]) or "-" for a in attempts)
    return issues, timing.digest(json.dumps(attempts, sort_keys=True, allow_nan=False).encode())


def worker(method):
    inputs, order = schedule()
    if method == "fast":
        from scripts.ccd_fast import search

    writer = csv.writer(sys.stdout)
    for n, label in order:
        data, site = inputs[label]
        log = io.StringIO()
        with contextlib.redirect_stdout(log):
            start = perf_counter()
            if method == "fast":
                attempts, best, output = search(data, site)
            else:
                result = timing.pdbfixer_run(data, site)
            ms = (perf_counter() - start) * 1000
            rss = peak()
        winner = issues = signature = ""
        if method == "fast":
            issues, signature = trace(attempts)
            status = "returned" if best else "refused"
            winner = best["index"] if best else ""
            sha = timing.digest(output) if output is not None else ""
        else:
            status = "exhausted" if "exhausted" in log.getvalue() else "returned"
            sha = result["output_sha"]
        writer.writerow([method, os.getpid(), n, label, round(ms, 4), round(rss, 4),
                         status, winner, issues, timing.digest(data), sha, signature])


def main():
    inputs, order = schedule()
    seed = Path("tmp/light-seed-01")
    freeze = json.loads((seed / "freeze.json").read_bytes())
    archived = json.loads(timing.checked(seed / "trace.json", freeze["trace.json"]))
    expected = {}
    for a in archived:
        key = a["source_sha"]
        sha = ""
        if a["index"]:
            win, = [v for v in a["attempts"] if v["index"] == a["index"]]
            sha = timing.digest(timing.checked(seed / key / "winner.pdb", win["output_sha"]))
        status = "refused" if a["refusal"] else "returned"
        expected["fast", key] = (status, a["index"], sha, *trace(a["attempts"]))
    for b in map(json.loads, (ROOT / "pdbfixer.jsonl").read_bytes().splitlines()):
        ref = (b["status"], "", b["output_sha"], "", "")
        if expected.setdefault(("pdbfixer", b["source_sha"]), ref) != ref:
            raise ValueError("Inconsistent historical PDBFixer results")
    OUT.mkdir()
    times = {}
    pids = set()
    failures = []
    with (OUT / "runs.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=FIELDS.split() + ["match"])
        writer.writeheader()
        for method in METHODS:
            text = subprocess.check_output(
                [sys.executable, __file__, method], text=True,
                env={**os.environ, **timing.THREADS},
            )
            rows = list(csv.DictReader(io.StringIO(text), fieldnames=FIELDS.split()))
            if [(int(r["round"]), r["mask"]) for r in rows] != order:
                raise ValueError("Schedule mismatch")
            pids.add(rows[0]["pid"])
            for r in rows:
                key = timing.digest(inputs[r["mask"]][0])
                if (r["method"], r["pid"], r["source_sha"]) != (method, rows[0]["pid"], key):
                    raise ValueError("Worker or input mismatch")
                actual = tuple(r[k] for k in ("status", "winner", "output_sha", "issues", "trace_sha"))
                match = actual == expected[method, key]
                writer.writerow(dict(r, match=match))
                if not match:
                    failures.append((method, r["mask"], actual, expected[method, key]))
            times[method] = [float(r["ms"]) for r in rows[1:]]
            print(method, median(times[method]), sum(times[method]), rows[-1]["peak_MiB"])
    ratios = [a / b for a, b in zip(times["fast"], times["pdbfixer"], strict=True)]
    print("fast/pdbfixer", min(ratios), median(ratios), max(ratios))
    if failures or len(pids) != 2:
        raise ValueError(failures or "Expected distinct workers")


if __name__ == "__main__":
    if len(sys.argv) == 1:
        main()
    elif sys.argv[1:] in ([m] for m in METHODS):
        worker(sys.argv[1])
    else:
        raise SystemExit("Run without arguments")
