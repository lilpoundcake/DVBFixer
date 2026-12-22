"""Sequential warm workers on the six archived CCD cost masks. Round zero warms up."""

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

from scripts.ccd_cost import ROOT, peak, schedule, timing

OUT = Path("tmp/shortlist-cost-01")
WINNERS = Path("docs/research/shortlist-winners-2026-12-22.csv")
METHODS = ("five", "fifteen", "pdbfixer")
FIELDS = "method pid round mask ms peak_MiB status winner source_sha output_sha".split()


def worker(method):
    inputs, order = schedule()
    if method != "pdbfixer":
        from scripts.shortlist_live import search

    writer = csv.writer(sys.stdout)
    for n, label in order:
        data, site = inputs[label]
        with contextlib.redirect_stdout(io.StringIO()) as log:
            start = perf_counter()
            if method == "pdbfixer":
                result = timing.pdbfixer_run(data, site)
            else:
                fits, best, output = search(data, site, method)
            ms = (perf_counter() - start) * 1000
        if method == "pdbfixer":
            status = "exhausted" if "exhausted" in log.getvalue() else "returned"
            winner, sha = "", result["output_sha"]
        else:
            if len(fits) != {"five": 5, "fifteen": 15}[method] or not best:
                raise ValueError((method, label, "unexpected shortlist or refusal"))
            status, winner, sha = "returned", best["index"], timing.digest(output)
        writer.writerow(
            [
                method,
                os.getpid(),
                n,
                label,
                round(ms, 4),
                round(peak(), 4),
                status,
                winner,
                timing.digest(data),
                sha,
            ]
        )


def main():
    inputs, order = schedule()
    hashes = {k: timing.digest(data) for k, (data, _) in inputs.items()}
    expected = {}
    with WINNERS.open() as stream:
        for r in csv.DictReader(stream):
            key = r["arm"], r["source_sha"]
            if key[0] in METHODS[:2] and key[1] in hashes.values():
                if key in expected or len(r["staged_sha"]) != 64:
                    raise ValueError(key)
                expected[key] = ("returned", r["index"], r["staged_sha"])
    for r in map(json.loads, (ROOT / "pdbfixer.jsonl").read_bytes().splitlines()):
        key = "pdbfixer", r["source_sha"]
        ref = (r["status"], "", r["output_sha"])
        if expected.setdefault(key, ref) != ref:
            raise ValueError(key)
    if any((m, h) not in expected for m in METHODS for h in hashes.values()):
        raise ValueError("Missing historical result")

    OUT.mkdir()
    pids = set()
    with (
        (OUT / "runs.csv").open("x", newline="") as runs,
        (OUT / "summary.csv").open("x", newline="") as summary,
    ):
        writer = csv.DictWriter(runs, fieldnames=FIELDS + ["match"])
        writer.writeheader()
        totals = csv.writer(summary)
        totals.writerow(["method", "n", "median_ms", "peak_MiB"])
        for method in METHODS:
            text = subprocess.check_output(
                [sys.executable, "-B", __file__, method],
                text=True,
                env={**os.environ, **timing.THREADS},
            )
            rows = list(csv.DictReader(io.StringIO(text), fieldnames=FIELDS))
            if [(int(r["round"]), r["mask"]) for r in rows] != order:
                raise ValueError("Schedule mismatch")
            pid = rows[0]["pid"]
            if pid in pids:
                raise ValueError("Repeated worker PID")
            pids.add(pid)
            for r in rows:
                sha = hashes[r["mask"]]
                if (r["method"], r["pid"], r["source_sha"]) != (method, pid, sha):
                    raise ValueError("Worker or input mismatch")
                actual = r["status"], r["winner"], r["output_sha"]
                match = actual == expected[method, sha]
                writer.writerow(dict(r, match=match))
                if not match:
                    raise ValueError((method, r["mask"], actual, expected[method, sha]))
            times = [float(r["ms"]) for r in rows[1:]]
            result = [method, len(times), median(times), max(float(r["peak_MiB"]) for r in rows)]
            totals.writerow(result)
            runs.flush()
            summary.flush()
            print(*result, flush=True)


if __name__ == "__main__":
    if len(sys.argv) == 1:
        main()
    elif sys.argv[1:] in ([m] for m in METHODS):
        worker(sys.argv[1])
    else:
        raise SystemExit("Run without arguments")
