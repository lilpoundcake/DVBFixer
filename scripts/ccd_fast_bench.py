import csv
import gc
import json
import os
import resource
import sys
import tempfile
import time
from pathlib import Path

import psutil

from scripts import ccd_fast as fast
from scripts.ccd_fast import baseline, geometry, light, panel

proc = psutil.Process()
seen = set()


def load(name, count):
    p = Path("tmp") / name
    hashes = json.loads((p / "freeze.json").read_bytes())
    docs = {n: panel.checked(p / n, h) for n, h in hashes.items()}
    grid = json.loads(docs["grid.json"])
    logs = json.loads(docs["trace.json"])
    assert len(grid) == len(logs) == count
    for r in logs:
        d = r["source_sha"]
        c = grid[d]["case"]
        assert d not in seen and d == c["source_sha"] and c["label"] == r["case"]
        seen.add(d)
        (t,) = c["targets"]
        assert t["res"] == "ARG" and sorted(t["names"]) == light.NAMES
        yield r, panel.checked(c["input"], d), tuple(t["site"]), p / d / "winner.pdb"


def run(case, arm, rep, position):
    r, source, site, path = case
    geometry.topology.cache_clear()
    gc.collect()
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        folder = Path(tmp) / "starts"
        pre = proc.memory_info().rss
        start = time.perf_counter_ns()
        attempts, best, output = (
            fast.search(source, site) if arm == "fast" else baseline.search(source, site, folder)
        )
        ms = (time.perf_counter_ns() - start) / 1e6
        post = proc.memory_info().rss
        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    assert len(attempts) == len(r["attempts"]) == 5
    for a, b in zip(attempts, r["attempts"], strict=True):
        assert len(a["candidate"]) == 6 and len(a["hydrogens"]) == 11
        for k in ("index", "chi", "candidate", "hydrogens", "issues", "start_sha", "output_sha"):
            assert json.loads(json.dumps(a[k])) == b[k], (r["case"], arm, a["index"], k, a[k], b[k])
    assert (best["index"] if best else "") == r["index"]
    assert r["refusal"] == ("" if best else "all refused")
    if best:
        assert output == path.read_bytes() and panel.sha(output) == best["output_sha"]
    else:
        assert output is None and not path.exists()
    row = [
        r["case"],
        rep,
        position,
        arm,
        round(ms, 3),
        *[round(v / 2**20, 2) for v in (pre, post, peak)],
        "/".join(a["index"] for a in attempts),
        "/".join("+".join(a["issues"]) or "-" for a in attempts),
        r["index"] or "refused",
        panel.sha(output) if output else "",
        5,
        sum(json.loads(json.dumps(a)) == b for a, b in zip(attempts, r["attempts"], strict=True)),
    ]
    writer.writerow(row)
    fp.flush()


if __name__ == "__main__":
    if not __debug__ or sys.platform != "darwin":
        raise RuntimeError("Requires assertions and macOS RSS units")
    root = Path(sys.argv[1])
    root.mkdir()
    for key in (
        "OPENMM_CPU_THREADS",
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
    ):
        assert os.environ[key] == "1"
    six = list(load("light-seed-01", 6))
    with (root / "runs.csv").open("x") as fp:
        writer = csv.writer(fp, lineterminator="\n")
        writer.writerow(
            "case rep position arm ms pre_MiB post_MiB peak_MiB starts issues winner sha matched full_trace_matches".split()
        )
        arms = ["original", "fast"]
        for i, arm in enumerate(arms):
            run(six[0], arm, "warm", i)
        for rep in range(2):
            for j, c in enumerate(six):
                for i, arm in enumerate(arms[::-1] if (rep + j) % 2 else arms):
                    run(c, arm, rep + 1, i)
        for c in load("light-seed-history-01", 28):
            run(c, "fast", "history", 0)
