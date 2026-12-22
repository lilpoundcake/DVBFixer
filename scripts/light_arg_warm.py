"""Run from repository root with PYTHONPATH=src:. Use --clear-topology after baseline."""

import contextlib
import csv
import io
import json
import os
import resource
import subprocess
import sys
import traceback
from collections import Counter
from pathlib import Path
from statistics import median
from time import perf_counter

from scripts import light_arg_time as timing

ROOT = Path("tmp/light-warm-01")
CLEARED = Path("tmp/light-warm-cleared-01")
METHODS = ("pdbfixer", "local")


def peak():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (
        2**20 if sys.platform == "darwin" else 1024
    )


def worker(method, root=ROOT):
    plan = json.loads((root / "plan.json").read_bytes())
    clear = plan.get("clear_topology", False)
    inputs = {
        j["label"]: (timing.checked(j["source"], j["source_sha"]), tuple(j["site"]))
        for j in plan["jobs"]
    }
    if method == "local":
        from scripts.light_arg_seed import search

    if clear:
        from scripts.chemical_reconstruction_geometry_comparison import topology

    with (root / f"{method}.jsonl").open("x") as stream:
        for n, labels in enumerate(plan["rounds"]):
            for label in labels:
                data, site = inputs[label]
                folder = root / f"{method}-{n}-{label}"
                row = dict(method=method, pid=os.getpid(), round=n, mask=label,
                           source_sha=timing.digest(data), output_sha="", winner="",
                           status="error")
                log = io.StringIO()
                try:
                    with contextlib.redirect_stdout(log):
                        start = perf_counter()
                        try:
                            if method == "local":
                                attempts, best, output = search(data, site, folder)
                            else:
                                result = timing.pdbfixer_run(data, site)
                        finally:
                            row["wall_s"] = perf_counter() - start
                            row["peak_mib"] = peak()
                            if clear:
                                row["before_clear"] = topology.cache_info()._asdict()
                                t = perf_counter()
                                topology.cache_clear()
                                row["clear_s"] = perf_counter() - t
                                row["after_clear"] = topology.cache_info()._asdict()
                    if method == "local":
                        row["attempts"] = attempts
                        if best is None:
                            row["status"] = "refused"
                        else:
                            row.update(winner=best["index"], output_sha=timing.digest(output))
                            (folder / "winner.pdb").write_bytes(output)
                            row["status"] = "returned"
                    else:
                        row.update(result)
                        row["status"] = "exhausted" if "exhausted" in log.getvalue() else "returned"
                except Exception:
                    row.update(status="error", error=traceback.format_exc())
                row["log"] = log.getvalue()
                print(json.dumps(row, allow_nan=False), file=stream, flush=True)


def signature(root, row):
    folder = root / f"local-{row['round']}-{row['mask']}"
    attempts = []
    for a in row.get("attempts", []):
        timing.checked(folder / f"{a['index']}.pdb", a["start_sha"])
        attempts.append((a["index"], a["start_sha"], a["output_sha"], a["issues"]))
    if row["output_sha"]:
        timing.checked(folder / "winner.pdb", row["output_sha"])
    return row["source_sha"], row["status"], row["winner"], row["output_sha"], attempts


def cleared_control():
    plan = json.loads((ROOT / "plan.json").read_bytes())
    if (plan["threads"], plan["python"], plan["platform"]) != (
        timing.THREADS, sys.version, sys.platform
    ):
        raise ValueError("Baseline environment changed")
    for name, sha in plan["hashes"].items():
        if name != "light_arg_warm.py":
            timing.checked(Path("scripts") / name, sha)
    original = (ROOT / "local.jsonl").read_bytes()
    baseline = list(map(json.loads, original.splitlines()))
    order = [(n, label) for n, labels in enumerate(plan["rounds"]) for label in labels]
    if len(order) != 19 or [(r["round"], r["mask"]) for r in baseline] != order:
        raise ValueError("Unexpected baseline schedule")
    plan.update(methods=["local"], clear_topology=True, baseline_sha=timing.digest(original))
    plan["timing"] += " Only topology.cache_clear() after each search, timed separately."
    plan["hashes"]["light_arg_warm.py"] = timing.digest(Path(__file__).read_bytes())
    CLEARED.mkdir()
    (CLEARED / "plan.json").write_text(json.dumps(plan, indent=2))
    subprocess.run([sys.executable, __file__, "--cleared-worker"], check=True,
                   env={**os.environ, **timing.THREADS})
    rows = list(map(json.loads, (CLEARED / "local.jsonl").read_bytes().splitlines()))
    if len({r["pid"] for r in rows}) != 1 or [(r["round"], r["mask"]) for r in rows] != order:
        raise ValueError("Incomplete batch")
    matches = []
    with (CLEARED / "comparison.csv").open("x", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow("round mask base_ms search_ms clear_ms base_peak_mib peak_mib hits misses "
                        "maxsize size_before size_after status winner all_match output_sha".split())
        for b, r in zip(baseline, rows, strict=True):
            info = r["before_clear"]
            matches.append(signature(ROOT, b) == signature(CLEARED, r))
            writer.writerow([
                r["round"], r["mask"], round(1000*b["wall_s"], 3), round(1000*r["wall_s"], 3),
                round(1000*r["clear_s"], 3), round(b["peak_mib"], 3), round(r["peak_mib"], 3),
                info["hits"], info["misses"], info["maxsize"], info["currsize"],
                r["after_clear"]["currsize"], r["status"], r["winner"], matches[-1], r["output_sha"],
            ])
    summary = dict(matched=sum(matches), calls=len(rows))
    for key, batch in (("baseline", baseline), ("cleared", rows)):
        times = [r["wall_s"] for r in batch if r["round"]]
        peaks = [max(r["peak_mib"] for r in batch if r["round"] == n) for n in range(4)]
        summary[key] = dict(median_ms=1000*median(times), total_s=sum(times),
                            clear_s=sum(r.get("clear_s", 0) for r in batch if r["round"]),
                            peaks_mib=peaks, growth_mib=peaks[-1]-peaks[0])
    (CLEARED / "summary.json").write_text(json.dumps(summary, indent=2))
    print(summary)
    if not all(matches):
        raise ValueError("Output or attempt mismatch")


def main():
    jobs = list(timing.jobs("pdbfixer"))
    for job in jobs:
        del job["mode"], job["files"]
    labels = [j["label"] for j in jobs]
    if len(set(labels)) != 6 or labels[0] != "long-2DYI-after-CB-A2":
        raise ValueError(labels)
    rounds = [labels[:1]] + [labels[i:] + labels[:i] for i in range(3)]
    plan = dict(jobs=jobs, rounds=rounds, threads=timing.THREADS, python=sys.version,
                platform=sys.platform, methods=METHODS,
                timing="Round 0 excluded. Wall around function only, inputs in memory. "
                       "Peak RSS cumulative per method through call. Winner save excluded.",
                hashes={name: timing.digest((Path("scripts") / name).read_bytes())
                        for name in ("light_arg.py", "light_arg_seed.py", "light_arg_panel.py",
                                     "light_arg_warm.py", "light_arg_time.py")})
    ROOT.mkdir()
    (ROOT / "plan.json").write_text(json.dumps(plan, indent=2))
    summary = {}
    with (ROOT / "comparison.csv").open("x", newline="") as stream:
        fields = ("method", "round", "mask", "wall_ms", "peak_mib", "status", "winner",
                  "rejected_starts", "source_sha", "output_sha")
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        for method in METHODS:
            subprocess.run([sys.executable, __file__, method], check=True,
                           env={**os.environ, **timing.THREADS})
            rows = list(map(json.loads, (ROOT / f"{method}.jsonl").read_text().splitlines()))
            if [(r["round"], r["mask"]) for r in rows] != [
                (n, label) for n, group in enumerate(rounds) for label in group
            ]:
                raise ValueError("Incomplete run")
            for r in rows:
                rejected = sum(bool(a["issues"]) for a in r["attempts"]) if "attempts" in r else ""
                writer.writerow(dict(r, wall_ms=round(1000*r["wall_s"], 3),
                                     peak_mib=round(r["peak_mib"], 3), rejected_starts=rejected))
            summary[method] = {}
            for label in [*labels, "pooled"]:
                group = [r for r in rows if r["round"] and label in ("pooled", r["mask"])]
                times = [1000*r["wall_s"] for r in group]
                summary[method][label] = dict(
                    median_ms=median(times), total_ms=sum(times), n=len(group),
                    peak_mib=max(r["peak_mib"] for r in group),
                    statuses=Counter(r["status"] for r in group),
                )
            print(method, summary[method]["pooled"], flush=True)
    (ROOT / "summary.json").write_text(json.dumps(summary, indent=2))


if __name__ == "__main__":
    if len(sys.argv) == 1:
        main()
    elif sys.argv[1:] == ["--clear-topology"]:
        cleared_control()
    elif sys.argv[1:] == ["--cleared-worker"]:
        worker("local", CLEARED)
    elif sys.argv[1:] in ([m] for m in METHODS):
        worker(sys.argv[1])
    else:
        raise SystemExit("Run without arguments or with --clear-topology")
