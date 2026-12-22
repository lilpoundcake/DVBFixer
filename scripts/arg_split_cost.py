"""Paired marginal cost: control search then one extra fit, input bytes in memory."""

import os
import sys
from pathlib import Path
from time import perf_counter_ns

from scripts import arg_split_replay as trial
from scripts.arg_loss import load
from scripts.arg_medoid import write
from scripts.ten_bench import THREADS
from scripts.ten_combined import search


def measure(case, data, site, control, extra):
    start = perf_counter_ns()
    _, best, _ = search(data, site)
    split = perf_counter_ns()
    repeated = trial.extra(data, site, best["index"])
    end = perf_counter_ns()
    if (
        best["output_sha"] != control["staged_sha"]
        or repeated["output_sha"] != extra["extra_sha"]
        or repeated["start_sha"] != extra["start_sha"]
        or ";".join(repeated["issues"]) != extra["rejected"]
    ):
        raise ValueError("timed output drift")
    return dict(
        case=case["label"],
        source_sha=case["source_sha"],
        control_ns=split - start,
        extra_ns=end - split,
        total_ns=end - start,
    )


def run(path, order):
    if order not in ("forward", "reverse") or any(os.getenv(t) != "1" for t in THREADS):
        raise ValueError("order or threads")
    inputs = list(trial.old.masks())
    if order == "reverse":
        inputs.reverse()
    controls = {r["source_sha"]: r for r in load("arg-split-fit-results") if r["arm"] == "control"}
    extra = {r["source_sha"]: r for r in load("arg-split-replay-choices")}
    rows = []
    for case, data, site in [inputs[0], *inputs]:
        d = case["source_sha"]
        rows.append(measure(case, data, site, controls[d], extra[d]))
    if len(rows) != 35:
        raise ValueError("coverage")
    write(path, rows[1:])


if __name__ == "__main__":
    run(Path(sys.argv[1]), sys.argv[2])
