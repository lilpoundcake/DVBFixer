"""Reconcile paired cost evidence, including warm-ups and rejected fits."""

import csv
import sys
from pathlib import Path
from statistics import median

import numpy as np

from scripts.adaptive_trial import DOC, load, save


def summarize(rows):
    attempts = load("attempts")
    winners = {
        r["source_sha"]: r
        for r in csv.DictReader((DOC / "adaptive-fixed-2026-12-22.csv").read_text().splitlines())
        if r["starts"] == "10"
    }
    valid = {
        d: sum(
            r["source_sha"] == d
            and r["arm"] == "fifteen"
            and int(r["position"]) <= 10
            and not r["issues"]
            for r in attempts
        )
        for d in winners
    }
    traces = {}
    by_arm = {}
    for r in rows:
        d = r["source_sha"]
        if (
            traces.setdefault(d, r["trace"]) != r["trace"]
            or int(r["passed"]) != valid[d]
            or any(r[k] != winners[d][k] for k in ("index", "staged_sha"))
        ):
            raise ValueError("archive or trace drift")
        by_arm.setdefault((r["arm"], r["rep"]), []).append(r)
    if len(winners) != 34 or sum(valid.values()) != 263:
        raise ValueError("historical coverage")
    order = [r["source_sha"] for r in by_arm["control", "1"][1:]]
    if set(order) != winners.keys():
        raise ValueError("mask order")
    for arm in sorted({k[0] for k in by_arm}):
        for rep in ("1", "2"):
            group = by_arm[arm, rep]
            if (
                [r["source_sha"] for r in group]
                != order[:1] + (order if rep == "1" else order[::-1])
                or [int(r["position"]) for r in group] != list(range(35))
                or len({r["pid"] for r in group}) != 1
            ):
                raise ValueError("unexpected worker schedule")
            ms = [float(r["ms"]) for r in group[1:]]
            base = [float(r["ms"]) for r in by_arm["control", rep][1:]]
            ratio = median(v / b for v, b in zip(ms, base, strict=True))
            yield dict(
                arm=arm,
                rep=rep,
                median_ms=median(ms),
                p90_ms=float(np.percentile(ms, 90)),
                total_ms=sum(ms),
                total_ratio=sum(ms) / sum(base),
                paired_ratio=ratio,
                faster=sum(v < b for v, b in zip(ms, base, strict=True)),
                practical=int(ratio <= 0.9 and sum(ms) <= 0.9 * sum(base)),
                peak_MiB=max(float(r["peak_MiB"]) for r in group),
            )


if __name__ == "__main__":
    root = Path(sys.argv[1])
    with (root / "runs.csv").open() as stream:
        save(root / "summary.csv", list(summarize(list(csv.DictReader(stream)))))
