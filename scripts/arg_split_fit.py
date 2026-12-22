"""Paired heavy-atom readback for split ARG restraint experiments."""

import csv
import json
import sys
from collections import Counter
from pathlib import Path
from statistics import median

from scripts import arg_curvature as baseline
from scripts import arg_medoid as archive
from scripts import ten_combined, ten_kernel
from scripts.ccd_fast import _bind
from scripts.ten_bench import sha

RULE = """Historical 28+6 ARG masks only. Live ten_combined control verified against
archived ten-runs traces and shortlist attempts. Same ten starts per arm.
Primary distal chi3-4, secondary proximal chi1-2: subtract 1.125*x[s]@x[s]
in radians and 2.25*x[s] from its gradient only during optimization. Keep
original after, gates and stable ranking. Seal plan + choices before parent.
Direct six-heavy RMSD <=1 A, NH1/NH2 symmetric primary and exact secondary.
Compare selected and any passing hit paired vs control; no winner counts
as miss. Report winner medians among selections, indices and refusals.
No downstream H, licensed data, reserved cases or qualification."""
ARMS = {"control": None, "distal": [2, 4], "proximal": [0, 2]}


def build(bounds):
    if bounds is None:
        return ten_combined.search
    s = slice(*bounds)

    def objective(*args):
        transform, score, fun = ten_kernel.objective(*args)

        def shifted(x):
            value, gradient = fun(x)
            g = gradient.copy()
            g[s] -= 2.25 * x[s]
            return value - 1.125 * (x[s] @ x[s]), g

        return transform, score, shifted

    return ten_combined.build(objective)


def plan():
    return dict(
        rule=RULE,
        arms=ARMS,
        pins=archive.PINS,
        training=baseline.old.TRAIN_SHA,
        scripts={
            Path(p).name: sha(Path(p).read_bytes())
            for p in (__file__, baseline.__file__, ten_combined.__file__, ten_kernel.__file__)
        },
    )


# Reuse the archived control checks, CSV schema and sealed parent join unchanged.
freeze = _bind(baseline.freeze, ARMS=ARMS, build=build, plan=plan)
readback = _bind(baseline.report, ARMS=ARMS, plan=plan)


def paired(control, arm, key):
    return {
        name: [d for d, r in arm.items() if (control[d][key], r[key]) == pair]
        for name, pair in (
            ("gain", ("0", "1")),
            ("loss", ("1", "0")),
            ("both", ("1", "1")),
            ("neither", ("0", "0")),
        )
    }


def report(root, pin):
    readback(root, pin)
    with (root / "results.csv").open() as stream:
        results = list(csv.DictReader(stream))
    with (root / "choices.csv").open() as stream:
        choices = list(csv.DictReader(stream))
    summary = {"seal": pin}
    for arm in ARMS:
        rows = {r["case"]: r for r in results if r["arm"] == arm}
        if len(rows) != 34:
            raise ValueError("case labels")
        if arm == "control":
            control = rows
        failures = Counter(r["issues"] for r in choices if r["arm"] == arm and r["issues"])
        stats = summary[arm] = dict(
            rejected=sum(failures.values()),
            reasons=failures,
            no_winner=[d for d, r in rows.items() if not r["index"]],
            changed_indices={
                d: [control[d]["index"], r["index"]]
                for d, r in rows.items()
                if control[d]["index"] != r["index"]
            },
        )
        for metric in ("sym", "exact"):
            values = [float(r[metric]) for r in rows.values() if r[metric]]
            stats[metric + "_median"] = median(values) if values else None
            for suffix in ("_hit", "_available"):
                key = metric + suffix
                stats[key] = sum(int(r[key]) for r in rows.values())
                if arm != "control":
                    stats[key + "_paired"] = paired(control, rows, key)
    (root / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False))


if __name__ == "__main__":
    root = Path(sys.argv[1])
    if len(sys.argv) == 2:
        freeze(root)
    else:
        report(root, sys.argv[2])
