"""Live controls for the local curvature of the threefold ARG penalty."""

import csv
import json
import sys
from pathlib import Path

import numpy as np

from scripts import arg_medoid as archive
from scripts import ten_combined, ten_kernel
from scripts.shortlist_trial import old
from scripts.ten_bench import sha, verify

RULE = """Historical 34 ARG masks. Fresh paired runs of ten_combined each, keep
the same ten starts. Only during optimization add +/- 9/8 times sum of
squared displacements of the four chi in radians. Positive matches the
curvature of 0.25*(1-cos(3*x)) at zero. Negative is a softer restraint
control. Original score and gates at readback. Seal before joining parent.
Heavy symmetric and exact availability, selection, paired changes; no new H."""
ARMS = {"control": 0, "strong": 1.125, "soft": -1.125}


def build(k):
    def objective(*args):
        transform, score, fun = ten_kernel.objective(*args)

        def shifted(x):
            value, gradient = fun(x)
            g = gradient.copy()
            g[:4] += 2 * k * x[:4]
            return value + k * (x[:4] @ x[:4]), g

        return transform, score, shifted

    return ten_combined.build(objective)


def plan():
    return dict(
        rule=RULE,
        script=sha(Path(__file__).read_bytes()),
        pins=archive.PINS,
        arms=ARMS,
        training=old.TRAIN_SHA,
    )


def freeze(root):
    root.mkdir()
    (root / "plan.json").write_text(json.dumps(plan(), indent=2))
    starts = archive.read("shortlist-attempts")
    runs = {
        r["source_sha"]: r
        for r in archive.read("ten-runs")
        if r["arm"] == "combined" and r["rep"] == "1" and r["position"] != "0"
    }
    rows = []
    for case, data, site in old.masks():
        d = sha(data)
        expected = [
            r
            for r in starts
            if r["source_sha"] == d and r["arm"] == "fifteen" and int(r["position"]) <= 10
        ]
        for arm, k in ARMS.items():
            run = build(k)(data, site)
            fits, best, _ = run
            if arm == "control":
                ref = runs.pop(d)
                if verify(run, expected, ref) != ref["trace"]:
                    raise ValueError("control drift")
                base = fits
            for pos, (a, b) in enumerate(zip(fits, base, strict=True), 1):
                if any(
                    a[key] != b[key] for key in ("index", "start_sha", "radial", "initial_overlap")
                ):
                    raise ValueError("start drift")
                rows.append(
                    dict(
                        source_sha=d,
                        parent_sha=case["parent_sha"],
                        arm=arm,
                        position=pos,
                        index=a["index"],
                        start_sha=a["start_sha"],
                        staged_sha=a["output_sha"],
                        issues=";".join(a["issues"]),
                        after=a["after"],
                        score=a.get("score", ""),
                        winner=int(a is best),
                        chi_norm=float(np.linalg.norm(a["degrees"][:4])),
                        candidate=json.dumps(a["candidate"], allow_nan=False),
                    )
                )
    if runs or len(rows) != 1020:
        raise ValueError("coverage")
    archive.write(root / "choices.csv", rows)
    print(archive.seal(root))


def summarize(group, ref):
    from scripts.ccd_availability import distances

    valid = [r for r in group if not r["issues"]]
    best = max(valid, key=lambda r: float(r["score"]), default=None)
    if any((r is best) != (r["winner"] == "1") for r in group):
        raise ValueError("winner")
    result = dict(
        passing=len(valid),
        index=best["index"] if best else "",
        staged_sha=best["staged_sha"] if best else "",
    )
    pairs = [distances(json.loads(r["candidate"]), ref) for r in valid]
    for j, key in enumerate(("exact", "sym")):
        result[key] = pairs[valid.index(best)][j] if best else ""
        result[key + "_hit"] = int(bool(best) and result[key] <= 1)
        result[key + "_available"] = int(any(pair[j] <= 1 for pair in pairs))
    return result


def report(root, pin):
    if archive.seal(root) != pin or json.loads((root / "plan.json").read_bytes()) != plan():
        raise ValueError("seal")
    with (root / "choices.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    results = []
    for case, _, site in old.masks():
        d = case["source_sha"]
        atoms = old.panel.inventory(old.checked(case["parent"], case["parent_sha"]))
        ref = {n: old.panel.xyz(atoms[*site, n]) for n in old.light.NAMES}
        for arm in ARMS:
            group = [r for r in rows if r["source_sha"] == d and r["arm"] == arm]
            if len(group) != 10 or any(r["parent_sha"] != case["parent_sha"] for r in group):
                raise ValueError("panel drift")
            results.append(dict(case=case["label"], source_sha=d, arm=arm, **summarize(group, ref)))
    archive.write(root / "results.csv", results)


if __name__ == "__main__":
    root = Path(sys.argv[1])
    if len(sys.argv) == 2:
        freeze(root)
    else:
        report(root, sys.argv[2])
