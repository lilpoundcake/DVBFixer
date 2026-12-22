"""Post-hoc live timing control: adaptive versus fixed ten on the same masks."""

import gc
import json
import os
import sys
from pathlib import Path
from statistics import median
from time import perf_counter

from scripts import adaptive_live as live
from scripts import ccd_fast
from scripts.shortlist_trial import old

PLAN = "db541f0a1eaa4506fc497ed7b584939e0b4ef885732052f19a1b81244bb9ddc8"
PINS = {
    "results": "169b9118dcd2fc0041b60f84a1458f42fb32776df8938927e5f36943fcf40631",
    "fixed": "11bf7a27b4a3ab96bf9af1707af04f809ef2f778d3d8578de17e25a418199439",
}
ARMS = ("adaptive", "ten")
RULE = """Post-hoc. One timed warm-up each on the first mask, excluded.
One measured pair per historical mask in frozen order, adaptive first on
even zero-based positions, ten first on odd. Time bytes through serialization.
Ten uses the first ten of fifteen in one batch. Verify starts, index and
winner SHA after timing. Paired differences are adaptive minus ten."""


def ten_plans(rows):
    lists = live.plans(rows)
    return {"ten": lists["fifteen"][:10]}


def measure(search, arm, digest, source, site):
    gc.collect()
    start = perf_counter()
    fits, best, result = search(source, site, arm)
    ms = (perf_counter() - start) * 1000
    return dict(
        source_sha=digest,
        arm=arm,
        starts=len(fits),
        ms=round(ms, 3),
        index=best["index"] if best else "",
        staged_sha=old.panel.sha(result) if result is not None else "",
    )


def verify(rows, warm):
    expected = {}
    for name, pin in PINS.items():
        path = Path(f"docs/research/adaptive-{name}-2026-12-22.csv")
        old.checked(path, pin)
        for r in old.read(path):
            if name == "fixed" and r["starts"] != "10":
                continue
            key = (r["source_sha"], "ten" if name == "fixed" else "adaptive")
            if key in expected:
                raise ValueError("duplicate reference")
            expected[key] = r
    if len(rows) != 68 or {(r["source_sha"], r["arm"]) for r in rows} != expected.keys():
        raise ValueError("pair coverage")
    for r in rows + warm:
        key = (r["source_sha"], r["arm"])
        if any(str(r[k]) != expected[key][k] for k in ("starts", "index", "staged_sha")):
            raise ValueError(f"winner changed: {key}")


def summarize(rows):
    groups = {arm: {r["source_sha"]: r for r in rows if r["arm"] == arm} for arm in ARMS}
    summary = {}
    for arm, group in groups.items():
        times = [r["ms"] for r in group.values()]
        summary[arm] = dict(
            attempts=sum(r["starts"] for r in group.values()),
            total_ms=round(sum(times), 3),
            median_ms=round(median(times), 4),
        )
    a, t = groups["adaptive"], groups["ten"]
    diff = [round(a[d]["ms"] - t[d]["ms"], 3) for d in a]
    summary["paired"] = dict(
        verified_winners=len(rows),
        same_winner=sum(all(a[d][k] == t[d][k] for k in ("index", "staged_sha")) for d in a),
        adaptive_faster=sum(x < 0 for x in diff),
        ten_faster=sum(x > 0 for x in diff),
        ties=diff.count(0),
        median_adaptive_minus_ten_ms=round(median(diff), 4),
        median_adaptive_over_ten=round(median(a[d]["ms"] / t[d]["ms"] for d in a), 5),
    )
    return summary


def run(out):
    threads = (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "OPENMM_CPU_THREADS",
        "VECLIB_MAXIMUM_THREADS",
    )
    if any(os.getenv(k) != "1" for k in threads):
        raise ValueError("requires one thread")
    prior = json.loads(old.checked(Path("tmp/adaptive-live-01/plan.json"), PLAN))
    old.checked(live.__file__, prior["code"])
    masks = [(case["source_sha"], source, site) for case, source, site in old.masks()]
    if len(masks) != 34 or [m[0] for m in masks] != prior["sources"]:
        raise ValueError("changed masks")
    out.mkdir()
    old.save(
        out / "plan.json",
        dict(rule=RULE, prior=PLAN, pins=PINS, code=old.panel.sha(Path(__file__).read_bytes())),
    )
    searches = dict(adaptive=live.search, ten=ccd_fast._bind(live.search, plans=ten_plans))
    live.weights()
    warm = [measure(searches[arm], arm, *masks[0]) for arm in ARMS]
    rows = []
    for j, mask in enumerate(masks):
        for arm in ARMS[::-1] if j % 2 else ARMS:
            rows.append(measure(searches[arm], arm, *mask))
    verify(rows, warm)
    old.write(out / "runs.csv", rows)
    summary = summarize(rows)
    old.save(out / "summary.json", summary)
    print(summary)


if __name__ == "__main__":
    run(Path(sys.argv[1]))
