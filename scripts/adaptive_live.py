"""Time live ARG search on the historical 34 masked inputs."""

import gc
import os
import sys
from pathlib import Path
from statistics import median
from time import perf_counter

from scripts import ccd_fast, contact_rank
from scripts.contact_fast import weights
from scripts.shortlist_trial import old, plans

ARMS = ("five", "adaptive", "fifteen")
PINS = {
    "attempts": "ecc4f4ccec3ec2c0d9634116b3cf027f4ac7df1f0ba3120b0317e9524371f8ee",
    "winners": "fd0f64e65988a0c73f83419fd8686939675816e5d3e27e8fd42cb66d33593231",
}
RULE = """One warm-up per arm on mask one, then one measured pass on all 34
in old.masks order, rotating five/adaptive/fifteen left once per mask.
Time masked bytes through winner serialization, full shortlist_live grid.
Crystal-clear starts by steric then numeric ID. Fixed arms in one batch.
Adaptive: first five then only ranks 6-15 if fewer than three valid or
top two valid refined_bonus scores differ by strictly less than 2.0.
Max valid refined_bonus, stable ties. Compare all attempts and decisions
including warm-up to pinned five/fifteen records after search. No RMSD."""


def expand(scores):
    ranked = sorted(scores, reverse=True)
    return len(ranked) < 3 or ranked[0] - ranked[1] < 2.0


def batch(source, site, rows, ids):
    def selected(*_):
        for i in ids:
            row = rows[int(i)]
            pose = dict(zip(old.light.NAMES, row["points"], strict=True))
            yield row["initial"], int(i), row["chi"], pose

    fits, _, _ = ccd_fast._bind(ccd_fast.search, _grid=selected)(source, site)
    if [a["index"] for a in fits] != ids:
        raise ValueError("start order changed")
    for a in fits:
        a["radial"] = rows[int(a["index"])]["radial"]
    for j in range(0, len(ids), 5):
        part = {a["index"]: a for a in fits[j : j + 5]}
        if all(a["issues"] for a in part.values()):
            continue
        trace = dict(lists={"final": list(part)}, attempts=part)
        for r in contact_rank.evaluate(trace, source, site, weights()):
            part[r["index"]]["score"] = r["refined_bonus"]
    return fits


def search(source, site, arm):
    target = dict(res="ARG", site=list(site), names=old.light.NAMES)
    case = dict(source_sha=old.panel.sha(source), targets=[target])
    rows = old.pool(source, site, case, weights())
    lists = plans(rows)
    ids = lists["five" if arm == "adaptive" else arm]
    fits = batch(source, site, rows, ids)
    if arm == "adaptive" and expand(a["score"] for a in fits if not a["issues"]):
        fits.extend(batch(source, site, rows, lists["fifteen"][5:]))
    best = max((a for a in fits if not a["issues"]), key=lambda a: a["score"], default=None)
    result = old.staged_bytes(case, source, best["candidate"]) if best else None
    if best and old.panel.sha(result) != best["output_sha"]:
        raise ValueError("winner bytes")
    return fits, best, result


def compare(row, fits, attempts, winners):
    d, arm = row["source_sha"], row["arm"]
    if arm == "adaptive":
        scores = [float(a["score"]) for a in attempts[d, "five"] if not a["issues"]]
        arm = "fifteen" if expand(scores) else "five"
    for pos, (a, b) in enumerate(zip(fits, attempts[d, arm], strict=True), 1):
        actual = (
            str(pos),
            a["index"],
            a["output_sha"],
            ";".join(a["issues"]),
            str(a.get("score", "")),
        )
        if actual != tuple(b[k] for k in ("position", "index", "staged_sha", "issues", "score")):
            raise ValueError(f"attempt changed: {d} {arm} {pos}")
    winner = winners[d, arm]
    if any(row[k] != winner[k] for k in ("index", "staged_sha")):
        raise ValueError(f"winner changed: {d} {arm}")


def run(out):
    threads = (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "OPENMM_CPU_THREADS",
        "VECLIB_MAXIMUM_THREADS",
    )
    if any(os.getenv(k) != "1" for k in threads):
        raise ValueError("requires one thread")
    masks = [(case["source_sha"], source, site) for case, source, site in old.masks()]
    sources = [d for d, _, _ in masks]
    if len(masks) != 34 or len(set(sources)) != 34:
        raise ValueError("mask coverage")
    out.mkdir()
    old.save(
        out / "plan.json",
        dict(
            rule=RULE,
            sources=sources,
            pins=PINS,
            training=old.TRAIN_SHA,
            code=old.panel.sha(Path(__file__).read_bytes()),
        ),
    )
    weights()
    records = []
    for j, (d, source, site) in enumerate(masks[:1] + masks, -1):
        shift = max(0, j) % 3
        for arm in ARMS[shift:] + ARMS[:shift]:
            gc.collect()
            start = perf_counter()
            fits, best, result = search(source, site, arm)
            ms = (perf_counter() - start) * 1000
            row = dict(
                source_sha=d,
                arm=arm,
                starts=len(fits),
                ms=round(ms, 3),
                index=best["index"] if best else "",
                staged_sha=old.panel.sha(result) if result is not None else "",
            )
            records.append((row, fits))

    paths = {k: Path(f"docs/research/shortlist-{k}-2026-12-22.csv") for k in PINS}
    for k, path in paths.items():
        old.checked(path, PINS[k])
    attempts = {}
    for a in old.read(paths["attempts"]):
        attempts.setdefault((a["source_sha"], a["arm"]), []).append(a)
    winners = {(r["source_sha"], r["arm"]): r for r in old.read(paths["winners"])}
    for row, fits in records:
        compare(row, fits, attempts, winners)
    rows = [r for r, _ in records[3:]]
    old.write(out / "runs.csv", rows)
    summary = {}
    for arm in ARMS:
        group = [r for r in rows if r["arm"] == arm]
        times = [r["ms"] for r in group]
        summary[arm] = dict(
            median_ms=median(times),
            total_ms=round(sum(times), 3),
            attempts=sum(r["starts"] for r in group),
            fifteen=sum(r["starts"] == 15 for r in group),
        )
    old.save(
        out / "summary.json",
        dict(
            measured=summary,
            verified_decisions=len(records),
            verified_attempts=sum(len(fits) for _, fits in records),
        ),
    )
    print(summary)


if __name__ == "__main__":
    run(Path(sys.argv[1]))
