"""Private ten-start control. Only the local L-BFGS-B objective differs."""

import gc
import json
import os
from pathlib import Path
from statistics import median
from time import perf_counter
from types import SimpleNamespace

import numpy as np

from scripts import adaptive_live as live
from scripts import adaptive_pair as pair
from scripts import ccd_fast
from scripts import light_arg as light
from scripts.ccd_fast import _bind
from scripts.shortlist_trial import old


def _cross(a, b):
    """Same component products and subtractions as np.cross for 3-vectors."""
    x, y, z = a.T
    u, v, w = b.T
    result = np.empty_like(a)
    result.T[:] = y * w - z * v, z * u - x * w, x * v - y * u
    return result


def _kinematics(frame):
    # Derive membership from the frozen implementation once per start.
    initial = frame | light.place(frame, "ARG")
    _, incidence = _bind(light.kinematics, place=lambda *_: initial)(frame)
    names = light.MOVING + ["CA", "CB"]
    start = np.array([initial[n] for n in names])
    groups = []
    for row in incidence:
        ids = row.nonzero()[0]
        span = slice(ids[0], ids[-1] + 1)
        groups.append(span if span.stop - span.start == len(ids) else ids)
    chain = [names.index(n) for n in light.AXIS]
    centers = [names.index(n) for n in light.PARENTS]
    cd, ne, cz = map(names.index, ("CD", "NE", "CZ"))

    def transform(x):
        p = start.copy()
        axes = np.empty((10, 3))
        origins = np.empty_like(axes)
        for i, g in enumerate(groups):
            if i < 4:
                c = p[chain[i + 1]]
                axes[i] = light.unit(c - p[chain[i]])
            else:
                c = p[centers[i - 4]]
                if i < 7:
                    axes[i] = axes[i - 4]
                else:
                    axes[i] = light.unit(_cross(p[cd if i == 7 else ne] - c, p[cz] - c))
            origins[i] = c
            p[g] = c + light.Rotation.from_rotvec(axes[i] * x[i]).apply(p[g] - c)
        return p[: len(light.MOVING)], axes, origins

    return transform, incidence


def objective(frame, cuts, fixed):
    transform, incidence = _kinematics(frame)
    # Scratch belongs to one sequential solver. Keep the full distance matrix
    # and C-order enumeration, including the two separate scatter passes.
    n, width = cuts.shape
    points = np.empty((width, 3))
    points[n:] = fixed
    distances = np.empty_like(cuts, order="C")
    active = np.empty(cuts.shape, dtype=bool)
    twice = 2 * light.WEIGHT

    def score(p, x):
        points[:n] = p
        light.cdist(p, points, out=distances)
        np.less(distances, cuts, out=active)
        ids = active.ravel().nonzero()[0]
        i, j = np.divmod(ids, width)
        d = distances.ravel()[ids]
        if (d < 1e-10).any():
            raise ValueError("coincident nonbonded pair")
        overlap = cuts.ravel()[ids] - d
        excess = np.maximum(0, overlap - 0.30)
        value = overlap @ overlap + 8 * (excess @ excess) + light.WEIGHT @ (x * x)
        grad = np.zeros_like(p)
        g = ((-2 * overlap - 16 * excess) / d)[:, None] * (p[i] - points[j])
        np.add.at(grad, i, g)
        internal = j < n
        np.add.at(grad, j[internal], -g[internal])
        return float(value), grad

    def fun(x):
        p, axes, origins = transform(x)
        value, grad = score(p, x)
        torque = incidence @ _cross(p, grad) - _cross(origins, incidence @ grad)
        return value, np.sum(torque * axes, axis=1) + twice * x

    return transform, score, fun


def _solver_search():
    local = SimpleNamespace(**vars(light))
    local.optimize = _bind(light.optimize, objective=objective)
    batch = _bind(
        live.batch,
        ccd_fast=SimpleNamespace(_bind=_bind, search=_bind(ccd_fast.search, light=local)),
    )
    return _bind(live.search, plans=pair.ten_plans, batch=batch)


_ten = _solver_search()
_control = _bind(live.search, plans=pair.ten_plans)


def search(source, site):
    return _ten(source, site, "ten")


RULE = """Historical 34 masks in pinned order. Preload weights. Exclude one warm
pair on mask one. One timed pair per mask, control first on even zero-based
positions, kernel first on odd. GC before each; bytes to winner serialization.
Compare both arms including warmup with fifteen positions 1-10 (ordered index,
output SHA, joined issues, score text including blanks) and fixed ten (count,
index, winner SHA). Also compare complete fit and winner representations and
output bytes. Retain mismatches. Paired savings control minus kernel in ms,
speed ratio control/kernel. No new masks or changes to grid or ranking."""


def _check(result, attempts, decision):
    fits, best, output = result
    bad = []
    for pos, fit in enumerate(fits, 1):
        row = (
            str(pos),
            fit["index"],
            fit["output_sha"],
            ";".join(fit["issues"]),
            str(fit.get("score", "")),
        )
        if pos > len(attempts) or row != attempts[pos - 1]:
            bad.append(pos)
    bad.extend(range(len(fits) + 1, len(attempts) + 1))
    actual = (
        str(len(fits)),
        best["index"] if best else "",
        old.panel.sha(output) if output is not None else "",
    )
    return bad, actual != decision


def run(out):
    if any(
        os.getenv(k) != "1"
        for k in (
            "OMP_NUM_THREADS",
            "OPENBLAS_NUM_THREADS",
            "OPENMM_CPU_THREADS",
            "VECLIB_MAXIMUM_THREADS",
        )
    ):
        raise ValueError("requires one thread")
    prior = json.loads(old.checked(Path("tmp/adaptive-live-01/plan.json"), pair.PLAN))
    old.checked(live.__file__, prior["code"])
    masks = [(c["source_sha"], data, site) for c, data, site in old.masks()]
    if (
        len(set(prior["sources"])) != 34
        or len(masks) != 34
        or [m[0] for m in masks] != prior["sources"]
    ):
        raise ValueError("mask coverage")
    pins = dict(attempts=live.PINS["attempts"], fixed=pair.PINS["fixed"])
    paths = dict(
        attempts=Path("docs/research/shortlist-attempts-2026-12-22.csv"),
        fixed=Path("docs/research/adaptive-fixed-2026-12-22.csv"),
    )
    for name, path in paths.items():
        old.checked(path, pins[name])
    attempts = {}
    for r in old.read(paths["attempts"]):
        if r["arm"] == "fifteen" and int(r["position"]) <= 10:
            attempts.setdefault(r["source_sha"], []).append(
                tuple(r[k] for k in ("position", "index", "staged_sha", "issues", "score"))
            )
    decisions = {
        r["source_sha"]: (r["starts"], r["index"], r["staged_sha"])
        for r in old.read(paths["fixed"])
        if r["starts"] == "10"
    }
    if (
        attempts.keys() != decisions.keys()
        or set(prior["sources"]) != decisions.keys()
        or any(len(a) != 10 for a in attempts.values())
    ):
        raise ValueError("reference coverage")
    out.mkdir()
    old.save(
        out / "plan.json",
        dict(
            rule=RULE, prior=pair.PLAN, pins=pins, code=old.panel.sha(Path(__file__).read_bytes())
        ),
    )
    live.weights()
    rows = []
    for j, (digest, source, site) in enumerate(masks[:1] + masks, -1):
        times, results = {}, {}
        arms = (("control", _control), ("kernel", _ten))
        for name, fn in arms[::-1] if j > 0 and j % 2 else arms:
            gc.collect()
            start = perf_counter()
            result = fn(source, site, "ten")
            times[name] = round(1000 * (perf_counter() - start), 3)
            results[name] = result
        row = dict(source_sha=digest, control_ms=times["control"], kernel_ms=times["kernel"])
        for name, _ in arms:
            bad, changed = _check(results[name], attempts[digest], decisions[digest])
            row[name + "_bad_positions"] = ";".join(map(str, bad))
            row[name + "_bad_decision"] = int(changed)
        a, b = results["control"], results["kernel"]
        row["different"] = int(repr(a[:2]) != repr(b[:2]) or a[2] != b[2])
        rows.append(row)
    old.write(out / "pairs.csv", rows[1:])
    ok = not any(
        row["different"]
        or row["control_bad_positions"]
        or row["control_bad_decision"]
        or row["kernel_bad_positions"]
        or row["kernel_bad_decision"]
        for row in rows
    )
    control, kernel = ([r[k + "_ms"] for r in rows[1:]] for k, _ in arms)
    pairs = list(zip(control, kernel, strict=True))
    summary = dict(
        equivalent=ok,
        warm=rows[0],
        masks=len(pairs),
        expected_attempts_per_arm=sum(map(len, attempts.values())),
        expected_decisions_per_arm=len(decisions),
        median_control_ms=median(control),
        median_kernel_ms=median(kernel),
        faster=sum(a > b for a, b in pairs),
        median_saved_ms=median(a - b for a, b in pairs),
        median_ratio=median(a / b for a, b in pairs),
        total_ratio=sum(control) / sum(kernel),
    )
    old.save(out / "summary.json", summary)
    print(summary)
    if not ok:
        raise ValueError("equivalence failed")


if __name__ == "__main__":
    run(Path("tmp/ten-kernel-01"))
