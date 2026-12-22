"""Historical exposure five-start and retention replay. Freeze before readback."""

import json
import sys
from pathlib import Path

import numpy as np

from scripts.dec22_summary import metrics
from scripts.exposure_panel import (
    TRAIN,
    TRAIN_SHA,
    add_arm,
    adjusted,
    checked,
    local,
    radial_job,
    read,
    reconcile,
    verify_freeze,
    write,
)
from scripts.exposure_rank import exposure_scores

OLD = Path("tmp/dec22-transfer-01")
CACHES = (
    OLD,
    Path("tmp/next-arg-rank-transfer-01"),
    Path("tmp/next-arg-oracle-02"),
    Path("tmp/exposure-preserve-01"),
)
METHODS = ("exposure_five", "exposure_retain")
BASELINE = Path("docs/research/arg-five-transfer-2026-12-22.csv")


def save(path, data):
    with path.open("x") as stream:
        json.dump(data, stream, allow_nan=False, indent=2)


def freeze(root):
    verify_freeze(OLD)
    entries = json.loads((OLD / "grid.json").read_bytes())
    planar = [r for r in read(OLD / "choices.csv") if r["method"] == "planar"]
    if len(planar) != 10 or len(entries) != 10 or {r["source_sha"] for r in planar} != entries.keys():
        raise ValueError("incomplete panel")
    weights = np.array(json.loads(checked(TRAIN, TRAIN_SHA))["weights"])
    root.mkdir()
    logs, rows = [], []
    for r in planar:
        entry = entries[r["source_sha"]]
        job = adjusted(radial_job(entry, r, weights), weights, exposure_scores)
        indices, log = add_arm(root, entry, "exposure", job)
        logs.append(dict(log, exposure_grid=job[1]))
        for method, i in zip(METHODS, indices[1:], strict=True):
            rows.append(dict(r, method=method, index=i, refusal="" if i else log["refusal"]))
    write(root / "choices.csv", rows)
    save(root / "grid.json", entries)
    save(root / "trace.json", logs)
    files = ("grid.json", "choices.csv", "trace.json")
    save(root / "freeze.json", {f: local.sha((root / f).read_bytes()) for f in files})


def cache_index():
    cache = {}
    for base in CACHES:
        for r in read(base / "analytical/paired.csv"):
            if r.get("staged_sha") and r.get("pdb_sha") and r.get("dat_sha"):
                key = r["source_sha"], r["case"], r["staged_sha"]
                cache.setdefault(key, (base / r["case"] / r["index"], r))
    return cache


def reuse(root, panel, i, cache):
    case = panel["case"]
    label, digest = case["label"], case["source_sha"]
    staged = local.staged_bytes(case, checked(case["input"], digest), panel["poses"][i])
    key = digest, label, local.sha(staged)
    record = dict(case=label, index=i, staged_sha=key[-1], reused="")
    if key in cache:
        folder, r = cache[key]
        checked(folder / "input.pdb", key[-1])
        for ext in ("pdb", "dat"):
            checked(folder / "shared-heavy" / f"prepared.{ext}", r[f"{ext}_sha"])
        dest = root / label / i
        dest.parent.mkdir(exist_ok=True)
        dest.symlink_to(folder.resolve(), target_is_directory=True)
        record["reused"] = str(folder)
    return record


def replay(root):
    verify_freeze(root)
    panels = json.loads((root / "grid.json").read_bytes())
    choices = read(root / "choices.csv")
    cache = cache_index()
    links = {}
    for method in METHODS:
        rows = [r for r in choices if r["method"] == method]
        if len(rows) != 10:
            raise ValueError("incomplete choices")
        for panel, i in local.pilot_arg_readback.selections(panels, rows):
            key = panel["case"]["source_sha"], i
            if i and key not in links:
                links[key] = reuse(root, panel, i, cache)
        write(root / f"{method}-picks.csv", rows)
    write(root / "reuse.csv", list(links.values()))
    for method in METHODS:
        local.pilot_arg_readback.run(root, method, root / f"{method}-picks.csv")
    local.pilot_arg_probe.main(root, local.PROBE, [root / f"{m}.csv" for m in METHODS])
    local.pilot_arg_crosscheck.main(root, local.PROBE)
    reconcile(root, METHODS, root / "audit.csv")
    compare(root)


def compare(root):
    baseline = [dict(r, method="radial_five") for r in read(BASELINE) if r["method"] == "rank"]
    rows = baseline + read(root / "audit.csv")
    labels = {r["source_sha"]: r["case"] for r in baseline}
    flags = {r["case"]: r["related"] for r in read(OLD / "base/sequence.csv")}
    if (len(labels) != 10 or set(labels.values()) != flags.keys()
            or sum(not f for f in flags.values()) != 5
            or any(labels.get(r["source_sha"]) != r["case"] for r in rows)):
        raise ValueError("comparison panel mismatch")
    write(root / "comparison.csv", rows)
    clean = [r for r in rows if not flags[r["case"]]]
    report = dict(all=dict(metrics(rows)), unflagged=dict(metrics(clean)))
    save(root / "summary.json", report)


if __name__ == "__main__":
    {"freeze": freeze, "replay": replay, "compare": compare}[sys.argv[1]](Path(sys.argv[2]))
