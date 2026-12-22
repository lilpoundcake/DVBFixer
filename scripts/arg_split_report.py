"""Reconcile four paired restraint settings on the same historical ARG masks."""

import json
from pathlib import Path
from statistics import median

from scripts import arg_split_readback as trial
from scripts.arg_loss import PANELS, load, unique
from scripts.ccd_pairs import FLAGGED, RELATED, broad, hit, quality

ARMS = ("control", "distal", "proximal", "joint", "fixed")


def inputs():
    plan = json.loads((trial.DOC / "arg-split-audit-plan-2026-12-22.json").read_bytes())
    base = trial.read("choices", trial.BASE)
    split = load("arg-split-fit-choices")
    if (
        trial.archive.sha((trial.DOC / "arg-split-fit-choices-2026-12-22.csv").read_bytes())
        != plan["table"]
    ):
        raise ValueError("table drift")
    original = trial.archive.read("shortlist-all")
    labels = {r["source_sha"]: r["panel"] for r in original}
    known = {trial.key(r): (r, "old") for r in original}
    joint = unique(trial.read("soft-readback", trial.SOFT), trial.key)
    for k, r in joint.items():
        known.setdefault(k, (r, "joint"))
    tasks = {tuple(k): str(i) for i, batch in enumerate(plan["tasks"]) for k in batch}
    for r in load("arg-split-readbacks"):
        k = trial.key(r)
        if k in known:
            raise ValueError("duplicate readback")
        known[k] = r, tasks.pop(k)
    if tasks:
        raise ValueError("missing stages")
    for arm, name in zip(ARMS[:4], ("control", *plan["arms"], "soft"), strict=True):
        for w in trial.select(base if arm == "joint" else split, name):
            k = trial.key(w)
            r, origin = (joint[k], "joint") if arm == "joint" else known[k]
            if r["pdb_sha"] and any(
                r[q] != "True" for q in ("observed", "observed_edges", "full_edges")
            ):
                raise ValueError("preservation")
            yield arm, labels[k[0]], r, origin
    extra = unique(load("arg-split-replay-readbacks"), trial.key)
    if extra.keys() & known.keys():
        raise ValueError("unnecessary repeat")
    for w in load("arg-split-replay-choices"):
        k = trial.key(w)
        r, origin = known[k] if k in known else (extra.pop(k), "extra")
        if r["pdb_sha"] and any(
            r[q] != "True" for q in ("observed", "observed_edges", "full_edges")
        ):
            raise ValueError("preservation")
        yield "fixed", labels[k[0]], r, origin
    if extra:
        raise ValueError("unmatched repeat")


def results():
    for arm, panel, r, origin in inputs():
        yield dict(
            arm=arm,
            panel=panel,
            case=r["case"],
            source_sha=r["source_sha"],
            index=r["index"],
            staged_sha=r["staged_sha"],
            origin=origin,
            published=int(bool(r["pdb_sha"])),
            broad=int(broad(r)),
            quality=int(quality(r)),
            full=int(hit(r)),
            exact_full=int(quality(r) and float(r["exact_rmsd"]) <= 1),
            sym=r["sym_rmsd"],
            exact=r.get("exact_rmsd", ""),
            wide=r.get("after_wide", ""),
        )


def summary(rows):
    base = unique([r for r in rows if r["arm"] == "control"], lambda r: r["source_sha"])
    for panel, n in {"all": 34, **PANELS, "omit": 25}.items():
        for arm in ARMS:
            group = [
                r
                for r in rows
                if r["arm"] == arm
                and (
                    panel in ("all", r["panel"])
                    or (panel == "omit" and r["case"][5:9] not in FLAGGED | RELATED)
                )
            ]
            if len(group) != n or len({r["source_sha"] for r in group}) != n:
                raise ValueError("panel size")
            pairs = [(r, base[r["source_sha"]]) for r in group]
            common = [(r, b) for r, b in pairs if r["broad"] and b["broad"]]
            delta = [float(r["sym"]) - float(b["sym"]) for r, b in common]
            yield dict(
                panel=panel,
                arm=arm,
                n=n,
                **{
                    k: sum(r[k] for r in group)
                    for k in ("published", "broad", "quality", "full", "exact_full")
                },
                gains=";".join(r["case"][5:9] for r, b in pairs if r["full"] > b["full"]),
                losses=";".join(r["case"][5:9] for r, b in pairs if r["full"] < b["full"]),
                common=len(common),
                closer=sum(x < 0 for x in delta),
                farther=sum(x > 0 for x in delta),
                delta=median(delta) if common else "",
                **{
                    prefix + k: median(float(pair[j][k]) for pair in common) if common else ""
                    for k in ("sym", "exact")
                    for j, prefix in enumerate(("", "base_"))
                },
            )


if __name__ == "__main__":
    rows = list(results())
    stats = list(summary(rows))
    for label, table in (("results", rows), ("summary", stats)):
        trial.archive.write(Path(f"docs/research/arg-split-{label}-2026-12-22.csv"), table)
