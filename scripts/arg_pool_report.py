"""Reconcile supplementary readbacks without overwriting the archived experiments."""

import csv
from pathlib import Path
from statistics import median

from scripts import arg_medoid as archive
from scripts.arg_loss import PANELS, unique
from scripts.ccd_pairs import FLAGGED, RELATED, broad, hit, quality

DOC = Path("docs/research")
ARMS = ("ten", "distinct", "bounded", "chi3", "chi4")


def read(name):
    with (DOC / f"arg-{name}-2026-12-22.csv").open() as stream:
        return list(csv.DictReader(stream))


def key(row):
    return row["source_sha"], row["index"], row["staged_sha"]


def reconcile():
    original = archive.read("shortlist-all")
    labels = {r["source_sha"]: r["panel"] for r in original}
    extra = read("pool-prefix") + read("pool-branch")
    evidence = unique(original + extra, key)
    if len({r["staged_sha"] for r in evidence.values()}) != len(evidence):
        raise ValueError("duplicate stage")
    unseen = {key(r) for r in extra}
    starts = read("prefix-attempts") + read("branch-starts")
    winners = read("prefix-results") + read("branch-choices")
    observed = {}
    for arm in (*ARMS, "control"):
        for d, panel in labels.items():
            group = [r for r in starts if r["arm"] == arm and r["source_sha"] == d]
            if [int(r.get("slot", r["position"])) for r in group] != list(range(1, 11)) or len(
                {r["index"] for r in group}
            ) != 10:
                raise ValueError("start order")
            valid = [r for r in group if not r["issues"]]
            items = [evidence[key(r)] for r in valid]
            for item in items:
                unseen.discard(key(item))
            [chosen] = [r for r in winners if r["arm"] == arm and r["source_sha"] == d]
            best = max(valid, key=lambda r: float(r["score"]))
            if key(chosen) != key(best):
                raise ValueError("winner mismatch")
            if arm == "control":
                if observed[d] != [key(r) for r in group]:
                    raise ValueError("different controls")
                continue
            if arm == "ten":
                observed[d] = [key(r) for r in group]
            w = evidence[key(best)]
            yield dict(
                case=w["case"],
                source_sha=d,
                panel=panel,
                arm=arm,
                index=w["index"],
                staged_sha=w["staged_sha"],
                passed=len(valid),
                pool_broad=sum(map(broad, items)),
                pool_quality=sum(map(quality, items)),
                attainable=int(any(map(hit, items))),
                available=int(any(float(i["sym_rmsd"]) <= 1 for i in items)),
                sym=w["sym_rmsd"],
                exact=w["exact_rmsd"],
                broad=int(broad(w)),
                quality=int(quality(w)),
                full=int(hit(w)),
            )
    if unseen or len(labels) != 34:
        raise ValueError("coverage")


def summarize(results):
    control = {r["source_sha"]: r for r in results if r["arm"] == "ten"}
    for panel, n in {"all": 34, **PANELS, "omit": 25}.items():
        for arm in ARMS:
            group = [
                r
                for r in results
                if r["arm"] == arm
                and (
                    panel in ("all", r["panel"])
                    or (panel == "omit" and r["case"][5:9] not in FLAGGED | RELATED)
                )
            ]
            if len(group) != n:
                raise ValueError("panel size")
            pairs = [(r, control[r["source_sha"]]) for r in group]
            mutual = [(r, b) for r, b in pairs if r["broad"] and b["broad"]]
            yield dict(
                panel=panel,
                arm=arm,
                n=n,
                **{
                    k: sum(r[k] for r in group)
                    for k in (
                        "passed",
                        "pool_broad",
                        "pool_quality",
                        "available",
                        "attainable",
                        "broad",
                        "quality",
                        "full",
                    )
                },
                changed=sum(r["index"] != b["index"] for r, b in pairs),
                gains=";".join(r["case"][5:9] for r, b in pairs if r["full"] > b["full"]),
                losses=";".join(r["case"][5:9] for r, b in pairs if r["full"] < b["full"]),
                common=len(mutual),
                sym=median(float(r["sym"]) for r, _ in mutual),
                control=median(float(b["sym"]) for _, b in mutual),
                exact=median(float(r["exact"]) for r, _ in mutual),
            )


if __name__ == "__main__":
    results = list(reconcile())
    summary = list(summarize(results))
    archive.write(DOC / "arg-pool-results-2026-12-22.csv", results)
    archive.write(DOC / "arg-pool-summary-2026-12-22.csv", summary)
