"""Reconcile the shortlist trial against all admitted downstream attempts."""

import math
import sys
from pathlib import Path

from scripts.ccd_pairs import DOC, FLAGGED, RELATED, broad, hit, pairs, quality
from scripts.shortlist_trial import ARMS, old, verify


def baseline():
    path = DOC / "contact-all-2026-12-22.csv"
    old.checked(path, "05c39b3591a0c744f45ef00c356b0f80a430f556de8bb4a91d6f9481946b032e")
    saved = {r["staged_sha"]: r for r in old.read(path) if r["index"]}
    picks = DOC / "contact-winners-2026-12-22.csv"
    old.checked(picks, "b6b9d693f859461590b9a348b4a1bfac46ff13858971d494360526c86f558566")
    control = {
        r["source_sha"]: saved[r["staged_sha"]]
        for r in old.read(picks)
        if r["arm"] == "refined_bonus"
    }
    return saved, control


def add_prior(attempts, winners):
    """Only join the independently sealed prior if its starts were all audited."""
    import json

    from scripts import rotamer_frequency as rf

    rf.verify("freeze.json", "57574ddbce5cd1a3eb84d947e6e85039937294a23b4b854942189d254b6f2583")
    rf.verify(
        "lists-freeze.json", "9c90a19d9f79fb0deb5818be77b635578a7e5b80f183022acce0f26e896b28e5"
    )
    masks = json.loads((rf.ROOT / "lists.json").read_bytes())["masks"]
    scores = {
        (r["source_sha"], r["index"]): r
        for r in old.read(rf.ROOT / "scores.csv")
        if r["arm"] == "prior"
    }
    wide = {(r["source_sha"], r["index"]): r for r in attempts if r["arm"] == "fifteen"}
    more = []
    for d, entry in masks.items():
        for pos, i in enumerate(entry["prior"], 1):
            a = wide[d, i]
            if not a["issues"]:
                row = scores.pop((d, i))
                if any(row[k] != a[k] for k in ("score", "staged_sha")):
                    raise ValueError("prior fit drift")
            more.append(dict(a, arm="prior", position=pos))
    if scores or len(more) != 170:
        raise ValueError("prior coverage")
    return attempts + more, winners + old.read(rf.ROOT / "winners.csv")


def reconcile(attempts, winners, audit, arms=ARMS):
    saved, ctrl = baseline()
    lookup = {(r["source_sha"], r["index"]): r for r in audit if r["index"]}
    needed = {(a["source_sha"], a["index"]) for a in attempts if not a["issues"]}
    if lookup.keys() != needed or len(lookup) != len(audit):
        raise ValueError("unmatched readback")
    if len({r["staged_sha"] for r in audit}) != len(lookup):
        raise ValueError("duplicate staged structure")
    if len(winners) != len(arms) * 34 or len(attempts) != 34 * (10 + 5 * len(arms)):
        raise ValueError("incomplete trial")
    picks = {(r["source_sha"], r["arm"]): r for r in winners}
    for d, baseline_row in ctrl.items():
        for arm in arms:
            w = picks[d, arm]
            group = [a for a in attempts if (a["source_sha"], a["arm"]) == (d, arm)]
            size = 15 if arm == "fifteen" else 5
            if [int(a["position"]) for a in group] != list(range(1, size + 1)) or len(
                {a["index"] for a in group}
            ) != size:
                raise ValueError("start coverage")
            valid = [a for a in group if not a["issues"]]
            if any(not math.isfinite(float(a["score"])) for a in valid) or any(
                a["issues"] and a["score"] for a in group
            ):
                raise ValueError("invalid score")
            best = max(valid, key=lambda a: float(a["score"]), default=None)
            if any(w[k] != (best[k] if best else "") for k in ("index", "staged_sha")):
                raise ValueError("selection drift")
            candidates = []
            for a in valid:
                r = lookup[d, a["index"]]
                if r["staged_sha"] != a["staged_sha"] or r["case"] != baseline_row["case"]:
                    raise ValueError("stage drift")
                if arm == "five":
                    ref = saved[a["staged_sha"]]
                    if any(ref[k] != r[k] for k in ref if k not in ("method", "panel")):
                        raise ValueError("changed control")
                candidates.append(r)
            if arm == "five" and w["staged_sha"] != baseline_row["staged_sha"]:
                raise ValueError("changed baseline winner")
            result = lookup[d, w["index"]] if best else dict(w, pdb_sha="", failed="no proposal")
            yield dict(
                result,
                arm=arm,
                panel=baseline_row["panel"],
                case=baseline_row["case"],
                starts=size,
                admitted=len(valid),
                any_near=int(any(float(r["sym_rmsd"]) <= 1 for r in candidates)),
                any_full=int(any(map(hit, candidates))),
                any_quality=int(any(map(quality, candidates))),
                full=int(hit(result)),
            )


def summarize(rows, arms=ARMS):
    _, ctrl = baseline()
    legacy = {
        r["source_sha"]: r
        for table in (
            "conjugated-development-2026-12-21",
            "local-transfer-2026-12-22",
            "exposure-new-2026-12-22",
        )
        for r in old.read(DOC / f"{table}.csv")
        if r["method"] == "legacy"
    }
    if legacy.keys() != ctrl.keys() or any(legacy[d]["case"] != r["case"] for d, r in ctrl.items()):
        raise ValueError("legacy mask mismatch")
    for arm in arms:
        group = [r for r in rows if r["arm"] == arm]
        if len(group) != 34 or {r["source_sha"] for r in group} != ctrl.keys():
            raise ValueError("panel coverage")
        for label, size in (
            ("all", 34),
            ("development", 18),
            ("transfer", 10),
            ("six", 6),
            ("unflagged", 29),
            ("restricted", 25),
        ):
            exclude = FLAGGED if label == "unflagged" else FLAGGED | RELATED
            subset = [
                r
                for r in group
                if label in ("all", r["panel"])
                or (label in ("unflagged", "restricted") and r["case"][5:9] not in exclude)
            ]
            if len(subset) != size:
                raise ValueError("subgroup size")
            changes = [[], []]
            for r in subset:
                if hit(r) != hit(ctrl[r["source_sha"]]):
                    changes[int(hit(r))].append(r["case"][5:9])
            yield dict(
                arm=arm,
                panel=label,
                masks=len(subset),
                **{
                    k: sum(int(r[k]) for r in subset)
                    for k in ("starts", "admitted", "any_near", "any_quality", "any_full")
                    if k in subset[0]
                },
                switches=sum(r["index"] != ctrl[r["source_sha"]]["index"] for r in subset),
                published=sum(bool(r["pdb_sha"]) for r in subset),
                broad=sum(map(broad, subset)),
                quality=sum(map(quality, subset)),
                hits=sum(map(hit, subset)),
                exact=sum(quality(r) and float(r["exact_rmsd"]) <= 1 for r in subset),
                gained=";".join(changes[1]),
                lost=";".join(changes[0]),
                **pairs(subset, ctrl),
                **{f"legacy_{k}": v for k, v in pairs(subset, legacy).items()},
            )


if __name__ == "__main__":
    root = Path(sys.argv[1])
    verify(root, "selection.json", sys.argv[2])
    arms = (*ARMS, "prior")
    attempts, winners = add_prior(old.read(root / "attempts.csv"), old.read(root / "winners.csv"))
    rows = list(reconcile(attempts, winners, old.read(Path(sys.argv[3])), arms))
    summary = list(summarize(rows, arms))
    if [
        summary[0][k] for k in ("admitted", "any_near", "any_full", "broad", "quality", "hits")
    ] != [145, 15, 13, 34, 31, 10]:
        raise ValueError("control totals")
    old.write(root / "paired.csv", rows)
    old.write(root / "summary.csv", summary)
    old.write(root / "prior-attempts.csv", [r for r in attempts if r["arm"] == "prior"])
