"""Replay fixed ARG budgets using only the archived December 22 CSVs."""

import csv
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

DOC = Path("docs/research")
OUT = Path("tmp/arg-loss-01")
PANELS = {"development": 18, "transfer": 10, "six": 6}
BUDGETS = (5, 10, 15)
OUTCOMES = ("no_close", "close_no_full", "outranked", "success")


def load(name):
    with (DOC / f"{name}-2026-12-22.csv").open(newline="") as stream:
        return list(csv.DictReader(stream))


def unique(rows, key):
    result = {}
    for row in rows:
        k = key(row)
        if k in result:
            raise ValueError(f"duplicate {k}")
        result[k] = row
    return result


def rank(attempts, n):
    valid = [a for a in attempts[:n] if not a["issues"]]
    if not valid or any(not math.isfinite(float(a["score"])) for a in valid):
        raise ValueError("missing winner or invalid score")
    return sorted(valid, key=lambda a: -float(a["score"]))


def verify(winner, control):
    if any(winner[k] != control[k] for k in ("source_sha", "index", "staged_sha")):
        raise ValueError("winner mismatch")


def frozen():
    groups = defaultdict(list)
    for a in load("shortlist-attempts"):
        if a["arm"] == "fifteen":
            groups[a["source_sha"]].append(a)
    arms = {"five": 5, "fifteen": 15}
    controls = unique(
        (r for r in load("shortlist-winners") if r["arm"] in arms),
        lambda r: (r["source_sha"], arms[r["arm"]]),
    )
    controls.update(
        unique(
            (r for r in load("adaptive-fixed") if r["starts"] == "10"),
            lambda r: (r["source_sha"], 10),
        )
    )
    if len(groups) != 34 or len(controls) != 102:
        raise ValueError("control coverage")
    ranked = {}
    for source, attempts in groups.items():
        if [int(a["position"]) for a in attempts] != list(range(1, 16)):
            raise ValueError("attempt order")
        unique(attempts, lambda a: a["index"])
        for n in BUDGETS:
            order = rank(attempts, n)
            verify(order[0], controls[source, n])
            ranked[source, n] = order
    return groups, ranked, controls


def findings(r):
    # Mirror ccd_pairs.quality without importing the structure-generation stack.
    reasons = []
    if not r["pdb_sha"]:
        reasons.append("missing_pdb")
    if r["after_failed"]:
        reasons.append(r["after_failed"])
    if r["after_site"] != "1":
        reasons.append("site")
    if r["after_wide"] != "0":
        reasons.append("probe:" + r["after_wide"])
    return "+".join(reasons)


def classify(order):
    close = [r for r in order if float(r["sym_rmsd"]) <= 1]
    full = [r for r in close if not findings(r)]
    best = full[0] if full else None
    winner = order[0]
    if not close:
        outcome = "no_close"
    elif not full:
        outcome = "close_no_full"
    elif best is not winner:
        outcome = "outranked"
    else:
        outcome = "success"
    return dict(
        outcome=outcome,
        passed=len(order),
        close=len(close),
        full=len(full),
        nearest_sym=min(float(r["sym_rmsd"]) for r in order),
        winner=winner["index"],
        winner_start=winner["position"],
        winner_score=winner["score"],
        winner_sym=winner["sym_rmsd"],
        winner_findings=findings(winner),
        best_full=best["index"] if best else "",
        best_full_start=best["position"] if best else "",
        best_full_rank=order.index(best) + 1 if best else "",
        best_full_sym=best["sym_rmsd"] if best else "",
        score_gap=float(winner["score"]) - float(best["score"]) if best else "",
        close_failures=";".join(f"{r['index']}:{findings(r)}" for r in close if findings(r)),
    )


def audit():
    groups, ranked, controls = frozen()
    reads = unique(load("shortlist-all"), lambda r: r["staged_sha"])
    valid = {}
    for source in groups:
        for a in ranked[source, 15]:
            digest = a["staged_sha"]
            if digest in valid:
                raise ValueError("duplicate stage")
            r = reads[digest]
            verify(a, r)
            sym = float(r["sym_rmsd"])
            if r["method"] != "position" + a["position"] or not 0 <= sym < math.inf:
                raise ValueError("invalid readback")
            valid[digest] = {**r, **a}
    if len(valid) != 366 or valid.keys() != reads.keys():
        raise ValueError("readback coverage")
    adaptive = unique(load("adaptive-results"), lambda r: r["source_sha"])
    if adaptive.keys() != groups.keys() or Counter(r["panel"] for r in adaptive.values()) != PANELS:
        raise ValueError("panel coverage")
    unique(adaptive.values(), lambda r: r["case"])
    rows = []
    for source, ref in adaptive.items():
        verify(ranked[source, int(ref["starts"])][0], ref)
        for n in BUDGETS:
            order = [valid[a["staged_sha"]] for a in ranked[source, n]]
            if any(r[k] != ref[k] for r in order for k in ("case", "panel")):
                raise ValueError("mask mismatch")
            result = classify(order)
            expected = (
                controls[source, n]["full"] if n == 10 else ref[{5: "five", 15: "fifteen"}[n]]
            )
            if int(expected) != (result["outcome"] == "success"):
                raise ValueError("full mismatch")
            issues = Counter(a["issues"] for a in groups[source][:n])
            rows.append(
                dict(
                    panel=ref["panel"],
                    case=ref["case"],
                    starts=n,
                    clash_only=issues["severe-clash"],
                    images_only=issues["images"],
                    both=issues["severe-clash;images"],
                    **result,
                )
            )
    return rows


def summary(rows):
    for n in BUDGETS:
        for panel in (*PANELS, "all"):
            group = [r for r in rows if r["starts"] == n and panel in ("all", r["panel"])]
            counts = Counter(r["outcome"] for r in group)
            yield dict(panel=panel, starts=n, masks=len(group), **{k: counts[k] for k in OUTCOMES})


def save(name, rows):
    if any("/" in str(v) or "\\" in str(v) for r in rows for v in r.values()):
        raise ValueError("path in report")
    OUT.mkdir(parents=True, exist_ok=True)
    with (OUT / name).open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        OUT = Path(sys.argv[1])
    OUT.mkdir()
    results = audit()
    save("masks.csv", results)
    save("summary.csv", list(summary(results)))
