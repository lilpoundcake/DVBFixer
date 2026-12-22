"""Descriptive ARG prefix accuracy for archived budget winners only."""

import csv
import json
import math
from pathlib import Path

from scripts.arg_budget import BUDGETS, FIT, FIT_SHA, old, read
from scripts.ccd_availability import OLD, distances

ROOT = Path("tmp/arg-chi-01")
DOC = Path("docs/research")
CHOICES = "1cdd6429df9765a835d16c7a1ee9a43495d85c75f4babb9821aec072ab02b67a"
RESULTS = "ead1135528ffdd55b1652cdef54c9541d53ab86c0d27b1faabb854a57d2ed810"
HISTORY = (
    "9cab0ab343864b2b4cb7a1f497bf0612d2f42973ece579ec69cc9ef8eb998929",
    "7bea53b187766d359fb7b401d9d502c765ebca46180e897c9dfe13c88c97941a",
)
ANCHORS = ("N", "CA", "CB")


def metrics(predicted, reference):
    if len(predicted) != 4 or len(reference) != 4:
        raise ValueError("expected four angles")
    row = {}
    first = "none"
    for k, (p, r) in enumerate(zip(predicted, reference, strict=True), 1):
        error = abs(math.remainder(float(p) - float(r), 360))
        if not math.isfinite(error):
            raise ValueError("invalid torsion")
        if first == "none" and error > 40:
            first = f"chi{k}"
        row[f"error{k}_deg"] = error
        row[f"through{k}"] = int(first == "none")
    return dict(row, first_error=first)


def winners(case, source, grid, choices):
    for choice in choices:
        index = choice["index"]
        fit = grid[int(index)]["fit"]
        pose = fit["candidate"]
        if (
            fit["index"] != index
            or fit["issues"]
            or sorted(pose) != old.light.NAMES
            or fit["output_sha"] != choice["staged_sha"]
            or old.panel.sha(old.staged_bytes(case, source, pose)) != choice["staged_sha"]
        ):
            raise ValueError("winner mismatch")
        yield choice, pose


def audit():
    for base, digest in zip(OLD, HISTORY, strict=True):
        old.checked(base / "freeze.json", digest)
    files = json.loads(old.checked(FIT / "freeze.json", FIT_SHA))["files"]
    choices = read(old.checked(DOC / "arg-budget-choices-2026-12-22.csv", CHOICES))
    results = read(old.checked(DOC / "arg-budget-results-2026-12-22.csv", RESULTS))
    if len(choices) != 136 or len(results) != 136 or len(files) != 34:
        raise ValueError("incomplete archive")
    lookup = {(r["source_sha"], r["budget"]): r for r in results}
    for case, source, site in old.masks():
        d = case["source_sha"]
        selected = [c for c in choices if c["source_sha"] == d]
        if tuple(c["budget"] for c in selected) != BUDGETS:
            raise ValueError("budget coverage")
        grid = json.loads(old.checked(FIT / f"{d}.json", files.pop(d)))
        frozen = list(winners(case, source, grid, selected))
        observed = old.panel.inventory(source)
        parent = old.panel.inventory(old.checked(case["parent"], case["parent_sha"]))
        fixed = {n: old.panel.xyz(observed[*site, n]) for n in ANCHORS}
        ref = {n: old.panel.xyz(parent[*site, n]) for n in (*ANCHORS, *old.light.NAMES)}
        if any(math.dist(fixed[n], ref[n]) != 0 for n in ANCHORS):
            raise ValueError("anchor mismatch")
        for choice, pose in frozen:
            result = lookup.pop((d, choice["budget"]))
            if result["case"] != case["label"] or not choice.items() <= result.items():
                raise ValueError("result identity")
            sym = distances(pose, ref)[1]
            delta = abs(sym - float(result["sym"]))
            if not math.isfinite(delta) or delta > 1e-6:
                raise ValueError("RMSD mismatch")
            yield dict(
                choice,
                case=case["label"],
                parent_sha=case["parent_sha"],
                sym_available=int(result["sym_available"]),
                sym_A=sym,
                delta_A=delta,
                **metrics(old.seed.angles(fixed | pose), old.seed.angles(ref)),
            )
    if files or lookup:
        raise ValueError("unused cases")


def summarize(budget, rows):
    return dict(
        budget=budget,
        masks=len(rows),
        **{f"through{k}": sum(r[f"through{k}"] for r in rows) for k in range(1, 5)},
        **{
            f"first_{a}": sum(r["first_error"] == a for r in rows)
            for a in ("chi1", "chi2", "chi3", "chi4", "none")
        },
        max_delta_A=max(r["delta_A"] for r in rows),
    )


def main():
    old.checked(
        ROOT / "protocol.md", "8d17de27821ac8ee39fd68ce7384c87397355eb3412250799ca27c2b3469aa79"
    )
    rows = list(audit())
    missing = [r for r in rows if r["budget"] == "10" and not r["sym_available"]]
    if len(missing) != 17:
        raise ValueError("unexpected subgroup")
    summary = [summarize(b, [r for r in rows if r["budget"] == b]) for b in BUDGETS]
    summary.append(summarize("10_no_close", missing))
    for name, data in (("winners", rows), ("no_close_10", missing), ("summary", summary)):
        with (ROOT / f"{name}.csv").open("x", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=data[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(data)


if __name__ == "__main__":
    main()
