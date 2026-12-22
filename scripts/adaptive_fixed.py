"""Post-hoc uniform ten-start control and exact equal-budget boundary."""

import sys
from pathlib import Path

from scripts.adaptive_trial import distribution, load, save
from scripts.ccd_pairs import broad, hit, quality


def fixed():
    rows = [r for r in load("attempts") if r["arm"] == "fifteen"]
    for d in sorted({r["source_sha"] for r in rows}):
        order = [r for r in rows if r["source_sha"] == d]
        if [int(r["position"]) for r in order] != list(range(1, 16)):
            raise ValueError("archive order")
        for n in (10, 11):
            valid = [r for r in order[:n] if not r["issues"]]
            best = max(valid, key=lambda r: float(r["score"]))
            yield dict(source_sha=d, starts=n, index=best["index"], staged_sha=best["staged_sha"])


def compare(picks):
    audit = {r["staged_sha"]: r for r in load("all")}
    for p in picks:
        r = audit[p["staged_sha"]]
        if any(p[k] != r[k] for k in ("source_sha", "index")):
            raise ValueError("wrong pose")
        yield dict(
            **p,
            case=r["case"],
            panel=r["panel"],
            broad=int(broad(r)),
            quality=int(quality(r)),
            full=int(hit(r)),
            sym=r["sym_rmsd"],
        )


def equal_budget(rows):
    # 34×10 + 20×1 = 360; enumerate all ways to give 20 masks one extra start.
    by_n = {n: {r["source_sha"]: r["full"] for r in rows if r["starts"] == n} for n in (10, 11)}
    if len(by_n[10]) != 34 or by_n[10].keys() != by_n[11].keys():
        raise ValueError("coverage")
    base = sum(by_n[10].values())
    return {
        base + d: v
        for d, v in distribution([by_n[11][k] - x for k, x in by_n[10].items()], 20).items()
    }


if __name__ == "__main__":
    root = Path(sys.argv[1])
    root.mkdir()
    picks = list(fixed())
    save(root / "choices.csv", picks)
    rows = list(compare(picks))
    save(root / "fixed.csv", rows)
    print(equal_budget(rows))
