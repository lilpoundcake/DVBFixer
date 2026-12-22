"""Paired retrospective summaries of the frozen CCD81 selection experiment."""

import sys
from pathlib import Path
from statistics import median

from scripts.ccd_rank import ARMS, read, write

DOC = Path("docs/research")
FLAGGED = {"1A19", "1REX", "1HHL", "1HEL", "1OPA"}
RELATED = {"1LVE", "1VFA", "1BVL", "1IGM"}


def broad(r):
    return bool(r["pdb_sha"]) and not r["after_failed"]


def quality(r):
    return broad(r) and r["after_site"] == "1" and r["after_wide"] == "0"


def hit(r):
    return quality(r) and float(r["sym_rmsd"]) <= 1


def pairs(rows, control):
    common = [
        (r, control[r["source_sha"]]) for r in rows if broad(r) and broad(control[r["source_sha"]])
    ]
    scores = [[float(x[k]["sym_rmsd"]) for x in common] for k in (0, 1)]
    return dict(
        n=len(common),
        candidate=median(scores[0]) if common else "",
        control=median(scores[1]) if common else "",
        closer=sum(a < b for a, b in zip(*scores, strict=True)),
        farther=sum(a > b for a, b in zip(*scores, strict=True)),
    )


def summarize(rows):
    legacy = {
        r["source_sha"]: r
        for table in (
            "conjugated-development-2026-12-21",
            "local-transfer-2026-12-22",
            "exposure-new-2026-12-22",
        )
        for r in read(DOC / f"{table}.csv")
        if r["method"] == "legacy"
    }
    base = {r["source_sha"]: r for r in rows if r["method"] == "steric"}
    if len(base) != 34 or base.keys() != legacy.keys() or len(rows) != 34 * len(ARMS):
        raise ValueError("coverage")
    for arm in ARMS:
        group = [r for r in rows if r["method"] == arm]
        if {r["source_sha"] for r in group} != base.keys() or any(
            legacy[r["source_sha"]]["case"] != r["case"] for r in group
        ):
            raise ValueError("case drift")
        for panel, n in (
            ("all", 34),
            ("development", 18),
            ("transfer", 10),
            ("six", 6),
            ("no_transfer_flags", 29),
            ("omit_both_groups", 25),
        ):
            exclude = FLAGGED if panel == "no_transfer_flags" else FLAGGED | RELATED
            subset = [
                r
                for r in group
                if panel in ("all", r["panel"]) or (n in (25, 29) and r["case"][5:9] not in exclude)
            ]
            if len(subset) != n:
                raise ValueError("panel size")
            changes = [[], []]
            for r in subset:
                if hit(r) != hit(base[r["source_sha"]]):
                    changes[int(hit(r))].append(r["case"][5:9])
            yield dict(
                method=arm,
                panel=panel,
                n=n,
                published=sum(bool(r["pdb_sha"]) for r in subset),
                broad=sum(map(broad, subset)),
                quality=sum(map(quality, subset)),
                hits=sum(map(hit, subset)),
                exact=sum(quality(r) and float(r["exact_rmsd"]) <= 1 for r in subset),
                lost=";".join(changes[0]),
                gained=";".join(changes[1]),
                **{
                    f"{name}_{key}": v
                    for name, ctrl in (("steric", base), ("legacy", legacy))
                    for key, v in pairs(subset, ctrl).items()
                },
            )


if __name__ == "__main__":
    write(Path(sys.argv[2]), list(summarize(read(Path(sys.argv[1])))))
