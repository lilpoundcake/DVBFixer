"""Reconcile selections and the attainable downstream hits of the fixed shortlists."""

import sys
from pathlib import Path

from scripts.ccd_pairs import broad, hit, quality
from scripts.contact_rank import BASE, PIN, old


def ceiling(rows, choices):
    old.checked(BASE / "freeze.json", PIN)
    trace = old.verify(BASE)
    cases = {
        r["source_sha"]: r
        for r in old.read(Path("docs/research/ccd-rank-2026-12-22.csv"))
        if r["method"] == "final"
    }
    if len(rows) != 170 or len(cases) != 34 or set(cases) != set(trace):
        raise ValueError("coverage")
    for d, t in trace.items():
        ids = t["lists"]["final"]
        allowed = {i for i in ids if not t["attempts"][i]["issues"]}
        group = [r for r in rows if r["source_sha"] == d]
        valid = {r["index"]: r for r in group if r["index"]}
        if (
            len(group) != 5
            or len(valid) != sum(bool(r["index"]) for r in group)
            or valid.keys() != allowed
        ):
            raise ValueError("missing or repeated proposal")
        for i, r in valid.items():
            if t["attempts"][i]["output_sha"] != r["staged_sha"]:
                raise ValueError("wrong pose")
        selections = {}
        for r in choices:
            if r["source_sha"] != d:
                continue
            rec = valid[r["index"]]
            if r["staged_sha"] != rec["staged_sha"] or r["arm"] in selections:
                raise ValueError("invalid selection")
            selections[r["arm"]] = int(hit(rec))
        if len(selections) * len(cases) != len(choices):
            raise ValueError("unbalanced comparisons")
        near = [r for r in valid.values() if float(r["sym_rmsd"]) <= 1]
        yield dict(
            case=cases[d]["case"],
            panel=cases[d]["panel"],
            source_sha=d,
            admitted=len(valid),
            published=sum(bool(r["pdb_sha"]) for r in valid.values()),
            broad=sum(map(broad, valid.values())),
            quality=sum(map(quality, valid.values())),
            near=len(near),
            full=sum(map(hit, near)),
            exact=sum(quality(r) and float(r["exact_rmsd"]) <= 1 for r in valid.values()),
            **selections,
        )


if __name__ == "__main__":
    table, out, main, water = map(Path, sys.argv[1:])
    old.checked(main, "b6b9d693f859461590b9a348b4a1bfac46ff13858971d494360526c86f558566")
    old.checked(water, "b20b67eb68b6e230e437306d254ec948eb6b5863d951445e64629e52e4e7f586")
    choices = old.read(main)
    controls = {(r["source_sha"], r["arm"]): (r["index"], r["staged_sha"]) for r in choices}
    for r in old.read(water):
        if r["arm"].endswith("_no_hoh"):
            choices.append(r)
        else:
            arm = "initial" if r["arm"] == "final" else "refined"
            if controls[r["source_sha"], arm] != (r["index"], r["staged_sha"]):
                raise ValueError("water control drift")
    old.write(out, list(ceiling(old.read(table), choices)))
