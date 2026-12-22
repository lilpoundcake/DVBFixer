"""Exact winner ranges for retrospective attenuation of the ARG radial term."""

import csv
import json
import sys
from fractions import Fraction as F
from pathlib import Path
from statistics import median

from scripts import arg_medoid as archive
from scripts.ccd_pairs import FLAGGED, RELATED, broad, hit, quality

PIN = "8a60cb81efb7e2199e465e159089959dbc381fcac3eb503340121b0cd043df31"
RULE = """Archived ten, no replacements. For each of 263 passing starts solve
all pairwise winner inequalities on [0,1] for x*radial+steric+matching,
using exact CSV decimals and earliest position on ties. Check endpoints
against archived scores. Seal ranges before downstream join. Report all
breakpoints and open intervals, paired full gains/losses, broad, quality,
sym/exact, sensitivity omitting related groups. Post hoc upper bound only."""


def span(lines, i):
    a, b = lines[i]
    lo, hi = F(0), F(1)
    left = right = True
    for j, (c, d) in enumerate(lines):
        if a == c:
            if b < d or (b == d and j < i):
                return None
            continue
        x = (d - b) / (a - c)
        if a > c:
            if x > lo:
                lo, left = x, j > i
            elif x == lo:
                left &= j > i
        elif x < hi:
            hi, right = x, j > i
        elif x == hi:
            right &= j > i
    if lo < hi or (lo == hi and left and right):
        return lo, hi, int(left), int(right)
    return None


def contains(s, x):
    if s is None:
        return False
    lo, hi, l, r = s
    return (lo < x or (l and lo == x)) and (x < hi or (r and hi == x))


def ranges():
    data = Path("docs/research/arg-terms-choices-2026-12-22.csv").read_bytes()
    if archive.sha(data) != PIN:
        raise ValueError("term drift")
    groups = {}
    for r in csv.DictReader(data.decode().splitlines()):
        groups.setdefault(r["source_sha"], []).append(r)
    if len(groups) != 34 or len({r["staged_sha"] for g in groups.values() for r in g}) != 263:
        raise ValueError("coverage")
    for group in groups.values():
        group.sort(key=lambda r: int(r["position"]))
        lines = [(F(r["radial"]), F(r["steric"]) + F(r["matching"])) for r in group]
        for i, r in enumerate(group):
            s = span(lines, i)
            for x, k in enumerate(("no_radial", "control")):
                if contains(s, x) != (r is max(group, key=lambda v: float(v[k]))):
                    raise ValueError("endpoint drift")
            lo, hi, l, h = s or ("",) * 4
            yield dict(
                source_sha=r["source_sha"],
                index=r["index"],
                staged_sha=r["staged_sha"],
                lo=lo,
                hi=hi,
                left=l,
                right=h,
            )


def evaluate(rows):
    evidence = {r["staged_sha"]: r for r in archive.read("shortlist-all")}
    active = []
    points = {F(0), F(1)}
    for r in rows:
        item = evidence.pop(r["staged_sha"])
        if any(item[k] != r[k] for k in ("source_sha", "index")):
            raise ValueError("identity")
        if r["lo"] != "":
            s = F(r["lo"]), F(r["hi"]), int(r["left"]), int(r["right"])
            points.update(s[:2])
            active.append((item, s))

    def pick(x):
        selected = [r for r, s in active if contains(s, x)]
        if len(selected) != 34 or len({r["source_sha"] for r in selected}) != 34:
            raise ValueError("incomplete partition")
        return selected

    base = {r["source_sha"]: r for r in pick(1)}
    prev = None
    for end in sorted(points):
        for start in [prev, end] if prev is not None else [end]:
            selected = pick((start + end) / 2)
            pairs = [(r, base[r["source_sha"]]) for r in selected]
            mutual = [r for r, b in pairs if broad(r) and broad(b)]
            yield dict(
                start=float(start),
                end=float(end),
                point=int(start == end),
                changed=sum(r["index"] != b["index"] for r, b in pairs),
                broad=sum(map(broad, selected)),
                quality=sum(map(quality, selected)),
                full=sum(map(hit, selected)),
                omit=sum(hit(r) for r in selected if r["case"][5:9] not in FLAGGED | RELATED),
                gains=";".join(r["case"][5:9] for r, b in pairs if hit(r) and not hit(b)),
                losses=";".join(r["case"][5:9] for r, b in pairs if hit(b) and not hit(r)),
                common=len(mutual),
                sym=median(float(r["sym_rmsd"]) for r in mutual),
                exact=median(float(r["exact_rmsd"]) for r in mutual),
            )
        prev = end


if __name__ == "__main__":
    root = Path(sys.argv[1])
    plan = dict(
        rule=RULE,
        script=archive.sha(Path(__file__).read_bytes()),
        terms=PIN,
        outcomes=archive.PINS["shortlist-all"],
    )
    if len(sys.argv) == 2:
        root.mkdir()
        (root / "plan.json").write_text(json.dumps(plan, indent=2))
        archive.write(root / "choices.csv", list(ranges()))
        print(archive.seal(root))
    else:
        if (
            archive.seal(root) != sys.argv[2]
            or json.loads((root / "plan.json").read_bytes()) != plan
        ):
            raise ValueError("seal")
        with (root / "choices.csv").open() as stream:
            archive.write(root / "results.csv", list(evaluate(csv.DictReader(stream))))
