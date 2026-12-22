"""Replay a fixed 5→15 decision from the published ARG trial."""

import csv
import hashlib
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median

from scripts.ccd_pairs import DOC, FLAGGED, RELATED, broad, hit, quality

PINS = {
    "attempts": "ecc4f4ccec3ec2c0d9634116b3cf027f4ac7df1f0ba3120b0317e9524371f8ee",
    "winners": "fd0f64e65988a0c73f83419fd8686939675816e5d3e27e8fd42cb66d33593231",
    "all": "2a1bdb5dbeaeb6adc0bff15b949dde4b62b183ad03ac4747a7201bbb11765eb3",
}
RULE = """Retrospective 34 ARG masks. Expand the first five steric clear starts
to fifteen if fewer than three pass or the two largest passing refined_bonus
scores differ by strictly less than 2.0. No ties broken by reference; keep
first start in a tie. No replacement. Primary: full symmetric hits vs five,
exact random expansion distribution at equal k. Secondary: coverage, broad,
quality, exact, common error, subpanels, related exclusions, panel-stratified
random expansion. No threshold tuning or new H draws."""


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(name):
    path = DOC / f"shortlist-{name}-2026-12-22.csv"
    if digest(path) != PINS[name]:
        raise ValueError("archive drift")
    return list(csv.DictReader(path.read_text().splitlines()))


def save(path, rows):
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def decide(scores):
    if len(scores) > 5 or not all(map(math.isfinite, scores)):
        raise ValueError("invalid scores")
    ranked = sorted(scores, reverse=True)
    gap = ranked[0] - ranked[1] if len(scores) >= 2 else None
    expand = len(scores) < 3 or gap < 2
    return (15 if expand else 5), gap


def choose():
    groups = defaultdict(list)
    for r in load("attempts"):
        if r["arm"] == "five":
            groups[r["source_sha"]].append(r)
    if len(groups) != 34:
        raise ValueError("coverage")
    for d, group in groups.items():
        if [r["position"] for r in group] != list("12345"):
            raise ValueError("order")
        scores = [float(r["score"]) for r in group if not r["issues"]]
        n, gap = decide(scores)
        yield dict(source_sha=d, valid=len(scores), gap=gap, starts=n)


def distribution(deltas, k):
    """Count all size-k subsets by total change in full hits."""
    if not 0 <= k <= len(deltas):
        raise ValueError("invalid budget")
    ways = [Counter() for _ in range(k + 1)]
    ways[0][0] = 1
    for delta in deltas:
        for size in range(k, 0, -1):
            for value, count in ways[size - 1].items():
                ways[size][value + delta] += count
    if sum(ways[k].values()) != math.comb(len(deltas), k):
        raise ValueError("count mismatch")
    return ways[k]


def evaluate(decisions):
    winners = {(r["source_sha"], r["arm"]): r for r in load("winners")}
    outcomes = {r["staged_sha"]: r for r in load("all")}
    attempts = defaultdict(list)
    for r in load("attempts"):
        if not r["issues"]:
            attempts[r["source_sha"], r["arm"]].append(r)
    for item in decisions:
        d = item["source_sha"]
        if [(a["index"], a["score"], a["staged_sha"]) for a in attempts[d, "five"]] != [
            (a["index"], a["score"], a["staged_sha"])
            for a in attempts[d, "fifteen"]
            if int(a["position"]) <= 5
        ]:
            raise ValueError("prefix mismatch")
        rows = {}
        for arm in ("five", "fifteen"):
            best = max(attempts[d, arm], key=lambda r: float(r["score"]))
            r = outcomes[best["staged_sha"]]
            if any(
                row[key] != best[key]
                for row in (r, winners[d, arm])
                for key in ("source_sha", "index", "staged_sha")
            ):
                raise ValueError("winner mismatch")
            rows[arm] = r
        arm = "five" if item["starts"] == 5 else "fifteen"
        r = rows[arm]
        pool = [outcomes[x["staged_sha"]] for x in attempts[d, arm]]
        yield dict(
            **item,
            case=r["case"],
            panel=r["panel"],
            index=r["index"],
            staged_sha=r["staged_sha"],
            changed=int(r["index"] != rows["five"]["index"]),
            broad=int(broad(r)),
            quality=int(quality(r)),
            exact=int(quality(r) and float(r["exact_rmsd"]) <= 1),
            full=int(hit(r)),
            available=int(any(map(hit, pool))),
            near=int(any(float(x["sym_rmsd"]) <= 1 for x in pool)),
            five=int(hit(rows["five"])),
            fifteen=int(hit(rows["fifteen"])),
            sym=float(r["sym_rmsd"]),
            base_sym=float(rows["five"]["sym_rmsd"]),
        )


def stratified(rows):
    counts = Counter({0: 1})
    for label in ("development", "transfer", "six"):
        group = [r for r in rows if r["panel"] == label]
        part = distribution(
            [r["fifteen"] - r["five"] for r in group], sum(r["starts"] == 15 for r in group)
        )
        combined = Counter()
        for i, n in counts.items():
            for j, m in part.items():
                combined[i + j] += n * m
        counts = combined
    return counts


def summarize(rows):
    for label in ("all", "development", "transfer", "six", "unflagged", "restricted"):
        excluded = FLAGGED if label == "unflagged" else FLAGGED | RELATED
        subset = [
            r
            for r in rows
            if label in ("all", r["panel"])
            or (label in ("unflagged", "restricted") and r["case"][5:9] not in excluded)
        ]
        if not all(r["broad"] for r in subset):
            raise ValueError("expected mutual broad passes")
        k = sum(r["starts"] == 15 for r in subset)
        diff = sum(r["full"] - r["five"] for r in subset)
        null = distribution([r["fifteen"] - r["five"] for r in subset], k)
        strata = stratified(subset)
        yield dict(
            panel=label,
            n=len(subset),
            expanded=k,
            **{
                key: sum(r[key] for r in subset)
                for key in (
                    "starts",
                    "changed",
                    "near",
                    "available",
                    "broad",
                    "quality",
                    "five",
                    "full",
                    "fifteen",
                    "exact",
                )
            },
            median=median(r["sym"] for r in subset),
            closer=sum(r["sym"] < r["base_sym"] for r in subset),
            farther=sum(r["sym"] > r["base_sym"] for r in subset),
            random_gain=sum(x * y for x, y in null.items()) / sum(null.values()),
            random_ge=sum(v for x, v in null.items() if x >= diff) / sum(null.values()),
            stratified_ge=sum(v for x, v in strata.items() if x >= diff) / sum(strata.values()),
            counts=json.dumps(dict(sorted(null.items()))),
        )


def freeze(root):
    root.mkdir()
    (root / "plan.json").write_text(
        json.dumps(dict(rule=RULE, code=digest(Path(__file__)), pins=PINS))
    )
    save(root / "choices.csv", list(choose()))
    (root / "freeze.json").write_text(
        json.dumps({f: digest(root / f) for f in ("plan.json", "choices.csv")})
    )
    print(digest(root / "freeze.json"))


def report(root, pin):
    if digest(root / "freeze.json") != pin or any(
        digest(root / f) != h for f, h in json.loads((root / "freeze.json").read_text()).items()
    ):
        raise ValueError("freeze drift")
    if digest(Path(__file__)) != json.loads((root / "plan.json").read_text())["code"]:
        raise ValueError("code drift")
    choices = list(choose())
    with (root / "choices.csv").open() as stream:
        if list(csv.DictReader(stream)) != [
            {k: "" if v is None else str(v) for k, v in r.items()} for r in choices
        ]:
            raise ValueError("decision drift")
    rows = list(evaluate(choices))
    summary = list(summarize(rows))
    save(root / "results.csv", rows)
    save(root / "summary.csv", summary)
    print(summary[0])


if __name__ == "__main__":
    {"freeze": freeze, "report": report}[sys.argv[1]](Path(sys.argv[2]), *sys.argv[3:])
