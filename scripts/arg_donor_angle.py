"""Private donor-angle replay on the ten-start ARG panel."""

import csv
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist

from scripts import arg_medoid as trial
from scripts import contact_rank as rank
from scripts import ten_combined
from scripts.ccd_pairs import broad, hit, quality
from scripts.shortlist_trial import old
from scripts.ten_bench import verify

TERMS = Path("docs/research/arg-terms-choices-2026-12-22.csv")
PIN = "8a60cb81efb7e2199e465e159089959dbc381fcac3eb503340121b0cd043df31"
ARMS = ("control", "angle", "scale")
RULE = """Historical 34 only; rerun ten_combined, verify full traces. Keep the
same accepted edges and coefficient 2. Primary angle: maximize summed edge
weights (N-H-O degrees - 135)/45 clipped to [0,1]. Scale control: multiply
binary matching by sum(angle match)/sum(binary match) across passing fits
of each mask (one if no matches). Preserve score ties by attempt order.
Freeze scores and winners before analytical-H readback. Full gains/losses
over 34 primary, broad, quality, paired RMSD, exact, panels secondary.
No fit to outcomes. Diagnostic weights only, no claim of physical energy."""


def match(no, ho, cosine):
    if not np.isfinite([no, ho, cosine]).all():
        raise ValueError("nonfinite pair geometry")
    valid = rank.compatible(no, ho, cosine)
    angles = np.degrees(np.arccos(np.clip(cosine, -1, 1)))
    weights = np.where(valid, np.clip((angles - 135) / 45, 0, 1), 0)
    rows, cols = linear_sum_assignment(weights, maximize=True)
    selected = weights[rows, cols]
    return (
        int(valid.sum()),
        rank.matching(valid),
        int(np.count_nonzero(selected)),
        float(selected.sum()),
    )


def geometry(frame, oxygen):
    hs = rank.place(frame, "ARG")
    pairs = [(frame[n], hs[h]) for n in ("NE", "NH1", "NH2") for h in rank.PARENTS[n]]
    n, p = map(np.asarray, zip(*pairs, strict=True))
    o = np.asarray(oxygen).reshape(-1, 3)
    ho = cdist(p, o)
    cosine = np.einsum("ik,ijk->ij", n - p, o - p[:, None, :]) / (
        np.linalg.norm(n - p, axis=1)[:, None] * np.maximum(ho, 1e-12)
    )
    return match(cdist(n, o), ho, cosine)


def score(group):
    total = sum(r["binary"] for r in group)
    factor = math.fsum(r["weighted"] for r in group) / total if total else 1.0
    for r in group:
        r["angle"] = r["base"] + 2 * r["weighted"]
        r["scale"] = r["base"] + 2 * r["binary"] * factor
    for arm in ARMS:
        best = max(group, key=lambda r: r[arm])
        for r in group:
            r["pick_" + arm] = int(r is best)


def freeze(root):
    root.mkdir()
    plan = dict(
        rule=RULE, script=trial.sha(Path(__file__).read_bytes()), terms=PIN, pins=trial.PINS
    )
    (root / "plan.json").write_text(json.dumps(plan, indent=2))
    terms = {
        r["staged_sha"]: r for r in csv.DictReader(old.checked(TERMS, PIN).decode().splitlines())
    }
    refs = {
        r["source_sha"]: r
        for r in trial.read("ten-runs")
        if r["arm"] == "combined" and r["rep"] == "1" and r["position"] != "0"
    }
    attempts = trial.read("shortlist-attempts")
    rows = []
    for case, data, site in old.masks():
        d = trial.sha(data)
        ref = refs.pop(d)
        prefix = [
            r
            for r in attempts
            if r["source_sha"] == d and r["arm"] == "fifteen" and int(r["position"]) <= 10
        ]
        result = ten_combined.search(data, site)
        if case["source_sha"] != d or verify(result, prefix, ref) != ref["trace"]:
            raise ValueError("search drift")
        env = old.atoms(data)
        oxygen = rank.acceptors(env, site)
        fixed = {name: env[*site, name][0] for name in ("CA", "CB")}
        group = []
        for pos, f in enumerate(result[0], 1):
            if f["issues"]:
                continue
            row = terms.pop(f["output_sha"])
            edges, binary, positive, weighted = geometry(fixed | f["candidate"], oxygen)
            base = float(row["radial"]) - 4 * f["after"]
            if (d, str(pos), f["index"], 2 * binary, base + 2 * binary) != (
                row["source_sha"],
                row["position"],
                row["index"],
                int(row["matching"]),
                f["score"],
            ):
                raise ValueError("contact drift")
            group.append(
                dict(
                    source_sha=d,
                    position=pos,
                    index=f["index"],
                    staged_sha=f["output_sha"],
                    edges=edges,
                    binary=binary,
                    positive=positive,
                    weighted=weighted,
                    base=base,
                    control=f["score"],
                )
            )
        score(group)
        rows.extend(group)
    if terms or refs or len(rows) != 263:
        raise ValueError("coverage")
    trial.write(root / "choices.csv", rows)
    print(trial.seal(root))


def evaluate(rows):
    evidence = {
        (r["source_sha"], r["index"], r["staged_sha"]): r for r in trial.read("shortlist-all")
    }
    groups = {}
    for r in rows:
        item = evidence.pop((r["source_sha"], r["index"], r["staged_sha"]))
        groups.setdefault(r["source_sha"], []).append((r, item))
    if len(groups) != 34 or len(evidence) != 103:
        raise ValueError("coverage")
    for d, group in groups.items():
        for arm in ARMS:
            [(r, item)] = [(x, y) for x, y in group if x["pick_" + arm] == "1"]
            if r is not max(group, key=lambda p: float(p[0][arm]))[0]:
                raise ValueError("selection drift")
            yield dict(
                source_sha=d,
                case=item["case"],
                panel=item["panel"],
                arm=arm,
                index=r["index"],
                staged_sha=r["staged_sha"],
                broad=int(broad(item)),
                quality=int(quality(item)),
                full=int(hit(item)),
                sym=item["sym_rmsd"],
                exact=item["exact_rmsd"],
            )


if __name__ == "__main__":
    root = Path(sys.argv[1])
    if len(sys.argv) == 2:
        freeze(root)
    else:
        if trial.seal(root) != sys.argv[2] or json.loads((root / "plan.json").read_bytes())[
            "script"
        ] != trial.sha(Path(__file__).read_bytes()):
            raise ValueError("seal")
        with (root / "choices.csv").open() as stream:
            trial.write(root / "results.csv", list(evaluate(csv.DictReader(stream))))
