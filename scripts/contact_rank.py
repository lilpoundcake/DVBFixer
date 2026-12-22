"""Blinded rescoring of the archived final shortlists; no coordinates generated here."""

import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist

from scripts import ccd_rank as old
from scripts.ccd_pairs import FLAGGED, RELATED, broad, hit, pairs, quality
from scripts.pilot_arg_h import PARENTS, place

BASE = Path("tmp/ccd-rank-01")
PIN = "c7dadbcf0146145d4e2e08d14a1a01cfd08a73949a5651e7d22981f596d00d9d"
ARMS = ("initial", "initial_bonus", "refined", "refined_bonus")
RULE = """Archived final shortlist, no replacement. Highest radial - 4*after
with stable ties. Initial vs re-evaluated at rounded refined heavy points;
independently add zero or twice maximum H/O matching size. Analytical
unrounded H; canonical other-residue protein O, ASP/GLU and ASN/GLN carbonyl
O only. No OXT, water, heterogens, partial occupancy or symmetry mates in
bonus. Assume standard carboxylates. Closed bounds N-O 2.6..3.5, H-O 1.6..2.5
angstrom and N-H-O >=135 degrees. Primary refined_bonus vs initial full
analytical hits, report all 34 and 18/10/6, sensitivity excluding flagged
and related. No changes after readback. Descriptive only."""
AA = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split())
SIDE = {"ASP": {"OD1", "OD2"}, "GLU": {"OE1", "OE2"}, "ASN": {"OD1"}, "GLN": {"OE1"}}


def acceptors(env, site):
    return [
        p
        for k, (p, t, res) in env.items()
        if k[:3] != site
        and t in (2, 3, 4)
        and res.decode() in AA
        and (k[-1] == "O" or k[-1] in SIDE.get(res.decode(), ()))
    ]


def matching(edges):
    rows, cols = linear_sum_assignment(edges.astype(int), maximize=True)
    return int(edges[rows, cols].sum())


def compatible(no, ho, cosine):
    return (
        (no >= 2.6)
        & (no <= 3.5)
        & (ho >= 1.6)
        & (ho <= 2.5)
        & (cosine <= math.cos(math.radians(135)))
    )


def contacts(frame, oxygen):
    h = place(frame, "ARG")
    donors = [(frame[n], h[name]) for n in ("NE", "NH1", "NH2") for name in PARENTS[n]]
    n, p = map(np.asarray, zip(*donors, strict=True))
    o = np.asarray(oxygen).reshape(-1, 3)
    no, ho = cdist(n, o), cdist(p, o)
    nh = np.linalg.norm(n - p, axis=1)[:, None]
    cosine = np.einsum("ik,ijk->ij", n - p, o - p[:, None, :]) / (nh * np.maximum(ho, 1e-12))
    return matching(compatible(no, ho, cosine))


def evaluate(t, source, site, weights):
    ids = t["lists"]["final"]
    if len(set(ids)) != 5 or len(ids) != 5:
        raise ValueError("shortlist")
    env = old.atoms(source)
    oxygen = acceptors(env, site)
    fixed = {n: env[*site, n][0] for n in ("CA", "CB")}
    valid = [t["attempts"][i] for i in ids if not t["attempts"][i]["issues"]]
    points = np.array([[a["candidate"][n] for n in old.light.NAMES] for a in valid])
    refined = (old.features(points, env, site) * weights).sum(axis=(1, 2, 3))
    rows = []
    for a, r in zip(valid, refined, strict=True):
        count = contacts(fixed | a["candidate"], oxygen)
        row = dict(
            index=a["index"],
            staged_sha=a["output_sha"],
            count=count,
            r0=a["radial"],
            r1=float(r),
            after=a["after"],
        )
        for arm in ARMS:
            row[arm] = (
                (row["r1"] if arm.startswith("refined") else row["r0"])
                - 4 * row["after"]
                + (2 * count if arm.endswith("bonus") else 0)
            )
        rows.append(row)
    return rows


def freeze(root):
    root.mkdir()
    old.checked(BASE / "freeze.json", PIN)
    trace = old.verify(BASE)
    weights = np.array(json.loads(old.checked(old.TRAIN, old.TRAIN_SHA))["weights"])
    old.save(
        root / "plan.json",
        dict(
            rule=RULE,
            base=PIN,
            training=old.TRAIN_SHA,
            code=old.panel.sha(Path(__file__).read_bytes()),
        ),
    )
    scores = []
    for case, source, site in old.masks():
        d = case["source_sha"]
        rows = evaluate(trace[d], source, site, weights)
        for row in rows:
            scores.append(dict(source_sha=d, **row))
    if len(scores) != 145 or len({r["source_sha"] for r in scores}) != 34:
        raise ValueError("coverage")
    old.write(root / "scores.csv", scores)
    old.save(
        root / "freeze.json",
        {f: old.panel.sha((root / f).read_bytes()) for f in ("plan.json", "scores.csv")},
    )
    print(old.panel.sha((root / "freeze.json").read_bytes()))


def winners(scores, arm):
    result = {}
    for d in dict.fromkeys(r["source_sha"] for r in scores):
        ranked = sorted((r for r in scores if r["source_sha"] == d), key=lambda r: -float(r[arm]))
        gap = float(ranked[0][arm]) - float(ranked[1][arm]) if len(ranked) > 1 else ""
        result[d] = (ranked[0], gap)
    return result


def report(root, pin, table):
    manifest = json.loads(old.checked(root / "freeze.json", pin))
    for f, d in manifest.items():
        old.checked(root / f, d)
    old.checked(__file__, json.loads((root / "plan.json").read_bytes())["code"])
    scores = old.read(root / "scores.csv")
    selections = {arm: winners(scores, arm) for arm in ARMS}
    data = old.read(table)
    lookup = {(r["source_sha"], r["index"]): r for r in data if r["index"]}
    if len(data) != 170 or len(lookup) != 145 or len(scores) != 145:
        raise ValueError("downstream coverage")
    for r in scores:
        if lookup[r["source_sha"], r["index"]]["staged_sha"] != r["staged_sha"]:
            raise ValueError("changed stage")
    base = {
        r["source_sha"]: r
        for r in old.read(Path("docs/research/ccd-rank-2026-12-22.csv"))
        if r["method"] == "final"
    }
    output, summary = [], []
    for arm, chosen in selections.items():
        records = []
        for d, (choice, gap) in chosen.items():
            r = lookup[d, choice["index"]]
            if arm == "initial" and any(
                r[k] != base[d][k]
                for k in (
                    "index",
                    "pdb_sha",
                    "dat_sha",
                    "after_sha",
                    "sym_rmsd",
                    "after_failed",
                    "after_site",
                    "after_wide",
                )
            ):
                raise ValueError("control drift")
            records.append(
                dict(r, arm=arm, margin=gap, contacts=choice["count"], score=choice[arm])
            )
        output.extend(records)
        for label in ("all", "development", "transfer", "six", "unflagged", "restricted"):
            group = [
                r
                for r in records
                if label in ("all", base[r["source_sha"]]["panel"])
                or (
                    label in ("unflagged", "restricted")
                    and r["case"][5:9]
                    not in (FLAGGED if label == "unflagged" else FLAGGED | RELATED)
                )
            ]
            gains, losses = [], []
            for r in group:
                if hit(r) != hit(base[r["source_sha"]]):
                    (gains if hit(r) else losses).append(r["case"][5:9])
            summary.append(
                dict(
                    arm=arm,
                    panel=label,
                    masks=len(group),
                    switches=sum(r["index"] != base[r["source_sha"]]["index"] for r in group),
                    published=sum(bool(r["pdb_sha"]) for r in group),
                    broad=sum(map(broad, group)),
                    quality=sum(map(quality, group)),
                    hits=sum(map(hit, group)),
                    exact=sum(quality(r) and float(r["exact_rmsd"]) <= 1 for r in group),
                    gained=";".join(gains),
                    lost=";".join(losses),
                    **pairs(group, base),
                )
            )
    if tuple(summary[0][k] for k in ("broad", "quality", "hits")) != (34, 31, 7):
        raise ValueError("control totals")
    old.write(root / "choices.csv", output)
    old.write(root / "summary.csv", summary)


if __name__ == "__main__":
    if sys.argv[1] == "freeze":
        freeze(Path(sys.argv[2]))
    elif sys.argv[1] == "report":
        report(Path(sys.argv[2]), sys.argv[3], Path(sys.argv[4]))
    else:
        raise SystemExit("freeze ROOT | report ROOT PIN TABLE")
