"""Frozen retrospective acceptor-side directionality experiment."""

import csv
import json
import math
import sys
from pathlib import Path
from statistics import median

import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist

from scripts import arg_medoid as trial
from scripts import contact_rank as rank
from scripts.ccd_pairs import FLAGGED, RELATED, broad, hit, quality
from scripts.contact_fast import weights
from scripts.shortlist_trial import FIT, FIT_SHA, old

ARMS = ("refined_bonus", "hard90", "weighted120")
RULE = """Retrospective 34 masks, first ten fifteen-arm starts in order, no
replacement or tuning. Passing fits only, stable maximum refined radial - 4*after
+ 2*optimal one-to-one H/O assignment. Original contact_rank analytical H,
canonical O and compatible edges. Control refined_bonus; primary hard90 retains
H-O-C >=90 degrees (dot <=0); secondary independently weights original edges
max(0,cos(angle-120 degrees)). C for O, CG for OD, CD for OE in same residue
and exact site, carbon element, full occupancy, blank altloc. Missing, mismatched
or undefined carbon vector: record edge and retain unit weight in both arms.
Verify all scores, stages and control selections. Freeze before triple-key
downstream join. Paired full (quality and sym <=1 A) and quality transitions,
broad, exact/sym RMSD and hits, 18/10/6 panels and excluding flagged+related."""


def targets(env, site):
    for k, atom in env.items():
        if not rank.acceptors({k: atom}, site):
            continue
        o, _, res = atom
        name = "C" if k[-1] == "O" else "CG" if k[-1].startswith("OD") else "CD"
        carbon = env.get((*k[:3], name))
        vector = None
        if carbon and carbon[1:] == (0, res):
            v = np.subtract(carbon[0], o)
            if np.isfinite(v).all() and np.linalg.norm(v) > 0:
                vector = v
        yield k, o, vector


def direction(oh, oc):
    if oc is None:
        return 1, 1.0
    dot = float(np.dot(oh, oc))
    cosine = dot / (np.linalg.norm(oh) * np.linalg.norm(oc))
    angle = math.acos(np.clip(cosine, -1, 1))
    return int(dot <= 0), max(0.0, math.cos(angle - math.radians(120)))


def optimum(matrix):
    i, j = linear_sum_assignment(matrix, maximize=True)
    return math.fsum(matrix[i, j])


def assignments(frame, acceptors):
    h = rank.place(frame, "ARG")
    donors = [(n, a) for n in ("NE", "NH1", "NH2") for a in rank.PARENTS[n]]
    n = np.asarray([frame[parent] for parent, _ in donors])
    p = np.asarray([h[a] for _, a in donors])
    o = np.asarray([a[1] for a in acceptors]).reshape(-1, 3)
    ho = cdist(p, o)
    nh = np.linalg.norm(n - p, axis=1)[:, None]
    cosine = np.einsum("ik,ijk->ij", n - p, o - p[:, None, :]) / (nh * np.maximum(ho, 1e-12))
    edges = rank.compatible(cdist(n, o), ho, cosine)
    hard = np.zeros_like(edges)
    soft = np.zeros(edges.shape)
    missing = []
    for i, j in zip(*np.where(edges), strict=True):
        key, oxygen, oc = acceptors[j]
        hard[i, j], soft[i, j] = direction(p[i] - oxygen, oc)
        if oc is None:
            missing.append(":".join(map(str, (donors[i][1], *key))))
    return dict(
        count=rank.matching(edges),
        hard=rank.matching(hard),
        weighted=optimum(soft),
        edges=int(edges.sum()),
        removed=int(edges.sum() - hard.sum()),
        fallback=len(missing),
        missing=";".join(missing),
    )


def score_mask(case, data, site, fits, prefix):
    d = trial.sha(data)
    if d != case["source_sha"] or [int(r["position"]) for r in prefix] != list(range(1, 11)):
        raise ValueError("mask or order")
    env = old.atoms(data)
    fixed = {name: env[*site, name][0] for name in ("CA", "CB")}
    acceptors = list(targets(env, site))
    for start in (0, 5):
        block = prefix[start : start + 5]
        selected = {}
        for ref in block:
            i = ref["index"]
            fit = fits[int(i)]["fit"]
            if (fit["index"], fit["output_sha"], ";".join(fit["issues"])) != (
                i,
                ref["staged_sha"],
                ref["issues"],
            ) or bool(ref["issues"]) == bool(ref["score"]):
                raise ValueError("attempt drift")
            selected[i] = dict(fit, radial=0)
        valid = [r for r in block if not r["issues"]]
        if not valid:
            continue
        t = dict(lists={"final": list(selected)}, attempts=selected)
        for ref, r in zip(valid, rank.evaluate(t, data, site, weights()), strict=True):
            pose = selected[r["index"]]["candidate"]
            a = assignments(fixed | pose, acceptors)
            if (
                r["index"] != ref["index"]
                or str(r[ARMS[0]]) != ref["score"]
                or a["count"] != r["count"]
                or trial.sha(old.staged_bytes(case, data, pose)) != ref["staged_sha"]
            ):
                raise ValueError("score or SHA drift")
            base = r["r1"] - 4 * r["after"]
            yield dict(
                source_sha=d,
                index=r["index"],
                staged_sha=r["staged_sha"],
                position=ref["position"],
                radial=r["r1"],
                after=r["after"],
                **a,
                refined_bonus=r[ARMS[0]],
                hard90=base + 2 * a["hard"],
                weighted120=base + 2 * a["weighted"],
            )


def freeze(root):
    root.mkdir()
    plan = dict(
        rule=RULE,
        code=trial.sha(Path(__file__).read_bytes()),
        fit=FIT_SHA,
        training=old.TRAIN_SHA,
        pins=trial.PINS,
    )
    (root / "plan.json").write_text(json.dumps(plan, indent=2))
    archive = json.loads(old.checked(FIT / "freeze.json", FIT_SHA))["files"]
    attempts = trial.read("shortlist-attempts")
    refs = {
        r["source_sha"]: r
        for r in trial.read("ten-runs")
        if r["arm"] == "combined" and r["rep"] == "1" and r["position"] != "0"
    }
    rows = []
    for case, data, site in old.masks():
        d = case["source_sha"]
        fits = json.loads(old.checked(FIT / f"{d}.json", archive[d]))
        prefix = [
            r
            for r in attempts
            if r["source_sha"] == d and r["arm"] == "fifteen" and int(r["position"]) <= 10
        ]
        group = list(score_mask(case, data, site, fits, prefix))
        ref = refs.pop(d)
        for arm in ARMS:
            best = max(group, key=lambda r: r[arm])
            if arm == ARMS[0] and (
                len(group) != int(ref["passed"])
                or any(best[k] != ref[k] for k in ("index", "staged_sha"))
            ):
                raise ValueError("winner drift")
            for r in group:
                r[f"pick_{arm}"] = int(r is best)
        rows.extend(group)
    if refs or len(rows) != 263 or len({r["staged_sha"] for r in rows}) != 263:
        raise ValueError("coverage")
    trial.write(root / "choices.csv", rows)
    print(trial.seal(root))


def identity(r):
    return r["source_sha"], r["index"], r["staged_sha"]


def evaluate(rows):
    archive = trial.read("shortlist-all")
    evidence = {identity(r): r for r in archive}
    if len(archive) != 366 or len(evidence) != 366 or len(rows) != 263:
        raise ValueError("coverage")
    groups = {}
    for r in rows:
        item = evidence.pop(identity(r))
        groups.setdefault(r["source_sha"], []).append((r, item))
    if len(groups) != 34:
        raise ValueError("masks")
    for group in groups.values():
        for arm in ARMS:
            best, item = max(group, key=lambda pair: float(pair[0][arm]))
            if [r for r, _ in group if r[f"pick_{arm}"] == "1"] != [best]:
                raise ValueError("winner drift")
            out = {
                k: item[k]
                for k in (
                    "source_sha",
                    "case",
                    "panel",
                    "index",
                    "staged_sha",
                    "pdb_sha",
                    "dat_sha",
                    "after_sha",
                    "exact_rmsd",
                    "sym_rmsd",
                )
            }
            out.update(
                arm=arm,
                broad=int(broad(item)),
                quality=int(quality(item)),
                full=int(hit(item)),
                exact_hit=int(quality(item) and float(item["exact_rmsd"]) <= 1),
            )
            if arm == ARMS[0]:
                base = out
            out["changed"] = int(identity(out) != identity(base))
            for key in ("full", "quality"):
                out[f"{key}_delta"] = out[key] - base[key]
            yield out


def summarize(results):
    for label, size in (
        ("all", 34),
        ("development", 18),
        ("transfer", 10),
        ("six", 6),
        ("omit", 25),
    ):
        for arm in ARMS:
            rows = [
                r
                for r in results
                if r["arm"] == arm
                and (
                    label in ("all", r["panel"])
                    or (label == "omit" and r["case"][5:9] not in FLAGGED | RELATED)
                )
            ]
            if len(rows) != size:
                raise ValueError("panel")
            out = dict(panel=label, arm=arm, n=size)
            for k in ("changed", "broad", "quality", "full", "exact_hit"):
                out[k] = sum(r[k] for r in rows)
            for key in ("full", "quality"):
                for change, sign in (("gain", 1), ("loss", -1)):
                    out[f"{key}_{change}"] = ";".join(
                        r["case"][5:9] for r in rows if r[f"{key}_delta"] == sign
                    )
            for key in ("exact", "sym"):
                values = [float(r[f"{key}_rmsd"]) for r in rows if r["broad"]]
                out[f"{key}_median"] = median(values) if values else ""
                out[f"{key}_close"] = sum(x <= 1 for x in values)
            yield out


def report(root, pin):
    if trial.seal(root) != pin:
        raise ValueError("seal")
    plan = json.loads((root / "plan.json").read_bytes())
    if plan["code"] != trial.sha(Path(__file__).read_bytes()) or plan["pins"] != trial.PINS:
        raise ValueError("protocol drift")
    with (root / "choices.csv").open() as stream:
        results = list(evaluate(list(csv.DictReader(stream))))
    summary = list(summarize(results))
    trial.write(root / "results.csv", results)
    trial.write(root / "summary.csv", summary)


if __name__ == "__main__":
    root = Path(sys.argv[1])
    if len(sys.argv) == 2:
        freeze(root)
    else:
        report(root, sys.argv[2])
