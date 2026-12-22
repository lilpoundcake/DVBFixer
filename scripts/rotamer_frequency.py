"""Private retrospective ARG shortlist control. Run module: lists, select PIN, report PIN."""

import itertools
import json
import math
import statistics
import sys
from collections import Counter
from pathlib import Path

import numpy as np

from scripts import ccd_availability as archive
from scripts import contact_rank as contact
from scripts.ccd_pairs import FLAGGED, RELATED
from scripts.contact_rank import old

ROOT = Path("tmp/rotamer-frequency-01")
FIT_SHA = "4dd5e861b950baf782be31ec876515c38afb02846f9a012dfcda15730744f988"
CONTROL = Path("docs/research/contact-winners-2026-12-22.csv")
CONTROL_SHA = "b6b9d693f859461590b9a348b4a1bfac46ff13858971d494360526c86f558566"
CENTERS = (-60, 60, 180)
GRID = tuple(itertools.product(CENTERS, repeat=4))
RULE = """Retrospective old 34 only. SHA-listed 161 ARG sites in 28 training
deposits, one vote each for nearest periodic chi1..4 CCD81 tuple (ties first).
Crystal-clear starts only; five highest ln(1+joint count)-4*initial steric
vs five lowest initial steric, ties lowest CCD index. Freeze before archived
fits. Reject any fit issues, no replacement. Highest contact_rank refined_bonus
only, ties shortlist order, refuse empty. Freeze winners before references.
Require all control indices and staged SHA to reproduce. Six missing heavy
atoms in source frame, primary NH-symmetric <=1 A winner hits; exact hits,
median accepted RMSD, any admissible shortlist hit, refusals, panel and
flag exclusions secondary. No prepare or downstream quality inference."""


def nearest(angles):
    if len(angles) != 4 or not all(map(math.isfinite, angles)):
        raise ValueError("invalid chi")
    return tuple(min(CENTERS, key=lambda c: abs(math.remainder(a - c, 360))) for a in angles)


def counts(training):
    deposits = [r for r in training if "sites" in r]
    if len(deposits) != 28 or len({r["sha"] for r in deposits}) != 28:
        raise ValueError("training deposits")
    votes = Counter()
    for r in deposits:
        env = old.atoms(old.checked(r["path"], r["sha"]))
        sites = list(map(tuple, r["sites"]))
        if len(set(sites)) != len(sites):
            raise ValueError("duplicate training site")
        for site in sites:
            frame = {}
            for name in ("N", *old.light.AXIS, "CZ"):
                point, _, residue = env[*site, name]
                if residue != b"ARG":
                    raise ValueError("training residue")
                frame[name] = point
            votes[nearest(old.seed.angles(frame))] += 1
    if votes.total() != 161:
        raise ValueError("training sites")
    return votes


def shortlist(rows, votes):
    def key(r):
        return 4 * r["initial"] - math.log1p(votes[tuple(r["chi"])]), int(r["index"])

    return [r["index"] for r in sorted((r for r in rows if r["clear"]), key=key)[:5]]


def digest(path):
    return old.panel.sha(Path(path).read_bytes())


def seal(name, files):
    path = ROOT / name
    old.save(path, {f: digest(ROOT / f) for f in files})
    print(digest(path))


def verify(name, pin):
    for f, sha in json.loads(old.checked(ROOT / name, pin)).items():
        old.checked(ROOT / f, sha)


def lists():
    ROOT.mkdir()
    old.save(
        ROOT / "plan.json",
        dict(
            rule=RULE,
            training=old.TRAIN_SHA,
            fits=FIT_SHA,
            control=CONTROL_SHA,
            code={m: digest(m) for m in map(str, (__file__, contact.__file__, old.__file__))},
        ),
    )
    training = json.loads(old.checked(old.TRAIN, old.TRAIN_SHA))
    votes = counts(training["training"])
    result = {}
    for case, source, site in old.masks():
        d = case["source_sha"]
        rows = old.pool(
            source, site, dict(source_sha=d, targets=case["targets"]), np.array(training["weights"])
        )
        if tuple(r["chi"] for r in rows) != GRID:
            raise ValueError("CCD order")
        result[d] = dict(steric=old.rank(rows, "final"), prior=shortlist(rows, votes))
    if len(result) != 34 or any(len(ids) != 5 for pair in result.values() for ids in pair.values()):
        raise ValueError("panel size or shortlist")
    old.save(ROOT / "lists.json", dict(counts=[votes[g] for g in GRID], masks=result))
    seal("lists-freeze.json", ["plan.json", "lists.json"])


def choose(ids, attempts, source, site, weights):
    if not any(not attempts[i]["issues"] for i in ids):
        return [], {}
    rows = contact.evaluate(dict(lists={"final": ids}, attempts=attempts), source, site, weights)
    return rows, max(rows, key=lambda r: r["refined_bonus"])


def select(pin):
    verify("lists-freeze.json", pin)
    for path, sha in json.loads((ROOT / "plan.json").read_bytes())["code"].items():
        old.checked(path, sha)
    masks = json.loads((ROOT / "lists.json").read_bytes())["masks"]
    files = json.loads(old.checked(archive.ROOT / "freeze.json", FIT_SHA))["files"]
    weights = np.array(json.loads(old.checked(old.TRAIN, old.TRAIN_SHA))["weights"])
    scores, winners = [], []
    for case, source, site in old.masks():
        d = case["source_sha"]
        fits = json.loads(old.checked(archive.ROOT / f"{d}.json", files[d]))
        attempts = {r["fit"]["index"]: r["fit"] for r in fits}
        for arm, ids in masks[d].items():
            rows, best = choose(ids, attempts, source, site, weights)
            for r in rows:
                scores.append(
                    dict(
                        source_sha=d,
                        arm=arm,
                        index=r["index"],
                        score=r["refined_bonus"],
                        staged_sha=r["staged_sha"],
                    )
                )
            winners.append(
                dict(
                    source_sha=d,
                    index=best.get("index", ""),
                    staged_sha=best.get("staged_sha", ""),
                    arm=arm,
                )
            )
    old.write(ROOT / "scores.csv", scores)
    for arm, name in (("prior", "winners.csv"), ("steric", "control.csv")):
        old.write(ROOT / name, [r for r in winners if r["arm"] == arm])
    seal("freeze.json", ["lists-freeze.json", "scores.csv", "control.csv", "winners.csv"])


def report(pin):
    verify("freeze.json", pin)
    verify("lists-freeze.json", digest(ROOT / "lists-freeze.json"))
    old.checked(CONTROL, CONTROL_SHA)
    control = old.read(ROOT / "control.csv")
    expected = [r for r in old.read(CONTROL) if r["arm"] == "refined_bonus"]

    def identity(rows):
        return {(r["source_sha"], r["index"], r["staged_sha"]) for r in rows}

    if len(identity(control)) != 34 or identity(control) != identity(expected):
        raise ValueError("control drift")
    winners = control + old.read(ROOT / "winners.csv")
    scores = old.read(ROOT / "scores.csv")
    files = json.loads(old.checked(archive.ROOT / "freeze.json", FIT_SHA))["files"]
    output = []
    panels = {
        r["source_sha"]: r["panel"]
        for r in old.read(Path("docs/research/ccd-rank-2026-12-22.csv"))
        if r["method"] == "final"
    }
    for case, _, site in old.masks():
        d = case["source_sha"]
        pdb = case["label"].split("-")[1]
        atoms = old.panel.inventory(old.checked(case["parent"], case["parent_sha"]))
        parent = {n: old.panel.xyz(atoms[*site, n]) for n in old.light.NAMES}
        fits = json.loads(old.checked(archive.ROOT / f"{d}.json", files[d]))
        for w in winners:
            if w["source_sha"] != d:
                continue
            distances = {
                r["index"]: archive.distances(fits[int(r["index"])]["fit"]["candidate"], parent)
                for r in scores
                if r["source_sha"] == d and r["arm"] == w["arm"]
            }
            exact, sym = distances[w["index"]] if w["index"] else ("", "")
            output.append(
                dict(
                    **w,
                    case=case["label"],
                    panel=panels[d],
                    flagged=pdb in FLAGGED,
                    related=pdb in RELATED,
                    valid=len(distances),
                    exact=exact,
                    sym=sym,
                    coverage=any(s <= 1 for _, s in distances.values()),
                )
            )
    old.write(ROOT / "heavy.csv", output)
    summary = []
    for arm in ("steric", "prior"):
        for label in ("all", "development", "transfer", "six", "unflagged", "restricted"):
            group = [
                r
                for r in output
                if r["arm"] == arm
                and (
                    label in ("all", r["panel"])
                    or (label == "unflagged" and not r["flagged"])
                    or (label == "restricted" and not (r["flagged"] or r["related"]))
                )
            ]
            valid = [r for r in group if r["index"]]
            summary.append(
                dict(
                    arm=arm,
                    panel=label,
                    masks=len(group),
                    accepted=len(valid),
                    coverage=sum(r["coverage"] for r in group),
                    hits=sum(r["sym"] <= 1 for r in valid),
                    exact=sum(r["exact"] <= 1 for r in valid),
                    median=statistics.median(r["sym"] for r in valid) if valid else "",
                )
            )
    old.write(ROOT / "summary.csv", summary)


if __name__ == "__main__":
    {"lists": lists, "select": select, "report": report}[sys.argv[1]](*sys.argv[2:])
