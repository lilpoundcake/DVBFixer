"""Post hoc prefix sensitivity of the archived crystal contact experiment."""

import csv
import json
import sys
from pathlib import Path
from statistics import median

from scripts import arg_image_contacts as image
from scripts import arg_medoid as trial
from scripts import contact_rank as rank
from scripts.ccd_pairs import FLAGGED, RELATED, broad, hit, quality
from scripts.contact_fast import weights
from scripts.shortlist_trial import FIT, FIT_SHA, old

REFERENCE = Path("tmp/arg-image-contacts-01/choices.csv")
PIN = "a4a53a55c6d7ac3ac90dccdb41f5f28e5aa22fca8daab8fe07398150845c13a1"
ARMS = ("control", "augmented")
BUDGETS = (5, 10, 15)
RULE = """Post hoc, same 34 masks. First 5/10/15 positions of fifteen, no
replacement. Use image_contacts chemistry and gates unchanged. One mate set
per mask spanning all passing poses in fifteen. Score each passing pose once:
refined radial - 4*after + 2*maximum matching, ASU vs joint ASU+mates.
Stable first maximum. Check ten-start identities, counts, scores and picks;
mate radius may expand. Seal before triple-key outcome join. Compare paired
full and quality gains/losses within budget, exact and symmetric RMSD, panels
and exclusion of flagged and related cases. No qualification or tuning."""


def identity(r):
    return r["source_sha"], r["index"], r["staged_sha"]


def picks(group):
    for budget in BUDGETS:
        prefix = [r for r in group if int(r["position"]) <= budget]
        for arm in ARMS:
            yield budget, arm, max(prefix, key=lambda r: float(r[arm]))


def check_overlap(group, refs):
    for r in group:
        if int(r["position"]) > 10:
            continue
        ref = refs.pop(identity(r))
        for k in ("position", "before", "after", "control", "augmented"):
            if str(r[k]) != ref[k]:
                raise ValueError(f"ten-start drift: {k}")
        if r["images"] < int(ref["images"]):
            raise ValueError("mate coverage")
        for arm in ARMS:
            if str(int(10 in r[arm + "_budgets"])) != ref["pick_" + arm]:
                raise ValueError("ten-start winner")


def score(case, data, site, fits, starts):
    d = trial.sha(data)
    if d != case["source_sha"] or [int(r["position"]) for r in starts] != list(range(1, 16)):
        raise ValueError("source/order")
    selected = {}
    for r in starts:
        i = r["index"]
        f = fits[int(i)]["fit"]
        if (f["index"], f["output_sha"], ";".join(f["issues"])) != (
            i,
            r["staged_sha"],
            r["issues"],
        ) or bool(r["issues"]) == bool(r["score"]):
            raise ValueError("fit drift")
        selected[i] = dict(f, radial=0)
    if len(selected) != 15:
        raise ValueError("repeated start")
    env = old.atoms(data)
    fixed = {name: env[*site, name][0] for name in ("CA", "CB")}
    poses = {i: fixed | f["candidate"] for i, f in selected.items() if not f["issues"]}
    mates = image.mates(data, env, site, poses.values())
    joint = rank.acceptors(env, site) + mates
    group = []
    for j in (0, 5, 10):
        block = starts[j : j + 5]
        valid = [r for r in block if not r["issues"]]
        if not valid:
            continue
        t = dict(lists={"final": [r["index"] for r in block]}, attempts=selected)
        for r, s in zip(valid, rank.evaluate(t, data, site, weights()), strict=True):
            i = r["index"]
            stage = old.staged_bytes(case, data, selected[i]["candidate"])
            if (
                s["index"] != i
                or str(s["refined_bonus"]) != r["score"]
                or trial.sha(stage) != r["staged_sha"]
            ):
                raise ValueError("control drift")
            after = rank.contacts(poses[i], joint)
            if after < s["count"]:
                raise ValueError("joint matching")
            group.append(
                dict(
                    source_sha=d,
                    index=i,
                    staged_sha=r["staged_sha"],
                    position=r["position"],
                    images=len(mates),
                    before=s["count"],
                    after=after,
                    control=s["refined_bonus"],
                    augmented=s["r1"] - 4 * s["after"] + 2 * after,
                    control_budgets=[],
                    augmented_budgets=[],
                )
            )
    for budget, arm, best in picks(group):
        best[arm + "_budgets"].append(budget)
    return group


def protocol():
    return dict(
        rule=RULE,
        script=trial.sha(Path(__file__).read_bytes()),
        image=trial.sha(Path(image.__file__).read_bytes()),
        reference=PIN,
        pins=trial.PINS,
        fit=FIT_SHA,
        training=old.TRAIN_SHA,
    )


def freeze(root):
    root.mkdir()
    (root / "plan.json").write_text(json.dumps(protocol(), indent=2))
    archive = json.loads(old.checked(FIT / "freeze.json", FIT_SHA))["files"]
    refs = {
        identity(r): r for r in csv.DictReader(old.checked(REFERENCE, PIN).decode().splitlines())
    }
    if len(refs) != 263:
        raise ValueError("reference coverage")
    attempts = trial.read("shortlist-attempts")
    rows = []
    for case, data, site in old.masks():
        d = case["source_sha"]
        fits = json.loads(old.checked(FIT / f"{d}.json", archive.pop(d)))
        starts = [r for r in attempts if r["source_sha"] == d and r["arm"] == "fifteen"]
        group = score(case, data, site, fits, starts)
        check_overlap(group, refs)
        for r in group:
            for arm in ARMS:
                k = arm + "_budgets"
                r[k] = ";".join(map(str, r[k]))
        rows.extend(group)
    if archive or refs or len(rows) != 366 or len({r["staged_sha"] for r in rows}) != 366:
        raise ValueError("coverage")
    trial.write(root / "choices.csv", rows)
    print(trial.seal(root))


def evaluate(rows):
    archive = trial.read("shortlist-all")
    evidence = {identity(r): r for r in archive}
    if len(archive) != 366 or len(evidence) != 366:
        raise ValueError("archive coverage")
    groups = {}
    for r in rows:
        r["item"] = evidence.pop(identity(r))
        groups.setdefault(r["source_sha"], []).append(r)
    if evidence or len(groups) != 34:
        raise ValueError("join coverage")
    for group in groups.values():
        for budget, arm, best in picks(group):
            if [r for r in group if str(budget) in r[arm + "_budgets"].split(";")] != [best]:
                raise ValueError("selection drift")
            item = best["item"]
            if arm == "control":
                base = item
            yield dict(
                case=item["case"],
                panel=item["panel"],
                budget=budget,
                arm=arm,
                index=best["index"],
                position=best["position"],
                changed=int(identity(base) != identity(item)),
                broad=int(broad(item)),
                quality=int(quality(item)),
                full=int(hit(item)),
                quality_delta=int(quality(item)) - int(quality(base)),
                full_delta=int(hit(item)) - int(hit(base)),
                exact=item["exact_rmsd"],
                sym=item["sym_rmsd"],
            )


def summarize(results):
    for panel, n in (("all", 34), ("development", 18), ("transfer", 10), ("six", 6), ("omit", 25)):
        for budget in BUDGETS:
            for arm in ARMS:
                rows = [
                    r
                    for r in results
                    if r["budget"] == budget
                    and r["arm"] == arm
                    and (
                        panel in ("all", r["panel"])
                        or (panel == "omit" and r["case"][5:9] not in FLAGGED | RELATED)
                    )
                ]
                if len(rows) != n:
                    raise ValueError("panel")
                out = dict(panel=panel, budget=budget, arm=arm, n=n)
                for k in ("changed", "broad", "quality", "full"):
                    out[k] = sum(r[k] for r in rows)
                for k in ("full", "quality"):
                    for label, delta in (("gain", 1), ("loss", -1)):
                        out[k + "_" + label] = ";".join(
                            r["case"][5:9] for r in rows if r[k + "_delta"] == delta
                        )
                for k in ("exact", "sym"):
                    vals = [float(r[k]) for r in rows if r["broad"]]
                    out[k + "_median"] = median(vals) if vals else ""
                    out[k + "_close"] = sum(v <= 1 for v in vals)
                out["exact_hit"] = sum(r["quality"] and float(r["exact"]) <= 1 for r in rows)
                yield out


def report(root, pin):
    if trial.seal(root) != pin or json.loads((root / "plan.json").read_bytes()) != protocol():
        raise ValueError("seal")
    with (root / "choices.csv").open() as stream:
        results = list(evaluate(csv.DictReader(stream)))
    summary = list(summarize(results))
    trial.write(root / "results.csv", results)
    trial.write(root / "summary.csv", summary)


if __name__ == "__main__":
    root = Path(sys.argv[1])
    if len(sys.argv) == 2:
        freeze(root)
    else:
        report(root, sys.argv[2])
