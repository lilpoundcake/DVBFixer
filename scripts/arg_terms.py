"""Exploratory leave-one-term-out diagnostic on the frozen ten-start panel."""

import csv
import json
import sys
from pathlib import Path

from scripts import arg_medoid as trial
from scripts.ccd_pairs import hit, quality
from scripts.contact_rank import evaluate
from scripts.shortlist_trial import FIT, FIT_SHA, old

RULE = """Decompose each passing top-ten score. Drop one term at a time with
no retuning; preserve original start order on ties. Compare full gains and
losses only after sealing. Inspect signed contributions to score gaps for
outranked full hits. Post hoc diagnostic, same archived analytical H evidence."""
ARMS = ("control", "no_radial", "no_steric", "no_matching")


def terms(r):
    a, b, c = r["r1"], -4 * r["after"], 2 * r["count"]
    return dict(
        radial=a,
        steric=b,
        matching=c,
        control=a + b + c,
        no_radial=b + c,
        no_steric=a + c,
        no_matching=a + b,
    )


def freeze(root):
    from scripts.contact_fast import weights

    root.mkdir()
    plan = dict(
        rule=RULE, script=trial.sha(Path(__file__).read_bytes()), fit=FIT_SHA, pins=trial.PINS
    )
    (root / "plan.json").write_text(json.dumps(plan, indent=2))
    archive = json.loads(old.checked(FIT / "freeze.json", FIT_SHA))["files"]
    attempts = trial.read("shortlist-attempts")
    rows = []
    for case, data, site in old.masks():
        d = case["source_sha"]
        fits = json.loads(old.checked(FIT / f"{d}.json", archive[d]))
        prefix = [
            r
            for r in attempts
            if r["source_sha"] == d and r["arm"] == "fifteen" and int(r["position"]) <= 10
        ]
        if [int(r["position"]) for r in prefix] != list(range(1, 11)):
            raise ValueError("start order")
        for j in (0, 5):
            block = prefix[j : j + 5]
            selected = {}
            for ref in block:
                i = ref["index"]
                fit = fits[int(i)]["fit"]
                if (fit["index"], fit["output_sha"], ";".join(fit["issues"])) != (
                    i,
                    ref["staged_sha"],
                    ref["issues"],
                ):
                    raise ValueError("fit drift")
                # The initial radial score is unused by every arm.
                selected[i] = dict(fit, radial=0)
            if all(f["issues"] for f in selected.values()):
                continue
            scores = evaluate(
                dict(lists={"final": list(selected)}, attempts=selected), data, site, weights()
            )
            for ref, r in zip((x for x in block if not x["issues"]), scores, strict=True):
                values = terms(r)
                if r["index"] != ref["index"] or str(values["control"]) != ref["score"]:
                    raise ValueError("score drift")
                rows.append(
                    dict(
                        source_sha=d,
                        index=r["index"],
                        staged_sha=r["staged_sha"],
                        position=ref["position"],
                        **values,
                    )
                )
    if len(rows) != 263 or len({r["staged_sha"] for r in rows}) != 263:
        raise ValueError("coverage")
    trial.write(root / "choices.csv", rows)
    print(trial.seal(root))


def results(rows):
    evidence = {r["staged_sha"]: r for r in trial.read("shortlist-all")}
    groups = {}
    for row in rows:
        item = evidence.pop(row["staged_sha"])
        if any(item[k] != row[k] for k in ("source_sha", "index")):
            raise ValueError("identity")
        groups.setdefault(row["source_sha"], []).append((row, item))
    if len(groups) != 34:
        raise ValueError("missing mask")
    for d, group in groups.items():
        for arm in ARMS:
            r, item = max(group, key=lambda pair: float(pair[0][arm]))
            yield dict(
                source_sha=d,
                case=item["case"],
                arm=arm,
                index=r["index"],
                staged_sha=r["staged_sha"],
                quality=int(quality(item)),
                full=int(hit(item)),
                sym=item["sym_rmsd"],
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
            trial.write(root / "results.csv", list(results(csv.DictReader(stream))))
