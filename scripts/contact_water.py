"""Final-choice HOH ablation on the archived 34 ARG masks."""

import json
import sys
from pathlib import Path

import numpy as np

from scripts.contact_rank import BASE, PIN, old, winners

ROOT = Path("tmp/contact-water-01")
CONTROL = Path("tmp/contact-rank-01/sealed-winners.csv")
REF = Path("tmp/ccd-availability-01")
ARMS = ("final", "refined", "final_no_hoh", "refined_no_hoh")
RULE = """Archived final five per mask in order; omit issues, no replacement.
Maximize radial - 4*after, first on ties, no bonuses. final uses initial
rounded points, refined uses archived candidate. Only zero radial weights
[:,6,:] for no_hoh arms. Keep all waters, sterics, gates and after unchanged.
Seal before checking initial/refined controls and measuring selected refined
heavy fit and fit_exact from availability, including <=1 angstrom counts."""


def digest(path):
    return old.panel.sha(path.read_bytes())


def freeze():
    ROOT.mkdir()
    old.save(ROOT / "plan.json", dict(rule=RULE, code=digest(Path(__file__)), base=PIN,
                                      training=old.TRAIN_SHA))
    old.checked(BASE / "freeze.json", PIN)
    trace = old.verify(BASE)
    weights = np.array(json.loads(old.checked(old.TRAIN, old.TRAIN_SHA))["weights"])
    masked = weights.copy()
    masked[:, 6, :] = 0
    scores = []
    for case, source, site in old.masks():
        d = case["source_sha"]
        t = trace[d]
        ids = t["lists"]["final"]
        if len(ids) != 5 or len(set(ids)) != 5:
            raise ValueError("shortlist")
        valid = [t["attempts"][i] for i in ids if not t["attempts"][i]["issues"]]
        env = old.atoms(source)
        starts = {r["index"]: r["points"] for r in t["rows"]}
        points = [starts[a["index"]] for a in valid]
        points.extend([[a["candidate"][n] for n in old.light.NAMES] for a in valid])
        features = old.features(np.array(points), env, site)
        full = (features * weights).sum(axis=(1, 2, 3))
        ablated = (features * masked).sum(axis=(1, 2, 3))
        if not np.array_equal(full[:len(valid)], [a["radial"] for a in valid]):
            raise ValueError("initial radial drift")
        values = np.vstack((*np.split(full, 2), *np.split(ablated, 2))).T
        for a, radial in zip(valid, values, strict=True):
            scores.append(dict(source_sha=d, index=a["index"], staged_sha=a["output_sha"],
                               after=a["after"], **dict(zip(ARMS, radial - 4*a["after"], strict=True))))
    if len(scores) != 145 or len({r["source_sha"] for r in scores}) != 34:
        raise ValueError("coverage")
    choices = [
        dict(source_sha=d, index=r["index"], staged_sha=r["staged_sha"], arm=arm)
        for arm in ARMS for d, (r, _) in winners(scores, arm).items()
    ]
    old.write(ROOT / "scores.csv", scores)
    old.write(ROOT / "sealed-winners.csv", choices)
    files = ("plan.json", "scores.csv", "sealed-winners.csv")
    old.save(ROOT / "freeze.json", {f: digest(ROOT / f) for f in files})
    print("freeze", digest(ROOT / "freeze.json"), "choices", digest(ROOT / "sealed-winners.csv"))


if __name__ == "__main__" and sys.argv[1:] == ["freeze"]:
    freeze()
