"""Incremental donor matching against fixed crystallographic protein oxygens."""

import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy.spatial.distance import pdist

from scripts import arg_donor_angle as donor
from scripts import arg_medoid as trial
from scripts import contact_rank as rank
from scripts.ccd_pairs import broad, hit, quality
from scripts.probe_crystal_colony import crystal_images, xray_cell
from scripts.probe_public_branch_panel import key, records
from scripts.shortlist_trial import FIT, FIT_SHA, old
from scripts.trial_transfer import validate_frame

RULE = """Historical ten starts. Add only nonidentity crystal copies of fixed
canonical protein acceptors, including other copies of the target backbone O.
One joint binary matching across the asymmetric unit and all mates. Retain
the original steric, refinement, radial and self-inclusive image gates.
Require verified X-ray frame. Refuse coincident acceptors in local context.
No free orientation of waters or inferred ligand chemistry. Compare full
hits and losses, quality and symmetric and exact errors after freezing."""


def mates(source, env, site, poses):
    if not xray_cell(source):
        raise ValueError("X-ray cell required")
    validate_frame(source)
    keys = {k for k, v in env.items() if rank.acceptors({k: v}, None)}
    (header,) = [l for l in source.splitlines(True) if l.startswith(b"CRYST1")]
    oxygen = header + b"".join(l for l in records(source) if key(l) in keys)
    if len(records(oxygen)) != len(keys):
        raise ValueError("oxygen identity")
    center = np.asarray(env[*site, "CB"][0])
    radius = (
        max(np.linalg.norm(np.asarray(p[n]) - center) for p in poses for n in ("NE", "NH1", "NH2"))
        + 3.500001
    )
    points = [p for image, _ in crystal_images(oxygen, center, radius) for p in image]
    local = [env[k][0] for k in keys if np.linalg.norm(np.asarray(env[k][0]) - center) <= radius]
    if points and np.any(pdist(np.asarray(local + points)) < 1e-5):
        raise ValueError("duplicate acceptor")
    return points


def freeze(root):
    root.mkdir()
    plan = dict(
        rule=RULE, script=trial.sha(Path(__file__).read_bytes()), fit=FIT_SHA, terms=donor.PIN
    )
    (root / "plan.json").write_text(json.dumps(plan, indent=2))
    archive = json.loads(old.checked(FIT / "freeze.json", FIT_SHA))["files"]
    refs = list(csv.DictReader(old.checked(donor.TERMS, donor.PIN).decode().splitlines()))
    rows = []
    for case, data, site in old.masks():
        d = case["source_sha"]
        fits = json.loads(old.checked(FIT / f"{d}.json", archive.pop(d)))
        env = old.atoms(data)
        oxygen = rank.acceptors(env, site)
        fixed = {name: env[*site, name][0] for name in ("CA", "CB")}
        group = [r for r in refs if r["source_sha"] == d]
        poses = []
        for r in group:
            fit = fits[int(r["index"])]["fit"]
            if fit["issues"] or fit["index"] != r["index"] or fit["output_sha"] != r["staged_sha"]:
                raise ValueError("fit identity")
            poses.append(fixed | fit["candidate"])
        images = mates(data, env, site, poses)
        choices = []
        for r, pose in zip(group, poses, strict=True):
            before = rank.contacts(pose, oxygen)
            after = rank.contacts(pose, oxygen + images)
            base = float(r["no_matching"])
            if before > after or base + 2 * before != float(r["control"]):
                raise ValueError("control drift")
            choices.append(
                dict(
                    source_sha=d,
                    index=r["index"],
                    staged_sha=r["staged_sha"],
                    position=r["position"],
                    images=len(images),
                    before=before,
                    after=after,
                    control=base + 2 * before,
                    augmented=base + 2 * after,
                )
            )
        for arm in ("control", "augmented"):
            best = max(choices, key=lambda r: r[arm])
            for r in choices:
                r["pick_" + arm] = int(r is best)
        rows.extend(choices)
    if archive or len(rows) != 263 or len({r["staged_sha"] for r in rows}) != 263:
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
        for arm in ("control", "augmented"):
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
