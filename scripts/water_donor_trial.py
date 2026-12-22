"""Private retrospective water-donor diagnostic. Run sequentially as a module."""

import json
import math
from pathlib import Path
from unittest.mock import patch

import numpy as np
from scipy.spatial.distance import cdist
from scipy.spatial.transform import Rotation

from scripts import water_guard as guard
from scripts import water_turn as w
from scripts.trial_transfer import validate_frame

ROOT = Path("tmp/water-donor-01")
RULE = """Retrospective diagnostic only. Both archived CPU cis panels (34 each)
and the same six H-stress cases at 41/42/43. Same trigger, eligibility, frame,
unit occupancy, images, rigid 256 x 36 grid rounded to 0.001 A, stable minimum
sum squared H displacement and strong protection as water_guard. For each
original strong water H to unambiguous canonical protein O (same H name, atom
and image; O-O 2.5..3.4, H-O 1.4..2.5, O-H-O >=150 degrees), allow clearance
<=0.10 ONLY if still strong and H-O distance >= original. Otherwise require
>0.10 beyond severe as before. No validator changes. Count both severe (<=0)
and buffered (<=0.10) pairs before/after/new in triggered water neighborhoods.
Abstain on no solution. No production or chemical qualification."""


def grid(p):
    i = np.arange(256)
    z = 1 - (2 * i + 1) / 256
    r = np.sqrt(1 - z * z)
    phi = math.pi * (3 - math.sqrt(5)) * i
    axes = np.column_stack((r * np.cos(phi), r * np.sin(phi), z))
    vectors = np.deg2rad(np.arange(5, 181, 5))[:, None, None] * axes
    matrices = Rotation.from_rotvec(vectors.reshape(-1, 3)).as_matrix()
    return np.round(p[0] + (p[1:] - p[0]) @ matrices.transpose(0, 2, 1), 3)


def donors(p, points, acceptors):
    return {
        (i, j)
        for i, h in enumerate(p[1:])
        for j in acceptors
        if guard.strong([p[0], h], [points[j]])
    }


def allowed(p, q, points, cut, acceptors):
    original = donors(p, points, acceptors)
    current = donors(q, points, acceptors)
    if not w.rigid(p, q) or not {j for _, j in original} <= {j for _, j in current}:
        return False
    d0, d1 = (cdist(v[1:], points) for v in (p, q))
    return all(
        (i, j) in original & current and d1[i, j] >= d0[i, j]
        for i, j in np.argwhere(d1 - cut <= 0.10)
    )


def choose(p, points, cut, acceptors):
    pairs = grid(p)
    d = cdist(pairs.reshape(-1, 3), points).reshape(len(pairs), 2, -1)
    ok = d - cut > 0.10
    for i, j in donors(p, points, acceptors):
        ok[:, i, j] |= d[:, i, j] >= cdist(p[1:], points)[i, j]
    ids = np.flatnonzero(ok.all(axis=(1, 2)))
    scores = np.sum((pairs[ids] - p[1:]) ** 2, axis=(1, 2))
    for idx in ids[np.argsort(scores, kind="stable")]:
        q = np.vstack((p[0], pairs[idx]))
        if allowed(p, q, points, cut, acceptors):
            return q
    return None


def report(keys, p, q, labels, points, cut, elements, atoms, acceptors):
    info = dict(water=":".join(keys[0][:3]).rstrip(":"))
    gaps = [cdist(v[1:], points) - cut for v in (p, q)]
    for name, threshold in (("severe", 0), ("buffer", 0.10)):
        old, new = (set(map(tuple, np.argwhere(g <= threshold))) for g in gaps)
        info.update({name + "0": len(old), name + "1": len(new), name + "_new": len(new - old)})
    old, new = (w.donor_contacts(v, labels, points, elements) for v in (p, q))
    info.update(lost=len(old - new), gained=len(new - old))
    details = []
    for i, j in sorted(
        set(map(tuple, np.argwhere(np.minimum(*gaps) <= 0.10))) | donors(p, points, acceptors)
    ):
        k, op, shift = labels[j]
        a = points[j]
        pair = dict(h=keys[i + 1][-1], atom=k, res=atoms[k][17:20].decode(), op=op, shift=shift)
        for n, v in enumerate((p, q)):
            h = v[i + 1]
            pair[str(n)] = dict(
                distance=math.dist(h, a),
                gap=float(gaps[n][i, j]),
                angle=float(w.angle_degrees(v[0], h, a)),
                strong=(i, j) in donors(v, points, acceptors),
            )
        details.append(pair)
    return info | dict(positions=[p.tolist(), q.tolist()], contacts=details)


def turn(path, source, target):
    # Let the original driver perform admission and assemble its exact neighborhood.
    # Stop before selection; keep the original strict roundtrip validator intact.
    labels = []
    keys = []
    nearby = w.nearby

    def capture(src, coords, elements, water):
        keys.extend(water)
        for label, point, cut in nearby(src, coords, elements, water):
            labels.append(label)
            yield label, point, cut

    validate_frame(source)
    with patch.object(w, "nearby", capture), patch.object(w, "choose", return_value=None) as search:
        raw, status = guard.original_turn(path, source, target)
    if not search.called:
        return raw, status
    if float(w.inventory(source)[keys[0]][54:60]) != 1:
        return raw, {"status": "ineligible"}
    p, points, cut = search.call_args.args
    atoms = w.inventory(raw)
    _, elements, graph = w.topology(str(path))
    acceptors = [j for j, (k, _, _) in enumerate(labels) if guard.protein_oxygen(k, atoms[k])]
    if any(any(elements[b] in {"H", "D"} for b in graph[labels[j][0]]) for j in acceptors):
        raise ValueError("ambiguous protonated oxygen")
    q = choose(p, points, cut, acceptors)
    result = raw
    if q is not None:
        result = w.render(raw, dict(zip(keys[1:], q[1:], strict=True)))
        after = w.inventory(result)
        reread = np.array([w.xyz(after[k]) for k in keys])
        if (
            not np.array_equal(q, reread)
            or not allowed(p, reread, points, cut, acceptors)
            or w.render(result, dict(zip(keys[1:], p[1:], strict=True))) != raw
        ):
            raise ValueError("coordinate roundtrip")
        status = {"status": "turned"}
    return result, status | report(
        keys, p, p if q is None else q, labels, points, cut, elements, atoms, acceptors
    )


def run(root):
    root.mkdir()
    bases = {
        arm: Path(f"tmp/cis-{archive}-01")
        for arm, archive in (("bonus", "contact"), ("final", "trial"))
    }
    stress = Path("tmp/h-seed-stress-01")
    w.checked(
        stress / "plan.json", "4cd41adc2be9b1080d528e21b61c602c07ae6945e8e6748558ee64b9c4fca4d6"
    )
    bases.update({str(seed): stress / str(seed) for seed in (41, 42, 43)})
    protocol = dict(
        rule=RULE,
        code=[w.sha(Path(m).read_bytes()) for m in (__file__, guard.__file__, w.__file__)],
        panels={
            arm: [w.sha((base / f).read_bytes()) for f in ("grid.json", "readback.csv")]
            for arm, base in bases.items()
        },
    )
    (root / "protocol.json").write_text(json.dumps(protocol, indent=2))
    rows, evidence, panels = [], {}, {}
    evaluate = w.evaluate
    for arm, base in bases.items():
        cases = json.loads((base / "grid.json").read_bytes())
        records = [r for r in w.read(base / "readback.csv") if r["method"] == "cis"]
        size = 6 if arm.isdigit() else 34
        if (
            len(records) != size
            or len(cases) != size
            or {r["source_sha"] for r in records} != cases.keys()
            or panels.setdefault(size, cases.keys()) != cases.keys()
        ):
            raise ValueError("panel drift")
        for r in records:
            case = cases[r["source_sha"]]["case"]
            if case["label"] != r["case"] or r["index"] != "cis":
                raise ValueError("selection drift")
            audits = []

            def audit(*args, audits=audits):
                result = evaluate(*args)
                audits.append(result)
                return result

            with patch.object(w, "turn", turn), patch.object(w, "evaluate", audit):
                row, proof = w.run_one(base, root / arm / r["case"], case, r)
            for name in ("positions", "contacts"):
                if name in row:
                    proof[name] = row.pop(name)
            evidence[arm + ":" + r["case"]] = proof | dict(audits=audits)
            rows.append(dict(arm=arm, **row))
            w.topology.cache_clear()
        print(arm, "complete", flush=True)
    w.write(root / "paired.csv", rows)
    (root / "readback.json").write_text(json.dumps(evidence, indent=2, allow_nan=False))


if __name__ == "__main__":
    run(ROOT)
