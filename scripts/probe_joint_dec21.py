"""Private double-mask pilot. Run freeze, prepare, score separately."""

import csv
import json
import sys
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

import numpy as np
from scipy.spatial.distance import cdist

from scripts.probe_crystal_colony import support
from scripts.probe_double_grid import assemble, execute, verify
from scripts.probe_grid_strict import (
    RADII,
    DatRecord,
    hydrogen_bonds,
    image_gap,
    inventory,
    ownership,
    sha,
    topology,
    xyz,
)
from scripts.probe_long_rotamer_availability import enumerate_poses

OLD = Path("tmp/double-grid-dec21").resolve()
OUT = Path("tmp/joint-dec21").resolve()
RULE = """Use masked site seeds only. Top 32 eligible expanded-grid poses per site
by summed 1 A symmetry-aware kernel over all eligible poses, ties by grid index.
Rank pairs by product of supports times min(1, min direct tail-tail vdW gap
plus 0.9 A, divided by 0.9 A); veto nonpositive margins. Tie by grid indices.
Take first pair with positive joint heavy image_gap (both tails included).
No fallback after assembly or H; one prepare per surviving mask. Require old
double verify plus successful exit, ownership, hydrogen_bonds and joint heavy
image_gap after H. Compare symmetry RMSD on mutual strict passes only."""


def mask(targets):
    return {(*t["site"], n) for t in targets for n in t["names"]}


def shortlist(seed, source, t):
    base, observed = inventory(seed.read_bytes()), inventory(source)
    if base.keys() - observed.keys() != mask([t]) or any(
        xyz(base[k]) != xyz(l) for k, l in observed.items()
    ):
        raise ValueError("seed differs outside target")
    poses = {i: p for i, (p, ok) in enumerate(enumerate_poses(seed, t, expand=True)) if ok}
    if not poses:
        return []
    names = t["names"]
    points = np.array([[p[n] for n in names] for p in poses.values()])
    weights = support(points, names, t["res"]).sum(axis=1)
    candidates = []
    for (i, p), w in zip(poses.items(), weights, strict=True):
        lines = []
        for n in names:
            line = base[*t["site"], n]
            coords = "".join(f"{x:8.3f}" for x in p[n]).encode()
            lines.append(line[:30] + coords + line[54:])
        candidates.append((i, float(w), p, b"".join(lines)))
    return sorted(candidates, key=lambda a: (-a[1], a[0]))[:32]


def ranked(left, right):
    pairs = []
    for i, w, a, _ in left:
        for j, v, b, _ in right:
            distances = cdist(list(a.values()), list(b.values()))
            radii = np.add.outer([RADII[n[0]] for n in a], [RADII[n[0]] for n in b])
            margin = float((distances - radii + 0.9).min())
            if margin > 0:
                pairs.append((w * v * min(1, margin / 0.9), i, j, margin))
    return sorted(pairs, key=lambda r: (-r[0], r[1], r[2]))


def select(source, targets, pools):
    pairs = ranked(*pools)
    lookup = [{p[0]: p for p in pool} for pool in pools]
    info = dict(counts=list(map(len, pools)), direct=len(pairs), source_sha=sha(source))
    for rank, (score, i, j, margin) in enumerate(pairs):
        a, b = lookup[0][i], lookup[1][j]
        gap = image_gap(source, a[3] + b[3], mask(targets))
        if gap is not None and gap > 0:
            return dict(
                info,
                indices=[i, j],
                score=score,
                supports=[a[1], b[1]],
                margin=margin,
                image=str(gap),
                vetoes=rank,
                poses=[a[2], b[2]],
            )
    return dict(info, refusal="no compatible pair", vetoes=len(pairs))


def cases():
    plan = json.loads((OLD / "plan.json").read_bytes())
    if len(plan) != 8 or len({c["label"] for c in plan}) != 8:
        raise ValueError("unexpected panel")
    return plan


def source_for(c):
    source = Path(c["input"]).read_bytes()
    if sha(source) != c["source_sha"]:
        raise ValueError("mask changed")
    return source


def pick(c):
    source = source_for(c)
    seeds = [Path(c["input"]).parent / f"site-{i}/seed.pdb" for i in range(2)]
    pools = [shortlist(s, source, t) for s, t in zip(seeds, c["targets"], strict=True)]
    return select(source, c["targets"], pools)


def save(name, value):
    with (OUT / name).open("x") as f:
        json.dump(value, f, indent=2)


def freeze():
    OUT.mkdir()
    (OUT / "rule.txt").write_text(RULE)
    panel = cases()
    with ProcessPoolExecutor(4) as pool:
        save(
            "blind.json", dict(zip([c["label"] for c in panel], pool.map(pick, panel), strict=True))
        )


def prepare():
    picks = json.loads((OUT / "blind.json").read_bytes())
    staged, tasks = {}, []
    for c in cases():
        label = c["label"]
        source = source_for(c)
        p = picks[label]
        if p["source_sha"] != sha(source):
            raise ValueError("selection mismatch")
        if "refusal" in p:
            staged[label] = p
            continue
        path, issues = assemble(source, c["targets"], p["poses"], OUT / label)
        data = path.read_bytes()
        dat = DatRecord.load(path.with_suffix(".dat"))
        if not ownership(data, dat) or dat.added_keys() != mask(c["targets"]):
            issues.append("staged ownership")
        if str(image_gap(source, data, mask(c["targets"]))) != p["image"]:
            issues.append("staged image mismatch")
        (path.parent / "masked.pdb").write_bytes(source)
        staged[label] = dict(folder=str(path.parent), heavy=issues, staged_sha=sha(data))
        if not issues:
            tasks.append(dict(input=str(path), targets=c["targets"]))
    save("assembly.json", staged)
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(execute, tasks))


def strict(c, method, selection):
    source = source_for(c)
    row = verify(c, method, selection)
    if row["published"] != "True":
        row.update(strict=False, failed=row["reason"])
        return row
    path = Path(row["path"])
    data = path.read_bytes()
    gap = image_gap(source, data, mask(c["targets"]))
    checks = dict(
        verify=row["pass"] == "True",
        exit=json.loads((path.parent / "execution.json").read_bytes())["rc"] == 0,
        ownership=ownership(data, DatRecord.load(path.with_suffix(".dat"))),
        hydrogen_bonds=hydrogen_bonds(*topology(str(path))),
        image_gap=gap is not None and gap > 0,
    )
    if method == "joint":
        checks["stage"] = (
            sha((path.parent.parent / "input.pdb").read_bytes()) == selection["staged_sha"]
        )
    row.update(
        strict=all(checks.values()),
        gap=str(gap),
        failed=";".join(k for k, ok in checks.items() if not ok),
    )
    return row


def score():
    old = json.loads((OLD / "assembly.json").read_bytes())
    new = json.loads((OUT / "assembly.json").read_bytes())
    rows = []
    for c in cases():
        label = c["label"]
        for method in ("joint", "crystal", "support", "shared-heavy", "legacy"):
            selection = new[label] if method == "joint" else old[label].get(method)
            rows.append(strict(c, method, selection))
    save("audit.json", rows)
    with (OUT / "compact.csv").open("x") as f:
        writer = csv.DictWriter(
            f,
            fieldnames="case method strict failed local gap sym_rmsd rmsd".split(),
            extrasaction="ignore",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    {"freeze": freeze, "prepare": prepare, "score": score}[sys.argv[1]]()
