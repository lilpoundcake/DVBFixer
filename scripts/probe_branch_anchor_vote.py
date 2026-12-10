"""Private fixed-CB grid tie-breaker using observed anchor angles and independent donors."""

import csv
import functools
import json
import math
import os
import sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from scripts.chemical_reconstruction_file_controls import inventory
from scripts.probe_prepared_branch_grid import baseline, remove_records
from scripts.probe_public_branch_panel import (
    ARCHIVE,
    ROOT,
    assess,
    execute,
    key,
    records,
    save,
    sha,
    xyz,
)

from dvbfixer.chemical_reconstruction.measurement import angle_degrees
from dvbfixer.diagnose.geometry import signed_dihedral_degrees as dihedral


def periodic(x):
    return (x + 180) % 360 - 180


def family(chi):
    return min((-60, 60, 180), key=lambda x: abs(periodic(x - chi)))


def sites(raw):
    groups = {}
    for line in records(raw):
        if line.startswith(b"ATOM"):
            groups.setdefault(key(line)[:3], []).append(line)
    keys = list(groups)
    for i, k in enumerate(keys[1:-1], 1):
        group = groups[k]
        res = group[0][17:20].decode()
        if res not in ("VAL", "THR") or not keys[i - 1][0] == k[0] == keys[i + 1][0]:
            continue
        if any(
            l[16:17].strip() or float(l[54:60]) != 1 for g in keys[i - 1 : i + 2] for l in groups[g]
        ):
            continue
        prev, pts, nxt = ({key(l)[3]: xyz(l) for l in groups[g]} for g in keys[i - 1 : i + 2])
        if not {"N", "CA", "C", "CB"} <= pts.keys() or "C" not in prev or "N" not in nxt:
            continue
        n, ca, c, cb = (pts[a] for a in ("N", "CA", "C", "CB"))
        if not all(1 <= d <= 1.8 for d in (math.dist(prev["C"], n), math.dist(c, nxt["N"]))):
            continue
        features = (
            dihedral(prev["C"], n, ca, c),
            dihedral(n, ca, c, nxt["N"]),
            angle_degrees(n, ca, cb),
            angle_degrees(c, ca, cb),
        )
        yield k, res, features, pts


def select(request, result, identity, name, mask):
    case = json.loads(Path(os.environ["BRANCH_CASE"]).read_bytes())
    target = identity.chain_id, identity.sequence_number, identity.insertion_code
    if target != tuple(case["site"]):
        return result.selected_index
    folder = Path(case["input"]).parent
    rows = list(sites(Path(case["input"]).read_bytes()))
    _, _, x, pts = next(r for r in rows if r[0] == target)
    donors = json.loads((folder.parent / "donors.json").read_bytes())
    nearest = {}
    for pdb_id, res, features, well in donors:
        if res != name:
            continue
        dist = sum(
            (periodic(a - b) / s) ** 2 for a, b, s in zip(x, features, (30, 30, 2, 2), strict=True)
        )
        if pdb_id not in nearest or dist < nearest[pdb_id][0]:
            nearest[pdb_id] = dist, well
    neighbors = sorted(nearest.items(), key=lambda item: item[1][0])[:7]
    votes = Counter(w for _, (_, w) in neighbors)
    preferred, count = votes.most_common(1)[0]
    options = []
    for a in result.attempts:
        if a.selectable:
            tip = next(o.position for o in a.rounded.additions if o.identity.name == case["tip"])
            options.append(
                (
                    a.rounded_sterics.sum_squared_overlap_angstrom2,
                    a.index,
                    family(dihedral(pts["N"], pts["CA"], pts["CB"], tip)),
                )
            )
    best = result.selected_index
    score = next(v for v, i, _ in options if i == best)
    allowed = [(v, i) for v, i, w in options if w == preferred and v <= score + 0.10]
    if count >= 5 and allowed:
        best = min(allowed)[1]
    save(
        folder / "prior/vote.json",
        dict(options=options, neighbors=neighbors, old=result.selected_index, new=best),
    )
    return best


def entry():
    from scripts import chemical_reconstruction_sidechain_only as side
    from scripts.reconstruct_missing_atoms import main

    side.sidechain_site = functools.partial(side.sidechain_site, research_selector=select)
    sys.exit(main())


def run(out):
    out.mkdir()
    overlay = out / "overlay"
    (overlay / "scripts").mkdir(parents=True)
    for sub in ("src", "tests", "docs"):
        (overlay / sub).symlink_to(ROOT / sub)
    (overlay / "scripts/reconstruct_missing_atoms.py").write_text(
        f"import sys\nsys.path.insert(0,{str(ROOT)!r})\nfrom scripts.probe_branch_anchor_vote import entry\nentry()\n"
    )
    donors = []
    files = list((ARCHIVE / "trp-packing-sources-01").glob("*.pdb"))
    files = [p for p in files if p.stem in {"1GCS", "2CPL", "1PFL", "1TTA", "1REI"}]
    files.extend(
        [
            ARCHIVE / "pose-alternatives-sources-01" / f"{i}.pdb"
            for i in ("1PYP", "1ALC", "1CRB", "1GKY")
        ]
    )
    files.append(ROOT / "tests/fixtures/protein_context/1TIM.pdb")
    save(out / "donor-sources.json", {str(p): sha(p.read_bytes()) for p in sorted(files)})
    for p in sorted(files):
        for _, res, x, pts in sites(p.read_bytes()):
            tip = "OG1" if res == "THR" else "CG1"
            if {tip, "CG2"} <= pts.keys():
                donors.append(
                    (p.stem, res, x, family(dihedral(pts["N"], pts["CA"], pts["CB"], pts[tip])))
                )
    save(out / "donors.json", donors)
    cases = []
    for c in json.loads((ROOT / "tmp/fixed-cb-release-check-01/plan.json").read_bytes()):
        src = Path(c["input"]).read_bytes()
        assert sha(src) == c["source_sha"]
        folder = out / c["label"]
        folder.mkdir()
        path = folder / "input.pdb"
        path.write_bytes(src)
        cases.append(c | dict(input=str(path), panel="replay"))
    fixture = ROOT / "tests/fixtures/protein_context"
    inputs = [
        fixture / "ncac_followup/1CSP.pdb",
        fixture / "independent_followup/2CI2.pdb",
        ARCHIVE / "phenyl-naming-sources-01/1UBI.pdb",
        fixture / "scoring_followup/1CRN.pdb",
    ]
    (out / "parents").mkdir()
    save(
        out / "registration.json",
        dict(
            inputs={p.stem: sha(p.read_bytes()) for p in inputs},
            per_type=4,
            overlap_margin=0.10,
            scales=[30, 30, 2, 2],
            neighbors=7,
            min_votes=5,
        ),
    )
    for p in inputs:
        try:
            path = baseline(
                dict(original=str(p), original_sha=sha(p.read_bytes())), out / "parents" / p.stem
            )
        except (ValueError, KeyError, OSError) as exc:
            save(out / "parents" / p.stem / "refused.json", dict(reason=str(exc)))
            continue
        raw = path.read_bytes()
        deposited = {key(l): l for l in records(p.read_bytes())}
        counts = Counter()
        for k, res, _, _ in sites(raw):
            if counts[res] >= 4:
                continue
            tip = "OG1" if res == "THR" else "CG1"
            tips = [l for l in records(raw) if key(l)[:3] == k and key(l)[3] in {tip, "CG2"}]
            if len(tips) != 2 or not all(deposited.get(key(l)) == l for l in tips):
                continue
            masked = remove_records(raw, {int(l[6:11]) for l in tips})
            assert list(inventory(masked).values()) == [sorted((tip, "CG2"))]
            label = f"{p.stem}-{res}-{k[0]}{k[1]}{k[2]}"
            folder = out / label
            folder.mkdir()
            inp = folder / "input.pdb"
            inp.write_bytes(masked)
            cases.append(
                dict(
                    label=label,
                    res=res,
                    site=k,
                    tip=tip,
                    input=str(inp),
                    original=str(p),
                    original_sha=sha(p.read_bytes()),
                    source_sha=sha(masked),
                    panel="transfer",
                )
            )
            counts[res] += 1
    for c in cases:
        save(Path(c["input"]).parent / "case.json", c)
    save(out / "plan.json", cases)
    jobs = [
        (c, a, overlay)
        for c in cases
        for a in (("prior",) if c["panel"] == "replay" else ("current", "prior", "legacy"))
    ]
    with ThreadPoolExecutor(5) as pool:
        list(pool.map(execute, jobs))
    rows = []
    for c, a, _ in jobs:
        row = assess(c, a) | dict(panel=c["panel"])
        inp = Path(c["input"])
        if row["published"]:
            before = {key(l): xyz(l) for l in records(inp.read_bytes())}
            after = {
                key(l): xyz(l)
                for l in records((inp.parent / a / "prepared.pdb").read_bytes())
                if l[76:78].strip() not in (b"H", b"D")
            }
            row["fixed_exact"] = after.keys() == before.keys() | {
                (*c["site"], n) for n in (c["tip"], "CG2")
            } and all(after[k] == v for k, v in before.items())
        rows.append(row)
    with (out / "scores.csv").open("x") as f:
        w = csv.DictWriter(
            f, fieldnames=dict.fromkeys(k for r in rows for k in r), lineterminator="\n"
        )
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    run(Path(sys.argv[1]).resolve())
