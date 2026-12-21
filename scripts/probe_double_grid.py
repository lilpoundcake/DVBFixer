"""Private double after-CB holdout: freeze, prepare, propose independently, audit."""

import csv
import itertools
import json
import math
import sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source
from dvbfixer.chemical_reconstruction.source_preparation import prepare_source
from dvbfixer.diagnose.geometry import VDW_RADII_ANGSTROM
from dvbfixer.ffutils.dat import DatRecord
from dvbfixer.pdb_component_reconstruction import _component_ref
from scripts.chemical_reconstruction_backbone_file import insert_atoms, repair_sidechain
from scripts.chemical_reconstruction_geometry_comparison import audit, topology
from scripts.probe_crystal_colony import choose
from scripts.probe_long_rotamer_availability import enumerate_poses
from scripts.probe_matched_coverage import declare, evaluate
from scripts.probe_matched_coverage import execute as legacy
from scripts.probe_public_branch_panel import key, records, sha, xyz
from scripts.probe_shared_heavy_panel import execute
from scripts.readback_matched_coverage import readback
from scripts.summarize_long_pairs import summarize


def nearest(raw, targets):
    sites = {tuple(t["site"]): t for t in targets}
    cb = {key(l)[:3]: xyz(l) for l in records(raw) if key(l)[3] == "CB" and key(l)[:3] in sites}
    if len(sites) != 5 or sites.keys() != cb.keys():
        raise ValueError("expected five distinct sites with CB")
    distance, a, b = min(
        (math.dist(cb[a], cb[b]), a, b) for a, b in itertools.combinations(sorted(sites), 2)
    )
    return distance, [sites[a], sites[b]]


def freeze(panel, out):
    out.mkdir()
    groups = defaultdict(list)
    for c in json.loads((panel / "plan.json").read_bytes()):
        (target,) = c["targets"]
        if c["depth"] != "after-CB":
            raise ValueError("unexpected mask")
        groups[Path(c["parent"]), c["parent_sha"]].append(target)
    if len(groups) != 8:
        raise ValueError("expected eight parents")
    cases = []
    for (parent, digest), targets in sorted(groups.items()):
        raw = parent.read_bytes()
        if sha(raw) != digest or len(targets) != 5:
            raise ValueError("panel changed")
        distance, pair = nearest(raw, targets)
        masks = {tuple(t["site"]): t["names"] for t in pair}
        case = declare(out, parent, "double", "after-CB", masks)
        case.update(cb_A=distance, candidates=targets)
        cases.append(case)
    (out / "plan.json").write_text(json.dumps(cases, indent=2))
    with ThreadPoolExecutor(4) as pool:
        jobs = [
            pool.submit(fn, arg)
            for c in cases
            for fn, arg in ((execute, c), (legacy, (c, "legacy")))
        ]
        for job in jobs:
            job.result()


def group_for(atoms, t):
    return [
        a for a in atoms if (a.chain_id, a.sequence_number, a.insertion_code) == tuple(t["site"])
    ]


def propose(source, target, folder):
    folder.mkdir()
    lines, atoms = _parse_source(source)
    group = group_for(atoms, target)
    name = target["res"]
    info = dict(site=target["site"], source_sha=sha(source))
    try:
        _, additions = repair_sidechain(
            source,
            folder,
            prepare_source(source),
            _component_ref(group[0]),
            name,
            name,
            target["names"],
            info,
        )
    except ValueError as exc:
        return dict(info, refusal=str(exc))
    seed = folder / "seed.pdb"
    seed.write_bytes(
        insert_atoms(lines, atoms, group, {o.identity.name: o.position for o in additions})
    )
    eligible = {i: p for i, (p, ok) in enumerate(enumerate_poses(seed, target, expand=True)) if ok}
    if not eligible:
        return dict(info, refusal="empty eligible grid")
    plain, crystal, clear = choose(source, target, list(eligible.values()))
    info.update(eligible=len(eligible), image_clear=clear)
    for method, rank in (("support", plain), ("crystal", crystal)):
        if rank is not None:
            i = list(eligible)[rank]
            info[method] = dict(index=i, pose=eligible[i])
    return info


def assemble(source, targets, poses, folder):
    folder.mkdir()
    dat = DatRecord(description="Independent double-grid heavy selections")
    for t, pose in zip(targets, poses, strict=True):
        lines, atoms = _parse_source(source)
        site = tuple(t["site"])
        if set(pose) != set(t["names"]) or any(
            key(l) in {(*site, n) for n in pose} for l in records(source)
        ):
            raise ValueError("mask overlaps observations or differs from declared atoms")
        source = insert_atoms(lines, atoms, group_for(atoms, t), dict(sorted(pose.items())))
        for n in sorted(pose):
            dat.added_atoms.append(
                dict(
                    chain=site[0],
                    resid=site[1],
                    icode=site[2],
                    atom=n,
                    resname=t["res"],
                    element=n[0],
                )
            )
    path = folder / "input.pdb"
    path.write_bytes(source)
    dat.save(path.with_suffix(".dat"), verbose=False)
    issues = []
    for t, pose in zip(targets, poses, strict=True):
        issues.extend(audit(str(path), t["res"], t["res"], tuple(t["site"]), pose))
    return path, sorted(set(issues))


def grid(out):
    cases = json.loads((out / "plan.json").read_bytes())
    with ProcessPoolExecutor(4) as pool:
        jobs = {}
        for c in cases:
            inp = Path(c["input"])
            source = inp.read_bytes()
            if sha(source) != c["source_sha"]:
                raise ValueError("mask changed")
            jobs[c["label"]] = [
                pool.submit(propose, source, t, inp.parent / f"site-{i}")
                for i, t in enumerate(c["targets"])
            ]
        picks = {label: [f.result() for f in fs] for label, fs in jobs.items()}
    (out / "blind.json").write_text(json.dumps(picks, indent=2))
    tasks = []
    assembly = {}
    for c in cases:
        label = c["label"]
        inp = Path(c["input"])
        pair = picks[label]
        seen = {}
        assembly[label] = {}
        for method in ("crystal", "support"):
            if not all(method in p for p in pair):
                assembly[label][method] = dict(refusal="no independent pair")
                continue
            indices = tuple(p[method]["index"] for p in pair)
            if indices not in seen:
                source = inp.read_bytes()
                if sha(source) != c["source_sha"]:
                    raise ValueError("mask changed")
                path, issues = assemble(
                    source, c["targets"], [p[method]["pose"] for p in pair], inp.parent / method
                )
                seen[indices] = dict(folder=method, heavy=issues)
                (path.parent / "masked.pdb").write_bytes(source)
                if not issues:
                    tasks.append(dict(input=str(path), targets=c["targets"]))
            assembly[label][method] = seen[indices]
    (out / "assembly.json").write_text(json.dumps(assembly, indent=2))
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(execute, tasks))


def cross_contacts(path, targets):
    """Include H-H and H-observed contacts across the two sites involving a new tail."""
    coords, elements, graph = topology(str(path))
    tails = {(*t["site"], n) for t in targets for n in t["names"]}
    tails |= {v for k in tails for v in graph[k] if elements[v] == "H"}
    left, right = [[k for k in coords if k[:3] == tuple(t["site"])] for t in targets]
    return [
        (a, b)
        for a, b in itertools.product(left, right)
        if (a in tails or b in tails)
        and math.dist(coords[a], coords[b])
        <= VDW_RADII_ANGSTROM[elements[a]] + VDW_RADII_ANGSTROM[elements[b]] - 0.9
    ]


def verify(c, method, selection=None):
    arm = method if selection is None else "shared-heavy"
    if selection is not None:
        if selection.get("refusal") or selection["heavy"]:
            return dict(
                case=c["label"],
                method=method,
                source_sha=c["source_sha"],
                parent_sha=c["parent_sha"],
                published="False",
                reason=str(selection),
            )
        masked = Path(c["input"]).parent / selection["folder"] / "masked.pdb"
        c = dict(c, input=str(masked))
    path = Path(c["input"]).parent / arm / "prepared.pdb"
    row = {k: str(v) for k, v in evaluate(c, arm).items()}
    readback(c, row)
    row.update(method=method, path=str(path), cb_A=c["cb_A"])
    if row["published"] == "True":
        saved = path.read_bytes()
        coords = {key(l): xyz(l) for l in records(saved)}
        fixed = selection is None or all(
            coords.get(key(l)) == xyz(l)
            for l in records((path.parent.parent / "input.pdb").read_bytes())
        )
        contacts = cross_contacts(path, c["targets"])
        row.update(
            pdb_sha=sha(saved),
            dat_sha=sha(path.with_suffix(".dat").read_bytes()),
            staged_fixed=fixed,
            cross_contacts=contacts,
        )
        row["pass"] = row["pass"] and fixed and not contacts
    return {k: str(v) for k, v in row.items()}


def score(out):
    cases = json.loads((out / "plan.json").read_bytes())
    assembly = json.loads((out / "assembly.json").read_bytes())
    results = {
        m: [verify(c, m, assembly[c["label"]].get(m)) for c in cases]
        for m in ("shared-heavy", "legacy", "crystal", "support")
    }
    rows = sum(results.values(), [])
    with (out / "verified.csv").open("x") as f:
        w = csv.DictWriter(f, fieldnames=dict.fromkeys(k for r in rows for k in r))
        w.writeheader()
        w.writerows(rows)
    stats = {}
    for a, b in itertools.combinations(results, 2):
        counts = summarize(list(zip(results[a], results[b], strict=True)))
        first, second = counts.pop("shared-heavy"), counts.pop("legacy")
        for field in ("both_intact", "both_passed"):
            block = counts[field]
            block["first_closer"] = block.pop("shared_closer")
        stats[f"{a} vs {b}"] = {a: first, b: second, **counts}
    (out / "summary.json").write_text(json.dumps(stats, indent=2))


if __name__ == "__main__":
    {"freeze": freeze, "grid": grid, "score": score}[sys.argv[1]](
        *(Path(p).resolve() for p in sys.argv[2:])
    )
