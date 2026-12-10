"""Private paired full-file prepare experiment. Worker never receives reference coordinates."""

import csv
import functools
import json
import math
import os
import subprocess
import sys
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


def save(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False))


def worker(folder):
    import pyrosetta as py
    from scripts.research_rosetta_fixed_scoring import physical_snapshot, pose_edges

    if "1a56185c2592611dec4c9c75ddc9468cd2227c1f" not in py.version():
        raise ValueError("unexpected Rosetta revision")
    py.init(
        "-ignore_waters false -ignore_unrecognized_res false -packing:pack_missing_sidechains false "
        "-packing:no_optH true -constant_seed -jran 7 -mute all"
    )
    sf = py.create_score_function("ref2015")
    scores = {}
    fingerprint = None
    for path in sorted(folder.glob("candidate-*.pdb")):
        graph = json.loads(path.with_suffix(".json").read_text())
        pose = py.pose_from_pdb(str(path))
        atoms, _ = physical_snapshot(pose)
        expected = graph["coords"]

        def atomkey(chain, number, ic, atom):
            return ":".join([chain.strip(), str(number), ic.strip(), atom])

        actual = {}
        extras = []
        for a in atoms:
            k = atomkey(a["chain"], a["resid"], a["icode"], a["atom"])
            if k not in expected and a["atom"] == "OXT":
                i = pose.pdb_info().pdb2pose(a["chain"], a["resid"], a["icode"])
                if i and pose.residue(i).is_upper_terminus():
                    extras.append(k)
                    continue
            actual[k] = a["xyz"]
        if actual != expected:
            raise ValueError(
                f"import inventory/coordinate mismatch: missing={sorted(expected.keys() - actual.keys())[:5]}, "
                f"extra={sorted(actual.keys() - expected.keys())[:5]}, moved={sum(actual[k] != expected[k] for k in actual.keys() & expected.keys())}"
            )
        external, internal = pose_edges(pose, tuple(graph["target"]))
        bonds = sorted(sorted(atomkey(*a[:3], a[-1]) for a in edge) for edge in external + internal)
        if bonds != graph["bonds"]:
            raise ValueError("Rosetta changed external links or target bonds")
        types = [pose.residue(i).name() for i in range(1, pose.size() + 1)]
        if fingerprint is not None and (types, extras) != fingerprint:
            raise ValueError("chemical state differs among candidates")
        fingerprint = types, extras
        energy = sf(pose)
        if not math.isfinite(energy) or physical_snapshot(pose)[0] != atoms:
            raise ValueError("invalid or coordinate-changing score")
        scores[int(path.stem.split("-")[1])] = energy
    save(folder / "energies.json", scores)


def select(request, result, identity, name, mask):
    from openmm.app import PDBFile
    from scripts.probe_public_branch_panel import key, records, xyz

    case = json.loads(Path(os.environ["BRANCH_CASE"]).read_bytes())
    site = identity.chain_id, identity.sequence_number, identity.insertion_code
    if tuple(case["site"]) != site:
        return result.selected_index
    if set(mask) != {case["tip"], "CG2"}:
        raise ValueError("unexpected target mask")
    folder = Path(case["input"]).parent / os.environ["BRANCH_ARM"]
    source = Path(case["input"]).read_bytes()
    obs = records(source)
    template = next(l for l in obs if key(l) == (*site, "CB"))
    serial = max(int(l[6:11]) for l in obs)
    pool = {}
    for attempt in result.attempts:
        if not attempt.selectable:
            continue
        lines = []
        coords = {}
        for i, addition in enumerate(attempt.rounded.additions, 1):
            n = addition.identity.name
            coords[n] = addition.position
            lines.append(
                template[:6]
                + f"{serial + i:5}  {n:<3}".encode()
                + template[16:30]
                + "".join(f"{p:8.3f}" for p in addition.position).encode()
                + template[54:76]
                + f"{n[0]:>2}  \n".encode()
            )
        pdb = source.replace(template, template + b"".join(lines), 1)
        path = folder / f"candidate-{attempt.index}.pdb"
        path.write_bytes(pdb)
        res = PDBFile(str(path))

        def pdbkey(a):
            r = a.residue
            return r.chain.id.strip(), r.id, r.insertionCode.strip(), a.name

        bonds = []
        for a, b in res.topology.bonds():
            ka, kb = pdbkey(a), pdbkey(b)
            if ka[:3] != kb[:3] or ka[:3] == site:
                bonds.append(sorted((":".join(ka), ":".join(kb))))
        save(
            path.with_suffix(".json"),
            dict(
                coords={":".join(key(l)): xyz(l) for l in records(pdb)},
                bonds=sorted(bonds),
                target=[site[0] or " ", int(site[1]), site[2] or " ", name],
            ),
        )
        pool[attempt.index] = coords
    save(folder / "pool.json", dict(base=result.selected_index, candidates=pool))
    if os.environ["BRANCH_ARM"] == "axis":
        return result.selected_index
    with (folder / "scoring.log").open("w") as log:
        subprocess.run(
            [os.environ["REF_PY"], "-m", "scripts.probe_ref2015_public_grid", "worker", folder],
            cwd=Path(__file__).resolve().parents[1],
            stdout=log,
            stderr=subprocess.STDOUT,
            check=True,
        )
    scores = json.loads((folder / "energies.json").read_bytes())
    winner = min(pool, key=lambda i: (scores[str(i)], i != result.selected_index, i))
    save(folder / "selection.json", dict(selected=winner, base=result.selected_index))
    return winner


def entry():
    from scripts import chemical_reconstruction_sidechain_only as side
    from scripts.reconstruct_missing_atoms import main

    case = json.loads(Path(os.environ["BRANCH_CASE"]).read_bytes())
    side.sidechain_site = functools.partial(
        side.sidechain_site, research_axis_site=tuple(case["site"]), research_selector=select
    )
    sys.exit(main())


def run(out):
    from scripts.probe_public_branch_panel import (
        ARCHIVE,
        ROOT,
        assess,
        execute,
        key,
        records,
        sha,
        xyz,
    )

    out.mkdir()
    overlay = out / "overlay"
    (overlay / "scripts").mkdir(parents=True)
    for sub in ("src", "tests", "docs"):
        (overlay / sub).symlink_to(ROOT / sub)
    (overlay / "scripts/reconstruct_missing_atoms.py").write_text(
        f"import sys\nsys.path.insert(0,{str(ROOT)!r})\nfrom scripts.probe_ref2015_public_grid import entry\nentry()\n"
    )
    cases = []
    for pdb_id in ("1IGD", "1FNA", "1SHG", "1ROP", "1RIS", "2RN2", "1KTE", "1ACF"):
        if pdb_id in ("1KTE", "1ACF"):
            path = ROOT / "tmp/public-branch-supplement" / f"{pdb_id}.pdb"
        else:
            sub = (
                "trp-independent-sources"
                if pdb_id in ("1IGD", "1FNA", "1SHG")
                else "phenyl-naming-sources-01"
            )
            path = ARCHIVE / sub / f"{pdb_id}.pdb"
        raw = path.read_bytes()
        groups = defaultdict(list)
        for l in records(raw):
            if l.startswith(b"ATOM"):
                groups[key(l)[:3]].append(l)
        sites = list(groups)
        for res, tip in (("THR", "OG1"), ("VAL", "CG1")):
            count = 0
            for i, site in enumerate(sites[1:-1], 1):
                group = groups[site]
                if group[0][17:20].decode() != res or not all(
                    not l[16:17].strip() and float(l[54:60]) == 1 for l in group
                ):
                    continue
                pts = {key(l)[3]: xyz(l) for l in group}
                if (
                    not {"N", "CA", "C", "O", "CB", tip, "CG2"} <= pts.keys()
                    or not sites[i - 1][0] == site[0] == sites[i + 1][0]
                ):
                    continue
                pre = {key(l)[3]: xyz(l) for l in groups[sites[i - 1]]}
                post = {key(l)[3]: xyz(l) for l in groups[sites[i + 1]]}
                if (
                    "C" not in pre
                    or "N" not in post
                    or not all(
                        1 <= d <= 1.8
                        for d in (math.dist(pre["C"], pts["N"]), math.dist(pts["C"], post["N"]))
                    )
                ):
                    continue
                count += 1
                if count > 4:
                    break
                label = f"{pdb_id}-{res}-{site[0]}{site[1]}{site[2]}"
                folder = out / label
                folder.mkdir()
                inp = folder / "input.pdb"
                masked = b"".join(
                    l
                    for l in raw.splitlines(True)
                    if not (
                        l.startswith((b"ATOM  ", b"ANISOU"))
                        and key(l)[:3] == site
                        and key(l)[3] in {tip, "CG2"}
                    )
                )
                inp.write_bytes(masked)
                case = dict(
                    label=label,
                    res=res,
                    tip=tip,
                    site=site,
                    original=str(path),
                    input=str(inp),
                    original_sha=sha(raw),
                    source_sha=sha(masked),
                    replay=pdb_id in ("2RN2", "1KTE", "1ACF") and count <= 3,
                )
                cases.append(case)
                save(folder / "case.json", case)
    save(out / "plan.json", cases)
    arms = ("axis", "axis-prior", "legacy", "current")
    with ThreadPoolExecutor(5) as pool:
        list(pool.map(execute, [(c, a, overlay) for c in cases for a in arms]))
    rows = [assess(c, a) | dict(replay=c["replay"]) for c in cases for a in arms]
    with (out / "scores.csv").open("x") as f:
        w = csv.DictWriter(f, fieldnames=dict.fromkeys(k for r in rows for k in r))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    (worker if sys.argv[1] == "worker" else run)(Path(sys.argv[2]).resolve())
