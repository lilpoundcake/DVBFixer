"""Frozen, paired public prepare comparisons on qualified whole-file parents."""

import csv
import json
import math
import os
import subprocess
import sys
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from openmm.app import ForceField, PDBFile
from scripts.chemical_reconstruction_geometry_comparison import audit, topology
from scripts.probe_prepared_branch_grid import remove_records
from scripts.probe_public_branch_panel import ROOT, key, records, save, sha, xyz

from dvbfixer.ffutils.dat import DatRecord

LONG = {
    "LYS": ("NZ", "CE NZ", "CG CD CE NZ"),
    "ARG": ("NH1", "NH1 NH2", "CG CD NE CZ NH1 NH2"),
    "GLN": ("NE2", "OE1 NE2", "CG CD OE1 NE2"),
    "GLU": ("OE1", "OE1 OE2", "CG CD OE1 OE2"),
    "MET": ("CE", "SD CE", "CG SD CE"),
}
RINGS = {
    "PHE": ("CZ", "CG CD1 CD2 CE1 CE2 CZ"),
    "TYR": ("CE1", "CG CD1 CD2 CE1 CE2 CZ OH"),
    "HIS": ("CE1", "CG ND1 CD2 CE1 NE2"),
    "TRP": ("NE1", "CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2"),
}
BRANCH = {
    "VAL": ("CG1", "CB CG1 CG2"),
    "THR": ("OG1", "CB OG1 CG2"),
    "ILE": ("CG2", "CB CG1 CG2 CD1"),
}
SWAP = {
    "VAL": [("CG1", "CG2")],
    "GLU": [("OE1", "OE2")],
    "ARG": [("NH1", "NH2")],
    "PHE": [("CD1", "CD2"), ("CE1", "CE2")],
    "TYR": [("CD1", "CD2"), ("CE1", "CE2")],
}


def groups(raw):
    result = defaultdict(dict)
    for l in records(raw):
        if l.startswith(b"ATOM"):
            result[key(l)[:3]][key(l)[3]] = l
    return result


def clean_mask(raw, chosen):
    ids = {int(l[6:11]) for l in records(raw) if key(l) in chosen}
    # SSBOND/LINK are residue keyed; retain these declarations. Remove only
    # deleted endpoints from CONECT, never discard an unrelated retained edge.
    lines = []
    for l in raw.splitlines(True):
        if l.startswith(b"CONECT"):
            nums = [int(l[i : i + 5]) for i in range(6, len(l.rstrip()), 5)]
            rest = [n for n in nums[1:] if n not in ids]
            if nums[0] in ids or not rest:
                continue
            if len(rest) != len(nums) - 1:
                l = b"CONECT" + b"".join(f"{n:5}".encode() for n in [nums[0], *rest]) + b"\n"
        lines.append(l)
    return remove_records(b"".join(lines), ids)


def declare(out, p, section, depth, masks, *, suffix="", flags=(), xml=(), edge=None, contact=None):
    raw = p.read_bytes()
    targets = {(*k, n) for k, names in masks.items() for n in names}
    gr = groups(raw)
    target_rows = [
        dict(site=k, res=gr[k]["CA"][17:20].decode(), names=sorted(names))
        for k, names in masks.items()
    ]
    masked = clean_mask(raw, targets)
    assert {key(l) for l in records(raw)} - {key(l) for l in records(masked)} == targets
    label = "-".join([section, p.parent.name, depth, *["".join(k) for k in masks]]) + suffix
    folder = out / label
    folder.mkdir()
    inp = folder / "input.pdb"
    inp.write_bytes(masked)
    return dict(
        label=label,
        section=section,
        depth=depth,
        input=str(inp),
        parent=str(p),
        source_sha=sha(masked),
        parent_sha=sha(raw),
        targets=target_rows,
        flags=list(flags),
        xml=list(xml),
        edge=edge,
        contact=contact,
    )


def collection(out):
    roots = [ROOT / "tmp/prepared-grid-03/parents", ROOT / "tmp/branch-anchor-vote-01/parents"]
    parents = sorted(p for r in roots for p in r.glob("*/parent.pdb"))
    eligible = {}
    for p in parents:
        raw = p.read_bytes()
        pre = json.loads(p.with_name("preflight.json").read_bytes())
        assert (
            sha(raw) == pre["parent_sha"]
            and pre["particles"]["current"] == pre["particles"]["legacy"]
        )
        rows = groups(raw)
        keys = list(rows)

        def candidate(i, k, rows=rows, pre=pre, keys=keys):
            g = rows[k]
            if str(k) in pre["completed_background"] or not all(
                not l[16:17].strip() and float(l[54:60]) == 1 for l in g.values()
            ):
                return False
            if not keys[i - 1][0] == k[0] == keys[i + 1][0]:
                return False
            return all(
                1 <= math.dist(xyz(a), xyz(b)) <= 1.8
                for a, b in ((rows[keys[i - 1]]["C"], g["N"]), (g["C"], rows[keys[i + 1]]["N"]))
            )

        eligible[p] = {k: rows[k] for i, k in enumerate(keys[1:-1], 1) if candidate(i, k)}
    cases = []
    for section, types, levels, count in (
        ("long", LONG, ("tip", "distal", "after-CB"), 5),
        ("ring", RINGS, ("partial", "whole"), 3),
        ("branch", BRANCH, ("one-tip", "including-CB"), 3),
    ):
        for res, masks in types.items():
            used = 0
            for p, sites in eligible.items():
                k = next(
                    (
                        k
                        for k, g in sites.items()
                        if g["CA"][17:20].decode() == res and set(masks[-1].split()) <= g.keys()
                    ),
                    None,
                )
                if k is None:
                    continue
                for level, names in zip(levels, masks, strict=True):
                    cases.append(
                        declare(
                            out,
                            p,
                            section,
                            level,
                            {k: names.split()},
                            flags=("--damaged-his-hip",) if res == "HIS" else (),
                        )
                    )
                used += 1
                if used == count:
                    break
            if used != count:
                raise ValueError(f"{res}: only {used} eligible distinct structures")
    for p in parents[:5]:
        sites = eligible[p]
        k = next(k for k, g in sites.items() if g["CA"][17:20] in (b"LYS", b"GLN", b"GLU"))
        for level, names in (
            ("O", ["O"]),
            ("C-O", ["C", "O"]),
            ("CA", ["CA"]),
            ("O-and-CG", ["O", "CG"]),
        ):
            cases.append(declare(out, p, "backbone", level, {k: names}))
        candidates = [
            (k, LONG[g["CA"][17:20].decode()][0])
            for k, g in sites.items()
            if g["CA"][17:20].decode() in LONG
        ]
        pair = next(
            (
                (k, n, j, m)
                for i, (k, n) in enumerate(candidates)
                for j, m in candidates[i + 1 :]
                if math.dist(xyz(sites[k][n]), xyz(sites[j][m])) <= 6
            ),
            None,
        )
        if pair:
            k, n, j, m = pair
            for level, masks in (
                ("first", {k: [n]}),
                ("second", {j: [m]}),
                ("both", {k: [n], j: [m]}),
            ):
                cases.append(declare(out, p, "neighbors", level, masks))
    return cases


def execute(job):
    c, arm = job
    inp = Path(c["input"])
    folder = inp.parent / arm
    folder.mkdir()
    path = folder / "prepared.pdb"
    cmd = [
        str(Path(sys.executable).with_name("dvbfixer")),
        "prepare",
        str(inp),
        "-o",
        str(path),
        "--backend",
        "legacy" if arm == "legacy" else "chemical-reconstruction",
        "--keep-water",
        "--atom-naming",
        "standard",
        "--ph",
        "7",
    ]
    if arm != "legacy":
        cmd += ["--clean-conect", "--observed-fragments", *c["flags"]]
    else:
        cmd += c.get("legacy_flags", [])
    with (folder / "run.log").open("w") as log:
        rc = subprocess.run(
            cmd,
            stdout=log,
            stderr=subprocess.STDOUT,
            env=os.environ | dict(DVBFIXER_RECONSTRUCTION_ROOT=str(ROOT)),
        ).returncode
    save(folder / "execution.json", dict(command=cmd, rc=rc))


def evaluate(c, arm):
    folder = Path(c["input"]).parent / arm
    path = folder / "prepared.pdb"
    row = dict(
        case=c["label"],
        section=c["section"],
        depth=c["depth"],
        arm=arm,
        source_sha=c["source_sha"],
        published=path.exists() and path.with_suffix(".dat").exists(),
    )
    if not row["published"]:
        row["reason"] = (folder / "run.log").read_text().strip().splitlines()[-1]
        return row
    source = Path(c["input"]).read_bytes()
    parent = Path(c["parent"]).read_bytes()
    assert sha(source) == c["source_sha"] and sha(parent) == c["parent_sha"]

    def coords(data, heavy=False):
        return {
            key(l): xyz(l)
            for l in records(data)
            if not heavy or l[76:78].strip() not in (b"H", b"D")
        }

    data = path.read_bytes()
    before, after, truth = coords(source), coords(data), coords(parent)
    bh, ah = coords(source, True), coords(data, True)
    targets = {(*t["site"], n) for t in c["targets"] for n in t["names"]}
    dat = DatRecord.load(path.with_suffix(".dat")).added_keys()
    row.update(
        restored=targets <= ah.keys(),
        targets_owned=targets <= dat,
        dat_exact=dat == after.keys() - before.keys(),
        fixed_heavy=all(ah.get(k) == v for k, v in bh.items()),
        fixed_all=all(after.get(k) == v for k, v in before.items()),
        exact_heavy=ah.keys() == bh.keys() | targets,
    )
    emitted = sorted(folder.glob("*.reconstruction-*/run/accepted/*.xml"))
    for profile, files in (("direct", emitted), ("shared", list(c["xml"]) or emitted)):
        if profile == "shared" and not c["xml"]:
            row["shared"] = row["direct"]
            continue
        try:
            ff = ForceField("amber19/protein.ff19SB.xml", "amber19/tip3p.xml", *map(str, files))
            row[profile] = ff.createSystem(PDBFile(str(path)).topology).getNumParticles()
        except Exception as exc:
            row[profile] = 0
            row[profile + "_error"] = str(exc)
    issues = []
    errors = []
    symmetric_sum = 0.0
    if row["restored"]:
        for t in c["targets"]:
            k = tuple(t["site"])
            names = t["names"]
            res = t["res"]
            state = "HIP" if res == "HIS" else res
            issues.extend(audit(str(path), res, state, k, {n: ah[(*k, n)] for n in names}))
            ds = [math.dist(ah[(*k, n)], truth[(*k, n)]) ** 2 for n in names]
            errors.extend(ds)
            remap = {a: b for x, y in SWAP.get(res, []) for a, b in ((x, y), (y, x))}
            if remap and remap.keys() <= set(names):
                symmetric_sum += min(
                    sum(ds),
                    sum(math.dist(ah[(*k, n)], truth[(*k, remap.get(n, n))]) ** 2 for n in names),
                )
            else:
                symmetric_sum += sum(ds)
        row.update(
            rmsd=math.sqrt(sum(errors) / len(errors)),
            sym_rmsd=math.sqrt(symmetric_sum / len(errors)),
            local=";".join(sorted(set(issues))),
        )
    if c["edge"]:
        a, b = map(tuple, c["edge"])
        row["edge_ok"] = b in topology(str(path))[2].get(a, set())
    if c["contact"]:
        a, b = map(tuple, c["contact"])
        if {a, b} <= ah.keys():
            row["contact_delta"] = abs(math.dist(ah[a], ah[b]) - math.dist(truth[a], truth[b]))
    row["pass"] = (
        all(
            row.get(v)
            for v in (
                "published",
                "shared",
                "restored",
                "fixed_all",
                "exact_heavy",
                "dat_exact",
                "targets_owned",
            )
        )
        and not issues
        and row.get("edge_ok", True)
    )
    topology.cache_clear()
    return row


def finish(out, cases):
    save(out / "plan.json", cases)
    jobs = [(c, a) for c in cases for a in ("chemical", "legacy")]
    with ThreadPoolExecutor(5) as pool:
        list(pool.map(execute, jobs))
    score(out, cases)


def score(out, cases):
    rows = [evaluate(c, a) for c in cases for a in ("chemical", "legacy")]
    with (out / "scores.csv").open("x") as f:
        w = csv.DictWriter(
            f, fieldnames=dict.fromkeys(k for r in rows for k in r), lineterminator="\n"
        )
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    out = Path(sys.argv[1]).resolve()
    if len(sys.argv) > 2 and sys.argv[2] == "score":
        score(out, json.loads((out / "plan.json").read_bytes()))
    else:
        out.mkdir()
        finish(out, collection(out))
