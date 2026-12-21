"""Retrospective Dec21 panel. Run freeze, then readback with the printed SHA256."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from Bio.PDB.SASA import ShrakeRupley

from scripts.probe_long_rotamer_availability import (
    SWAP,
    VDW_RADII_ANGSTROM,
    contact_terms,
    enumerate_poses,
    topology,
)

ROOT = Path("tmp/paired-dec21-01")
RULE = """Retrospective; prior aggregate coverage/packing known. All expanded audit passes.
Minimize (U-H-S, original 12-6 packing including water, zero-based enumerate_poses index).
H counts distinct generated N/O atoms with an inter-residue protein hydrogen bond.
McDonald & Thornton doi:10.1006/jmbi.1994.1334 adapted: DA<=3.9, HA<=2.5 A,
DHA, DAA' and HAA' >=90 degrees for every acceptor antecedent. Ideal 1 A virtual
H: planar bisector, planar NH2 or best azimuth on tetrahedral OH/NH3 cone per pair.
No joint H optimization. S counts distinct opposite ASP/GLU vs LYS/ARG sidechain
partners within 4 A N-O (Donald et al. doi:10.1002/prot.22927); additive even if H.
U counts generated polar N/O without H bond and SASA <0.1 A^2 (adapted from
doi:10.1002/pro.2187; heavy-only Shrake-Rupley 2048 points, probe 1.4 A, project
radii, no water). Salt alone does not satisfy. MET uses packing only.
Equal counts and tie breaks are our heuristic. Symmetry-minimized held-out RMSD
over generated atoms, no fit; compare pose zero, packing, polar and admitted oracle."""


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save(path, data):
    with path.open("x") as stream:
        json.dump(data, stream, sort_keys=True, indent=2, allow_nan=False)
        stream.write("\n")


def roles(res, atom):
    """Donor, acceptor, sidechain charge sign for the panel's protein atoms."""
    positive = (res == "ARG" and atom in {"NE", "NH1", "NH2"}) or (res, atom) == ("LYS", "NZ")
    negative = (res == "GLU" and atom in {"OE1", "OE2"}) or (res == "ASP" and atom in {"OD1", "OD2"})
    oh = atom in {"OG", "OG1", "OH"}
    donor = positive or oh or (atom == "N" and res != "PRO") or (res, atom) in {
        ("ASN", "ND2"), ("GLN", "NE2"), ("TRP", "NE1"), ("HIE", "NE2"), ("HID", "ND1"),
    }
    acceptor = atom.startswith("O") or (res, atom) in {("HIE", "ND1"), ("HID", "NE2")}
    return donor, acceptor, int(positive) - int(negative)


def unit(v):
    return v / np.linalg.norm(v)


def hydrogens(d, a, xyz, graph):
    origin = xyz[d]
    neighbors = sorted(graph[d])
    if len(neighbors) == 2:
        yield origin - unit(sum(unit(xyz[k] - origin) for k in neighbors))
        return
    base, = neighbors
    axis = unit(xyz[base] - origin)
    if d[-1] in {"NH1", "NH2", "NE2", "ND2"}:
        ref = xyz[min(graph[base] - {d})] - origin
        side = unit(ref - axis * (axis @ ref))
        for sign in (-1, 1):
            yield origin - axis / 2 + sign * math.sqrt(.75) * side
    else:
        ref = xyz[a] - origin
        perp = ref - axis * (axis @ ref)
        if np.linalg.norm(perp) < 1e-10:
            perp = np.cross(axis, np.eye(3)[np.argmin(abs(axis))])
        yield origin - axis / 3 + math.sqrt(8) / 3 * unit(perp)


def hbond(d, a, xyz, graph):
    da = xyz[d] - xyz[a]
    bases = [xyz[k] - xyz[a] for k in graph[a]]
    if not bases or np.linalg.norm(da) > 3.9 or any(da @ b > 0 for b in bases):
        return False
    for h in hydrogens(d, a, xyz, graph):
        ha = h - xyz[a]
        if np.linalg.norm(ha) <= 2.5 and (xyz[d] - h) @ ha >= 0 and all(ha @ b <= 0 for b in bases):
            return True
    return False


SPHERE = ShrakeRupley(n_points=2048)._sphere.astype(float)


def buried(i, coords, radii):
    delta = coords - coords[i]
    near = np.flatnonzero(np.linalg.norm(delta, axis=1) < radii + radii[i])
    surface = SPHERE * radii[i]
    for j in near:
        if j != i:
            surface = surface[np.linalg.norm(surface - delta[j], axis=1) >= radii[j]]
    return len(surface) * 4 * math.pi * radii[i]**2 / len(SPHERE) < .1


def rank(path, target):
    site = tuple(target["site"])
    fixed, elements, graph = topology(str(path))
    residues = {(s[21], s[22:26].strip(), s[26].strip()): s[17:20].strip()
                for s in path.read_text().splitlines() if s.startswith(("ATOM  ", "HETATM"))}
    protein = [k for k in fixed if residues[k[:3]] != "HOH"]
    role = {k: roles(residues[k[:3]], k[-1]) for k in protein}
    radii = {k: VDW_RADII_ANGSTROM[e] for k, e in elements.items()}
    solvent = np.array([radii[k] + 1.4 for k in protein])
    other = [k for k in fixed if k[:3] != site]
    env = np.array([fixed[k] for k in other])
    sizes = np.array([radii[k] for k in other])
    partners = [k for k in protein if k[:3] != site and any(role[k])]
    polar_env = np.array([fixed[k] for k in partners])
    xyz = {k: np.array(p) for k, p in fixed.items()}
    rows = []
    for index, (pose, ok) in enumerate(enumerate_poses(path, target, expand=True)):
        if not ok:
            continue
        mobile = [(*site, n) for n in sorted(pose)]
        for k in mobile:
            xyz[k] = np.array(pose[k[-1]])
        packing = sum(contact_terms((sizes + radii[k]) / np.linalg.norm(env - xyz[k], axis=1))[0]
                      for k in mobile)
        salts = set()
        H = U = 0
        for k in mobile:
            donor, acceptor, charge = role[k]
            if not (donor or acceptor):
                continue
            satisfied = False
            for j in np.flatnonzero(np.linalg.norm(polar_env - xyz[k], axis=1) <= 4):
                p = partners[j]
                pd, pa, pc = role[p]
                if charge * pc < 0:
                    salts.add(p[:3])
                if (donor and pa and hbond(k, p, xyz, graph)) or (acceptor and pd and hbond(p, k, xyz, graph)):
                    satisfied = True
            if satisfied:
                H += 1
            elif buried(protein.index(k), np.array([xyz[p] for p in protein]), solvent):
                U += 1
        rows.append(dict(index=index, H=H, U=U, S=len(salts), score=U-H-len(salts), packing=packing))
    return rows


def picks(rows):
    return {key: min(rows, key=lambda r: (r["score"] if key == "polar" else 0,
                                          r["packing"], r["index"]))["index"]
            for key in ("polar", "packing")}


def provenance():
    return {str(p): sha(p) for p in (ROOT / "plan.json", Path(__file__),
                                     Path("scripts/probe_long_rotamer_availability.py"),
                                     Path("scripts/chemical_reconstruction_geometry_comparison.py"),
                                     Path("scripts/chemical_reconstruction_trp_packing.py"),
                                     Path("scripts/probe_matched_coverage.py"))}


def freeze(out):
    out.mkdir()
    save(out / "rule.json", dict(rule=RULE, sha256=provenance()))
    choices = {}
    for case in json.loads((ROOT / "plan.json").read_bytes()):
        label = case["label"]
        target, = case["targets"]
        prepared = ROOT / label / "shared-heavy/prepared.pdb"
        path = out / (label + ".pdb")
        if sha(Path(case["input"])) != case["source_sha"] or case["depth"] != "after-CB":
            raise ValueError(label)
        path.write_bytes(b"".join(s for s in prepared.read_bytes().splitlines(True)
                                  if not (s.startswith((b"ATOM  ", b"HETATM")) and
                                          s[76:78].strip() in {b"H", b"D"})))
        rows = rank(path, target)
        table = out / (label + ".json")
        save(table, rows)
        choices[label] = dict(**picks(rows), source_sha=case["source_sha"], parent_sha=case["parent_sha"],
                              prepared_sha=sha(prepared), heavy_sha=sha(path), table_sha=sha(table))
    if len(choices) != 13:
        raise ValueError("incomplete panel")
    save(out / "choices.json", dict(rule_sha=sha(out / "rule.json"), cases=choices))
    print(sha(out / "choices.json"))


def rmsd(pose, truth, target):
    swap = {a: b for x, y in SWAP.get(target["res"], []) for a, b in ((x, y), (y, x))}
    return min(math.sqrt(sum(math.dist(pose[n], truth[(*target["site"], mapping.get(n, n))])**2
                             for n in sorted(pose)) / len(pose)) for mapping in ({}, swap))


def readback(out, pin):
    frozen = out / "choices.json"
    rule = out / "rule.json"
    if sha(frozen) != pin:
        raise ValueError("choices digest")
    manifest = json.loads(frozen.read_bytes())
    if sha(rule) != manifest["rule_sha"] or provenance() != json.loads(rule.read_bytes())["sha256"]:
        raise ValueError("rule digest")
    results = {}
    for case in json.loads((ROOT / "plan.json").read_bytes()):
        label = case["label"]
        pick = manifest["cases"][label]
        path = out / (label + ".pdb")
        table = out / (label + ".json")
        parent = Path(case["parent"])
        if (sha(path), sha(table), sha(parent)) != (pick["heavy_sha"], pick["table_sha"], pick["parent_sha"]):
            raise ValueError(label)
        target, = case["targets"]
        truth = topology(str(parent))[0]
        rows = json.loads(table.read_bytes())
        poses = list(enumerate_poses(path, target, expand=True))
        if [i for i, (_, ok) in enumerate(poses) if ok] != [r["index"] for r in rows]:
            raise ValueError("admission changed")
        values = [rmsd(p, truth, target) for p, _ in poses]
        results[label] = dict(zero=values[0], packing=values[pick["packing"]], polar=values[pick["polar"]],
                              oracle=min(values[r["index"]] for r in rows), passed=len(rows), total=len(values),
                              selected=next(r for r in rows if r["index"] == pick["polar"]))
    summary = {}
    for name in ("zero", "packing", "polar", "oracle"):
        vals = [r[name] for r in results.values()]
        summary[name] = dict(mean=float(np.mean(vals)), median=float(np.median(vals)),
                             within_one=sum(v <= 1 for v in vals),
                             polar_better=sum(r["polar"] < r[name] for r in results.values()),
                             ties=sum(r["polar"] == r[name] for r in results.values()))
    save(out / "readback.json", dict(retrospective=True, choices_sha=pin, cases=results, summary=summary))
    print(summary)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--readback", metavar="CHOICES_SHA256")
    args = parser.parse_args()
    if args.readback:
        readback(args.out, args.readback)
    else:
        freeze(args.out)
