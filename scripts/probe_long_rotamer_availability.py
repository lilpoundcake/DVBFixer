"""Retrospective heavy-only candidate availability on frozen after-CB masks."""
import argparse
import csv
import itertools
import json
import math
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

from dvbfixer.diagnose.geometry import VDW_RADII_ANGSTROM
from dvbfixer.ffutils.dat import DatRecord
from scripts.chemical_reconstruction_geometry_comparison import audit, topology
from scripts.chemical_reconstruction_trp_packing import contact_terms
from scripts.probe_matched_coverage import SWAP


def torsion_grid(count, expand):
    for base in itertools.product((0, -120, 120), repeat=count):
        yield base
        if expand:
            for axis in range(count):
                for offset in (-30, 30):
                    yield (*base[:axis], base[axis] + offset, *base[axis + 1:])


def rotation_pieces(target, graph, mobile):
    site = tuple(target["site"])
    tail = {
        "ARG": ("CG", "CD", "NE"), "LYS": ("CG", "CD", "CE"),
        "MET": ("CG", "SD"), "GLU": ("CG", "CD"), "GLN": ("CG", "CD"),
    }[target["res"]]
    axes = ["CA", "CB", *tail]
    pieces = []
    for left, right in zip(axes, axes[1:]):
        a, b = (*site, left), (*site, right)
        reached, pending = {a, b}, [b]
        while pending:
            more = graph[pending.pop()] - reached
            reached.update(more)
            pending.extend(more)
        moved = reached - {a, b}
        if not moved or not moved <= mobile:
            raise ValueError(f"{site}: torsion would move observed atoms")
        pieces.append((a, b, moved))
    return pieces


def rotated_points(path, target, *, expand=False):
    site = tuple(target["site"])
    xyz, _, graph = topology(str(path))
    mobile = {(*site, n) for n in target["names"]}
    pieces = rotation_pieces(target, graph, mobile)
    for angles in torsion_grid(len(pieces), expand):
        pose = dict(xyz)
        for deg, (a, b, moved) in zip(angles, pieces, strict=True):
            if deg:
                origin = np.asarray(pose[b])
                axis = origin - pose[a]
                rotation = Rotation.from_rotvec(math.radians(deg) * axis / np.linalg.norm(axis))
                for k in moved:
                    pose[k] = origin + rotation.apply(pose[k] - origin)
        yield angles, {k[-1]: tuple(pose[k]) for k in mobile}


def enumerate_poses(path, target, *, expand=False):
    site = tuple(target["site"])
    for _, raw in rotated_points(path, target, expand=expand):
        points = {n: tuple(np.round(p, 3)) for n, p in raw.items()}
        yield points, not audit(str(path), target["res"], target["res"], site, points)


def main(folder, output, *, expand=False):
    output.mkdir()
    rows = []
    for case in json.loads((folder / "plan.json").read_bytes()):
        if case["depth"] != "after-CB":
            continue
        target, = case["targets"]
        structure = folder / case["label"] / "shared-heavy/prepared.pdb"
        path = output / (case["label"] + ".pdb")
        path.write_bytes(b"".join(l for l in structure.read_bytes().splitlines(True)
                                  if not (l.startswith((b"ATOM  ", b"HETATM")) and
                                          l[76:78].strip() in {b"H", b"D"})))
        poses = list(enumerate_poses(path, target, expand=expand))
        # A prospective ranking control: inter-residue heavy-atom 12-6 well,
        # identical depths, no reference geometry or learned rotamer tables.
        xyz, elements, _ = topology(str(path))
        site = tuple(target["site"])
        neighbors = [k for k in xyz if k[:3] != site]
        environment = np.asarray([xyz[k] for k in neighbors])
        sizes = np.asarray([VDW_RADII_ANGSTROM[elements[k]] for k in neighbors])
        ranks = []
        for i, (pose, ok) in enumerate(poses):
            if ok:
                energy = 0.
                for n, point in pose.items():
                    distances = np.linalg.norm(environment - point, axis=1)
                    radii = sizes + VDW_RADII_ANGSTROM[elements[(*site, n)]]
                    energy += contact_terms(radii / distances)[0]
                ranks.append((energy, i))
        best = min(ranks)[1] if ranks else None
        if best is not None:
            from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source
            from scripts.chemical_reconstruction_backbone_file import insert_atoms

            folder_out = output / case["label"]
            folder_out.mkdir()
            lines, atoms = _parse_source(Path(case["input"]).read_bytes())
            group = [a for a in atoms if (a.chain_id, a.sequence_number, a.insertion_code) == site]
            proposal = poses[best][0]
            (folder_out / "input.pdb").write_bytes(insert_atoms(lines, atoms, group, proposal))
            ownership = DatRecord(description="Private packing trial: masked heavy atoms only")
            for name in sorted(proposal):
                ownership.added_atoms.append(dict(chain=site[0], resid=site[1], icode=site[2],
                                                  atom=name, resname=target["res"], element=elements[(*site,name)]))
            ownership.save(folder_out / "input.dat", verbose=False)
        # Load the held-out parent only after the entire set and admission are frozen.
        truth = topology(case["parent"])[0]
        site = tuple(target["site"])
        swap = {a: b for x, y in SWAP.get(target["res"], []) for a, b in ((x, y), (y, x))}
        scores = [min(math.sqrt(sum(math.dist(p, truth[(*site, mapping.get(n, n))])**2
                                    for n, p in pose.items()) / len(pose)) for mapping in ({}, swap))
                  for pose, _ in poses]
        feasible = [s for s, (_, valid) in zip(scores, poses, strict=True) if valid]
        rows.append(dict(case=case["label"], source_sha=case["source_sha"], poses=len(poses),
                         passed_heavy=len(feasible), selected=scores[0], oracle=min(scores),
                         oracle_heavy=min(feasible, default=None),
                         packing=scores[best] if best is not None else None))
    with (output / "availability.csv").open("x") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--single-axis-offsets", action="store_true",
                        help="Also try +/-30 degrees about one missing-sidechain torsion at a time.")
    args = parser.parse_args()
    main(args.folder, args.output, expand=args.single_axis_offsets)
