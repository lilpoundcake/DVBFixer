"""Private, site-only H geometry screen for prepared internal ARG and GLN."""

import math
import xml.etree.ElementTree as ET
from collections import Counter
from functools import cache
from itertools import combinations, groupby
from pathlib import Path

import numpy as np
import openmm.app as app

from dvbfixer.chemical_reconstruction.measurement import angle_degrees
from scripts.chemical_reconstruction_geometry_comparison import authority
from scripts.probe_public_branch_panel import key, xyz

_PLANES = {"ARG": ("CZ", "NE", "NH1", "NH2"), "GLN": ("CD", "CG", "OE1", "NE2")}


@cache
def _parameters():
    """Read equilibrium values in Å and degrees without typing the surrounding complex."""
    tree = ET.parse(Path(app.__file__).parent / "data/amber14/protein.ff14SB.xml")
    lengths, angles = {}, {}
    for tag, count, table, field, scale in (
        ("Bond", 2, lengths, "length", 10),
        ("Angle", 3, angles, "angle", 180 / math.pi),
    ):
        for node in tree.findall(f"Harmonic{tag}Force/{tag}"):
            types = tuple(node.attrib[f"type{i + 1}"] for i in range(count))
            table[types] = table[types[::-1]] = float(node.attrib[field]) * scale
    return tree, lengths, angles


def _local_records(lines, site):
    # Preserve file order and TER boundaries, including for insertion-coded sites.
    records = [line for line in lines if line.startswith((b"ATOM  ", b"HETATM", b"TER"))]
    groups = [
        (identity, list(rows))
        for identity, rows in groupby(
            records, lambda line: None if line.startswith(b"TER") else key(line)[:3]
        )
    ]
    hits = [i for i, (identity, _) in enumerate(groups) if identity == site]
    if len(hits) != 1 or not 0 < hits[0] < len(groups) - 1:
        raise ValueError("expected one internal target")
    i = hits[0]
    rows = groups[i][1]
    names = {line[17:20].decode() for line in rows}
    if len(names) != 1 or not names <= _PLANES.keys():
        raise ValueError("expected ARG or GLN")
    atoms = {key(line)[-1]: line for line in rows}
    if len(atoms) != len(rows):
        raise ValueError("duplicate target atom")
    for index, label in ((i - 1, "-C"), (i + 1, "+N")):
        neighbor, block = groups[index]
        if not neighbor or neighbor[0] != site[0]:
            raise ValueError("expected internal peptide")
        matches = [line for line in block if key(line)[-1] == label[1]]
        if len(matches) != 1:
            raise ValueError("missing or ambiguous peptide neighbor")
        atoms[label] = matches[0]
    return (
        names.pop(),
        atoms,
        Counter(line[6:11].strip() for line in records if not line.startswith(b"TER")),
    )


def _check_links(lines, atoms, counts, edges):
    serials = {line[6:11].strip(): label for label, line in atoms.items()}
    if len(serials) != len(atoms) or b"" in serials:
        raise ValueError("ambiguous local serial")
    target = {s for s, label in serials.items() if label not in ("-C", "+N")}
    for line in lines:
        if line.startswith(b"LINK  "):
            if any(key(line[offset:])[:3] == key(atoms["N"])[:3] for offset in (0, 30)):
                raise ValueError("unsupported target LINK")
        if not line.startswith(b"CONECT"):
            continue
        source = line[6:11].strip()
        for i in range(11, 31, 5):
            other = line[i : i + 5].strip()
            if other and (source in target or other in target):
                if counts[source] != 1 or counts[other] != 1:
                    raise ValueError("ambiguous target CONECT")
                if frozenset((serials.get(source), serials.get(other))) not in edges:
                    raise ValueError("unexpected target CONECT")


def audit(path: Path, site: tuple[str, str, str]) -> dict:
    """Audit a standard-named internal residue. Invalid graphs raise ValueError.

    Infer bonds from the declared peptide and verify ff14SB and explicit connectivity.
    Only the immediately flanking peptide C and N contribute external coordinates.
    """
    lines = path.read_bytes().splitlines()
    name, atoms, counts = _local_records(lines, site)
    graph = authority(name, name, *site).state.graph
    elements = {a.name: a.element for a in graph.atoms} | {"-C": "C", "+N": "N"}
    if atoms.keys() != elements.keys() or any(
        line[16:17] != b" " or line[76:78].strip().decode() != elements[a]
        for a, line in atoms.items()
    ):
        raise ValueError("target inventory, altloc or element mismatch")
    tree, lengths, angles = _parameters()
    template = tree.find(f"Residues/Residue[@name='{name}']")
    types = {a.attrib["name"]: a.attrib["type"] for a in template.findall("Atom")}
    edges = {frozenset((b.atom1, b.atom2)) for b in graph.bonds}
    if edges != {
        frozenset((b.attrib["atomName1"], b.attrib["atomName2"])) for b in template.findall("Bond")
    } or types.keys() != elements.keys() - {"-C", "+N"}:
        raise ValueError("ff14SB and declared peptide graph disagree")
    types.update({"-C": types["C"], "+N": types["N"]})
    edges.update((frozenset(("-C", "N")), frozenset(("C", "+N"))))
    _check_links(lines, atoms, counts, edges)
    points = {a: xyz(line) for a, line in atoms.items()}
    if not np.isfinite(list(points.values())).all():
        raise ValueError("nonfinite site coordinates")
    adj = {a: set() for a in atoms}
    for a, b in edges:
        d = math.dist(points[a], points[b])
        if d == 0 or ({a, b} & {"-C", "+N"} and not 1.0 <= d <= 1.7):
            raise ValueError("degenerate bond or broken peptide")
        adj[a].add(b)
        adj[b].add(a)

    bonds, bends, side_h = [], [], []
    for center, neighbors in adj.items():
        if elements[center] == "H":
            (parent,) = neighbors
            d = math.dist(points[center], points[parent])
            bonds.append((abs(d - lengths[types[parent], types[center]]), center, d))
            if parent in _PLANES[name] and elements[parent] == "N":
                side_h.append(center)
        for a, b in combinations(sorted(neighbors), 2):
            if "H" not in (elements[a], elements[b]):
                continue
            theta = angle_degrees(points[a], points[center], points[b])
            ref = angles[types[a], types[center], types[b]]
            triplet = f"{a.lstrip('-')}-{center}-{b.lstrip('-')}"
            bends.append((abs(theta - ref), center, theta, triplet, ref))

    heavy = np.array([points[a] for a in _PLANES[name]])
    origin = heavy.mean(axis=0)
    _, singular, axes = np.linalg.svd(heavy - origin)
    if singular[1] - singular[2] < 1e-6:
        raise ValueError("undefined side-chain plane")
    normal = axes[-1]
    plane, h = max((abs((points[a] - origin) @ normal), a) for a in side_h)
    deficit = max(
        abs(360 - sum(t for _, c, t, _, _ in bends if c == n))
        for n in (("NH1", "NH2") if name == "ARG" else ("NE2",))
    )
    err, worst_h, length = max(bonds)
    da, _, theta, triplet, ref = max(bends)
    return dict(
        site_bond_gt005=sum(b[0] > 0.05 for b in bonds),
        site_angle_gt15=sum(a[0] > 15 for a in bends),
        worst_H=worst_h,
        length_A=length,
        abs_err_A=err,
        worst_angle=triplet,
        deg=theta,
        ref_deg=ref,
        abs_err_deg=da,
        heavy_plane_max_A=float(max(abs((heavy - origin) @ normal))),
        side_NH_plane_max_A=float(plane),
        plane_H=h,
        NH2_max_deficit_deg=deficit,
        site_pass=bool(err <= 0.05 and da <= 15 and plane <= 0.2 and deficit <= 10),
    )
