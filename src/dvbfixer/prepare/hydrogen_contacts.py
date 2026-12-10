"""Rigid rotations of generated hydrogens near chemically rebuilt heavy atoms."""
import math

import numpy as np
from openmm import Vec3, unit


def key(atom):
    r = atom.residue
    return r.chain.id, r.id, r.insertionCode.strip(), atom.name


def clear_shared_protein_contacts(model, original_atoms, fixed_water_sites):
    """Apply the qualified protein/water rotations after shared H placement."""
    from dvbfixer.ffutils import PROTEIN_RESIDUES

    if any(r.name != "HOH" and r.name not in PROTEIN_RESIDUES for r in model.topology.residues()):
        return []
    if any(a.element is None for a in model.topology.atoms()):
        return []  # A virtual-site model needs its own rotation/clearance contract.
    fixed = {(chain, resid, ic.strip(), name) for chain, resid, ic, name in original_atoms}
    for r in model.topology.residues():
        if (r.chain.id, r.id, r.insertionCode) in fixed_water_sites:
            fixed.update(key(a) for a in r.atoms())
    added = {key(a) for a in model.topology.atoms() if a.element.symbol not in {"H", "D"}} - fixed
    return clear_generated_h_contacts(model, fixed, added, ammonium_limit=60)


def reorient_generated_water(model, affected, fixed, *, require_clearance=False):
    """Try rigid rotations at fixed O for a clashing, fully generated water-H pair."""
    from scipy.spatial.transform import Rotation

    from dvbfixer.diagnose.geometry import VDW_RADII_ANGSTROM

    atoms = list(model.topology.atoms())
    xyz = np.array(model.positions.value_in_unit(unit.angstrom))

    def clearance(points, neighbors, radii):
        return np.min(np.linalg.norm(points[:, None, :] - neighbors, axis=2) - radii)

    changed = 0
    for r in model.topology.residues():
        if r.name != "HOH":
            continue
        h = [a for a in r.atoms() if a.element.symbol == "H"]
        if (
            len(h) != 2
            or not affected.intersection(key(a) for a in h)
            or any(key(a) in fixed for a in h)
        ):
            continue
        center = xyz[next(a.index for a in r.atoms() if a.name == "O")]
        near = [a for a in atoms if a.residue != r and math.dist(center, xyz[a.index]) < 5.0]
        neighbors = xyz[[a.index for a in near]]
        radii = [VDW_RADII_ANGSTROM.get(a.element.symbol.upper(), 1.7) for a in near]
        indices = [a.index for a in h]
        offsets = xyz[indices] - center

        best, score = xyz[indices], clearance(xyz[indices], neighbors, radii)
        for rotation in Rotation.create_group("I"):
            candidate = np.round(center + rotation.apply(offsets), 3)
            value = clearance(candidate, neighbors, radii)
            if value > score + 0.001:
                best, score = candidate, value
        if require_clearance and score <= VDW_RADII_ANGSTROM["H"] - .9 + .002:
            continue
        if not np.array_equal(best, xyz[indices]):
            for i, point in zip(indices, best, strict=True):
                model.positions[i] = Vec3(*point) * unit.angstrom
                xyz[i] = point
            changed += 1
    return changed


def clear_generated_h_contacts(model, fixed, added_heavy, *, ammonium_limit=30):
    """Resolve short H contacts to repairs by small rigid rotations of new H only."""
    from scipy.spatial import cKDTree
    from scipy.spatial.transform import Rotation

    from dvbfixer.diagnose.geometry import VDW_RADII_ANGSTROM

    if not added_heavy:
        return []
    atoms = list(model.topology.atoms())
    xyz = np.round(model.positions.value_in_unit(unit.angstrom), 3)
    graph = [set() for _ in atoms]
    for a, b in model.topology.bonds():
        graph[a.index].add(b.index)
        graph[b.index].add(a.index)
    tree = cKDTree(xyz, copy_data=True)
    affected = set()
    for a in atoms:
        if key(a) not in added_heavy:
            continue
        excluded = {a.index}
        for _ in range(3):
            excluded |= {j for i in excluded for j in graph[i]}
        cutoff = VDW_RADII_ANGSTROM[a.element.symbol.upper()] + VDW_RADII_ANGSTROM["H"] - .9
        for j in tree.query_ball_point(xyz[a.index], cutoff):
            if j not in excluded and atoms[j].element.symbol == "H" and len(graph[j]) == 1:
                affected.update(graph[j])
    rotations = []
    water_h = set()
    for parent in sorted(affected):
        atom = atoms[parent]
        hydrogens = sorted(i for i in graph[parent] if atoms[i].element.symbol == "H")
        if atom.residue.name == "HOH":
            water_h.update(key(atoms[i]) for i in hydrogens)
            continue
        anchors = graph[parent] - set(hydrogens)
        if (len(anchors) != 1 or any(key(atoms[i]) in fixed for i in hydrogens)
                or not ((atom.element.symbol == "N" and len(hydrogens) == 3)
                        or (atom.element.symbol == "O" and atom.residue.name in {"SER", "THR", "TYR"}
                            and len(hydrogens) == 1))):
            continue
        anchor, = anchors
        # Every H in the rigid group has the same 1–3 bond exclusions.
        omit = graph[parent] | {parent} | graph[anchor]
        # Earlier groups may have moved. Check their current coordinates.
        nearby = [i for i in np.flatnonzero(np.linalg.norm(xyz - xyz[parent], axis=1) < 6.)
                  if i not in omit]
        if not nearby:
            continue
        limits = np.array([VDW_RADII_ANGSTROM.get(atoms[i].element.symbol.upper(), 1.7)
                           + VDW_RADII_ANGSTROM["H"] - .9 for i in nearby])
        axis = xyz[parent] - xyz[anchor]
        length = np.linalg.norm(axis)
        if length == 0:
            continue
        axis /= length
        offsets = xyz[hydrogens] - xyz[parent]
        # A three-H ammonium rotor repeats every 120 degrees. Search the
        # nearest representative of each orientation before giving up.
        max_angle = ammonium_limit if len(hydrogens) == 3 else 30
        for angle in (sign * deg for deg in range(2, max_angle + 1, 2) for sign in (-1, 1)):
            candidate = np.round(xyz[parent] + Rotation.from_rotvec(math.radians(angle)*axis).apply(offsets), 3)
            if np.all(np.linalg.norm(candidate[:, None, :] - xyz[nearby], axis=2) > limits + .002):
                for i, p in zip(hydrogens, candidate, strict=True):
                    xyz[i] = p
                    model.positions[i] = Vec3(*p) * unit.angstrom
                rotations.append(dict(parent=key(atom), degrees=angle, hydrogens=[key(atoms[i]) for i in hydrogens]))
                break
    if water_h:
        changed = reorient_generated_water(model, water_h, fixed, require_clearance=True)
        if changed:
            rotations.append(dict(reoriented_waters=changed))
    return rotations
