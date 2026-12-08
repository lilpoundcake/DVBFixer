"""Project newly generated water H onto the selected rigid three-site triangle."""
import math
from functools import lru_cache

import numpy as np
from openmm import Vec3, unit
from openmm.app import ForceField, Topology, element


def fit_triangle(positions, xyz, o, h, k, oh, hh):
    """Keep the water bisector and plane and leave oxygen fixed (nm)."""
    u, v = xyz[h]-xyz[o], xyz[k]-xyz[o]
    if min(np.linalg.norm(u), np.linalg.norm(v)) < 1e-10:
        raise ValueError("degenerate proposed water bond")
    u, v = u/np.linalg.norm(u), v/np.linalg.norm(v)
    axis, lateral = u+v, u-v
    if min(np.linalg.norm(axis), np.linalg.norm(lateral)) < 1e-10:
        raise ValueError("degenerate proposed water orientation")
    mid = xyz[o]+math.sqrt(oh**2-(hh/2)**2)*axis/np.linalg.norm(axis)
    offset = (hh/2)*lateral/np.linalg.norm(lateral)
    positions[h] = Vec3(*(mid+offset))*unit.nanometer
    positions[k] = Vec3(*(mid-offset))*unit.nanometer


@lru_cache(maxsize=8)
def _water_lengths(xml):
    # Probe the water template alone: retained ligands may lack parameters.
    top = Topology()
    residue = top.addResidue("HOH", top.addChain())
    oxygen = top.addAtom("O", element.oxygen, residue)
    for name in ("H1", "H2"):
        top.addBond(oxygen, top.addAtom(name, element.hydrogen, residue))
    system = ForceField(xml).createSystem(top, rigidWater=True)
    lengths = {}
    for index in range(system.getNumConstraints()):
        a, b, d = system.getConstraintParameters(index)
        lengths[tuple(sorted((a, b)))] = d.value_in_unit(unit.nanometer)
    oh, ok, hh = (lengths[k] for k in ((0, 1), (0, 2), (1, 2)))
    if oh != ok or not 0 < hh < 2 * oh:
        raise ValueError("invalid symmetric rigid water model")
    return oh, hh


def fit_legacy_waters(model, fixed_sites, xmls):
    from dvbfixer.ffutils import FF_ALIASES

    if list(xmls) not in FF_ALIASES.values():
        return 0  # Custom XML may override the stock water parameters.
    supported = {"amber14/tip3p.xml", "amber19/tip3p.xml", "amber14/tip3pfb.xml", "charmm36/water.xml"}
    models = supported.intersection(xmls)
    if len(models) != 1:
        return 0
    waters = []
    for residue in model.topology.residues():
        if residue.name != "HOH" or (residue.chain.id, residue.id, residue.insertionCode) in fixed_sites:
            continue
        indices = {a.name: a.index for a in residue.atoms()}
        if indices.keys() == {"O", "H1", "H2"}:
            waters.append((indices["O"], indices["H1"], indices["H2"]))
    if waters:
        oh, hh = _water_lengths(models.pop())
        xyz = np.asarray(model.positions.value_in_unit(unit.nanometer))
        for o, h, k in waters:
            fit_triangle(model.positions, xyz, o, h, k, oh, hh)
    return len(waters)
