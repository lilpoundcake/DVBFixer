"""Nominal, moderate and gross nonoxygen bonds retain their existing policy."""
import math

import pytest


@pytest.mark.parametrize("xml", ["amber19/tip3p.xml", "amber14/tip3pfb.xml"])
def test_generated_water_projection_preserves_observations(xml):
    from openmm import Vec3, unit
    from openmm.app import Modeller, Topology, element

    from dvbfixer.prepare.water import _water_lengths, fit_legacy_waters

    top = Topology()
    coords = []
    for chain in ("a", "A"):
        r = top.addResidue("HOH", top.addChain(chain), "42", insertionCode="B")
        o = top.addAtom("O", element.oxygen, r)
        for n in ("H1", "H2"):
            top.addBond(o, top.addAtom(n, element.hydrogen, r))
        coords.extend((Vec3(1, 0, 0), Vec3(1.12, .02, 0), Vec3(1.05, .08, 0)))
    model = Modeller(top, coords.copy() * unit.nanometer)
    from dvbfixer.ffutils import FF_ALIASES
    xmls = next(files for files in FF_ALIASES.values() if xml in files)
    assert fit_legacy_waters(model, {("a", "42", "B")}, xmls) == 1
    result = model.positions.value_in_unit(unit.nanometer)
    assert result[:4] == coords[:4]
    oh, hh = _water_lengths(xml)
    assert math.dist(result[3], result[4]) == pytest.approx(oh)
    assert math.dist(result[3], result[5]) == pytest.approx(oh)
    assert math.dist(result[4], result[5]) == pytest.approx(hh)


@pytest.mark.parametrize('symbol,target,moderate,gross', [
    ('C', 1.09, 1.2458133889150464, 1.9),
    ('N', 1.01, 1.2458133889150464, 1.8),
    ('S', 1.34, 1.6, 2.3),
    ('P', 1.42, 1.8, 2.5),
])
@pytest.mark.parametrize('kind', ['nominal', 'moderate', 'gross'])
def test_nonoxygen_nominal_moderate_and_gross(symbol, target, moderate, gross, kind):
    pytest.importorskip('openmm')
    from openmm import Vec3, unit
    from openmm.app import Topology, element

    from dvbfixer.ffutils.geometry import (
        detect_misplaced_hydrogens,
        repair_misplaced_hydrogens,
    )

    distance = dict(nominal=target, moderate=moderate, gross=gross)[kind]
    topology = Topology()
    residue = topology.addResidue('LIG', topology.addChain('b'), '126', 'A')
    parent = topology.addAtom('X', element.Element.getBySymbol(symbol), residue)
    hydrogen = topology.addAtom('H', element.hydrogen, residue)
    carbon = topology.addAtom('C', element.carbon, residue)
    topology.addBond(parent, hydrogen)
    topology.addBond(parent, carbon)
    positions = [Vec3(0., 0., 0.), Vec3(distance/10, 0., 0.), Vec3(-0.15, 0., 0.)]*unit.nanometer
    before = [list(p) for p in positions.value_in_unit(unit.nanometer)]
    count = repair_misplaced_hydrogens(topology, positions)
    after = [list(p) for p in positions.value_in_unit(unit.nanometer)]
    if kind == 'gross':
        assert count == 1
        assert 10*math.dist(after[0], after[1]) == pytest.approx(target)
        assert after[0] == before[0] and after[2] == before[2]
    else:
        assert count == 0
        assert after == before
    assert detect_misplaced_hydrogens(topology, positions) == []
    assert repair_misplaced_hydrogens(topology, positions) == 0


@pytest.mark.parametrize("symbol,length", [("C", 1.09), ("N", 1.01)])
def test_sibling_repair_aligns_tripod_to_retained_hydrogen(symbol, length):
    pytest.importorskip("openmm")
    from openmm import Vec3, unit
    from openmm.app import Topology, element

    from dvbfixer.ffutils.geometry import detect_misplaced_hydrogens, repair_misplaced_hydrogens

    topology = Topology()
    residue = topology.addResidue("LIG", topology.addChain())
    parent = topology.addAtom("X", element.Element.getBySymbol(symbol), residue)
    neighbor = topology.addAtom("C", element.carbon, residue)
    topology.addBond(parent, neighbor)
    coords = [Vec3(0, 0, 0), Vec3(0, 0, 1.5)]
    theta = math.radians(109.5)
    # H1 lies between slots of the old Cartesian tripod. Only H2/H3 clash.
    for i, azimuth in enumerate((55, 200, 245), 1):
        topology.addBond(parent, topology.addAtom(f"H{i}", element.hydrogen, residue))
        phi = math.radians(azimuth)
        coords.append(length * Vec3(math.sin(theta)*math.cos(phi), math.sin(theta)*math.sin(phi),
                                    math.cos(theta)))
    positions = coords.copy() * unit.angstrom
    assert {f.h_atom.name for f in detect_misplaced_hydrogens(topology, positions)} == {"H2", "H3"}
    assert repair_misplaced_hydrogens(topology, positions) == 2
    repaired = positions.value_in_unit(unit.angstrom)
    assert repaired[:3] == coords[:3]
    rounded = [Vec3(*(round(x, 3) for x in p)) for p in repaired] * unit.angstrom
    assert not detect_misplaced_hydrogens(topology, rounded)
