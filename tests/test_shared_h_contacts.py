import math

import numpy as np
import pytest
from openmm import Vec3, unit
from openmm.app import Modeller, Topology, element

from dvbfixer.prepare.hydrogen_contacts import clear_shared_protein_contacts


@pytest.mark.parametrize("observed_water_h,rebuilt", [(False, True), (True, True), (False, False)])
def test_only_new_water_h_rotates_near_a_rebuilt_atom(observed_water_h, rebuilt):
    topology = Topology()
    chain = topology.addChain("a")
    residue = topology.addResidue("ALA", chain, "11", "A")
    topology.addAtom("CB", element.carbon, residue)
    water = topology.addResidue("HOH", chain, "12")
    oxygen = topology.addAtom("O", element.oxygen, water)
    for name in ("H1", "H2"):
        topology.addBond(oxygen, topology.addAtom(name, element.hydrogen, water))
    positions = [Vec3(2.65, 0, 0), Vec3(0, 0, 0), Vec3(.957, 0, 0), Vec3(-.240, .927, 0)]
    model = Modeller(topology, positions * unit.angstrom)
    fixed = {("a", "12", "", "O")}
    if not rebuilt:
        fixed.add(("a", "11", "A", "CB"))
    water_sites = {("a", "12", water.insertionCode)} if observed_water_h else set()
    changes = clear_shared_protein_contacts(model, fixed, water_sites)
    after = model.positions.value_in_unit(unit.angstrom)
    if observed_water_h or not rebuilt:
        assert not changes
        np.testing.assert_array_equal(positions, after)
    else:
        assert changes
        np.testing.assert_array_equal(positions[:2], after[:2])
        assert all(math.dist(after[0], h) > 2.0 for h in after[2:])
        for i, j in ((1, 2), (1, 3), (2, 3)):
            assert math.dist(after[i], after[j]) == pytest.approx(math.dist(positions[i], positions[j]), abs=.002)


def test_ammonium_can_clear_contact_beyond_thirty_degrees():
    topology = Topology()
    chain = topology.addChain("A")
    lys = topology.addResidue("LYS", chain, "7")
    anchor = topology.addAtom("CE", element.carbon, lys)
    parent = topology.addAtom("NZ", element.nitrogen, lys)
    topology.addBond(anchor, parent)
    positions = [Vec3(-1.5, 0, 0), Vec3(0, 0, 0)]
    for i, angle in enumerate((0, 120, 240), start=1):
        topology.addBond(parent, topology.addAtom(f"HZ{i}", element.hydrogen, lys))
        phi = math.radians(angle)
        positions.append(Vec3(.34, .94 * math.cos(phi), .94 * math.sin(phi)))
    repaired = topology.addResidue("ALA", chain, "8")
    topology.addAtom("CB", element.carbon, repaired)
    positions.append(Vec3(.34, 2.65, 0))
    model = Modeller(topology, positions * unit.angstrom)
    fixed = {("A", "7", "", n) for n in ("CE", "NZ")}
    rotation, = clear_shared_protein_contacts(model, fixed, set())
    assert 30 < abs(rotation["degrees"]) <= 60
    after = model.positions.value_in_unit(unit.angstrom)
    for i in (0, 1, 5):
        np.testing.assert_array_equal(positions[i], after[i])
    assert all(math.dist(after[5], h) > 2.0 for h in after[2:5])
