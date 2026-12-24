"""Bulk OpenMM reads must match per-atom unit conversions exactly."""

import numpy as np
import pytest

pytest.importorskip("openmm")

from openmm import Vec3, XmlSerializer  # noqa: E402
from openmm.app import Topology, element  # noqa: E402
from openmm.unit import Quantity, angstrom, nanometer  # noqa: E402

from dvbfixer.ffutils.geometry import detect_misplaced_hydrogens  # noqa: E402
from dvbfixer.minimize.pipeline import build_restraint_force  # noqa: E402


@pytest.mark.parametrize("unit", [nanometer, angstrom])
@pytest.mark.parametrize("array", [False, True])
def test_coordinate_scans_match_individually_wrapped_vectors(unit, array):
    topology = Topology()
    chain = topology.addChain("A")
    residue = topology.addResidue("LYS", chain)
    parent = topology.addAtom("CA", element.carbon, residue)
    hydrogen = topology.addAtom("HA", element.hydrogen, residue)
    topology.addBond(parent, hydrogen)
    topology.addAtom("C", element.carbon, residue)
    topology.addAtom("CG", element.carbon, residue)
    topology.addAtom("O", element.oxygen, topology.addResidue("LIG", chain))
    vectors = [Vec3(i * 0.21, -0.035, 0.012) for i in range(5)]
    positions = Quantity(np.array(vectors) if array else vectors, nanometer).in_units_of(unit)
    individual = list(positions)

    reference = detect_misplaced_hydrogens(topology, individual)
    assert [hit.reason for hit in reference] == ["parent_distance"]
    assert detect_misplaced_hydrogens(topology, positions) == reference

    def restraints(coords):
        force, *counts = build_restraint_force(topology, coords, {2, 3}, 10, 1)
        assert counts == [1, 2, 2]
        return XmlSerializer.serialize(force)

    assert restraints(positions) == restraints(individual)
