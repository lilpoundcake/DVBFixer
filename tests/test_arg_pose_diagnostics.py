from types import SimpleNamespace

import numpy as np
import pytest
from openmm import NonbondedForce, System
from openmm.app import Topology, element
from scripts.probe_arg_local_grid import fine_grid
from scripts.probe_arg_pose_terms import HEAD, head_terms, shell_hydrogens


def test_shell_is_common_across_poses_and_excludes_observed_h():
    site = ("A", "1", "")
    oxygen, new_h, fixed_h = [("B", "2", "", n) for n in ("O", "H1", "H2")]
    poses = {p: {(*site, n): (x, 0, 0) for n in HEAD} for p, x in [("far", 12), ("near", 4)]}
    old = poses["far"] | {oxygen: (0, 0, 0), new_h: (0, 1, 0), fixed_h: (0, -1, 0)}
    elements = {k: "H" if k in (new_h, fixed_h) else "O" for k in old}
    graph = {new_h: {oxygen}, fixed_h: {oxygen}}
    shell = shell_hydrogens([("far", {}), ("near", {})], site, old, graph, elements, {new_h},
                            lambda p: (poses[p],))
    assert shell == {new_h}


def test_head_terms_separate_water_from_protein_and_respect_cutoff():
    pdb_topology = Topology()
    chain = pdb_topology.addChain("A")
    keys = []
    system = System()
    force = NonbondedForce()
    force.setNonbondedMethod(NonbondedForce.CutoffNonPeriodic)
    force.setReactionFieldDielectric(1)
    force.setCutoffDistance(1.6)
    system.addForce(force)
    for i, (name, atom, charge) in enumerate([("ARG", "NE", 1), ("HOH", "O", -1), ("GLU", "OE1", -1)], 1):
        residue = pdb_topology.addResidue(name, chain, str(i))
        pdb_topology.addAtom(atom, element.nitrogen if i == 1 else element.oxygen, residue)
        keys.append(("A", str(i), "", atom))
        system.addParticle(16)
        force.addParticle(charge, .3, .2)
    terms = head_terms(system, SimpleNamespace(topology=pdb_topology), keys, {k: set() for k in keys},
                       dict.fromkeys(keys, "O"), keys[0][:3], np.array([[0, 0, 0], [3, 0, 0], [17, 0, 0]]))
    assert terms["water_lj"] == pytest.approx(0, abs=1e-10)
    assert terms["water_coulomb"] == pytest.approx(-138.935456*(1/.3 - 1/1.6))
    assert terms["other_lj"] == terms["other_coulomb"] == 0


def test_fine_grid_perturbs_only_one_axis_and_retains_all_starts():
    coarse = [(0, 120), (0, 130)]
    fine = fine_grid(coarse)
    assert fine == sorted(set(coarse + [(-10,120), (10,120), (0,110), (-10,130), (10,130), (0,140)]))
