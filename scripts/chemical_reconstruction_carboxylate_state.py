"""Private, explicitly declared acidic peptide sidechains with acetate geometry."""
import math
from dataclasses import replace

import numpy as np
from scripts.chemical_reconstruction_all20_controls import load_parent

from dvbfixer.chemical_reconstruction.ccd_authority import verify_cip
from dvbfixer.chemical_reconstruction.contracts import canonical_graph_digest
from dvbfixer.domain.nonprotein_reconstruction import AuthorityMode, AuthorityProvenance

SOURCES = {
    "GLU": ("99fa19054d31b07e7101b33ad9cc847cc6a209da60de279aed5e6a9236bb6da4", "CD", "CG", "OE1", "OE2", "HE2"),
    "ASP": ("82c4a2d0b5eda0a32c36f106f0bb00edbc5bc51172db414fdc494025b7b8c858", "CG", "CB", "OD1", "OD2", "HD2"),
}
ACT_PIN = "84496b5575ab0672cfc921426995c80ae04968435ad9581c3b47d07ea1e0839d"


def frame(atoms, center, attachment, oxygen):
    origin = np.asarray(atoms[center].ideal_position)
    axis = atoms[attachment].ideal_position - origin
    axis /= np.linalg.norm(axis)
    toward_o = atoms[oxygen].ideal_position - origin
    normal = np.cross(axis, toward_o)
    normal /= np.linalg.norm(normal)
    return origin, np.column_stack((axis, np.cross(normal, axis), normal))


def carboxylate_parent(residue):
    pin, carbon, attachment, first, second, proton = SOURCES[residue]
    acid, acetate = load_parent(residue), load_parent("ACT")
    if (acid.component.provenance.sha256, acetate.component.provenance.sha256) != (pin, ACT_PIN):
        raise ValueError("unrecognized acid/acetate projection sources")
    graph = acid.state.graph
    original = {a.name: a for a in graph.atoms}
    fragment = {a.name: a for a in acetate.state.graph.atoms}
    center, frame_acid = frame(original, carbon, attachment, first)
    origin, frame_act = frame(fragment, "C", "CH3", "O")
    atoms = original.copy()
    del atoms[proton]
    for name, donor in ((first, "O"), (second, "OXT")):
        position = center + frame_acid @ frame_act.T @ (fragment[donor].ideal_position-origin)
        atoms[name] = replace(original[name], ideal_position=tuple(map(float, position)),
                              formal_charge=fragment[donor].formal_charge)
    bonds = []
    for bond in graph.bonds:
        pair = {bond.atom1, bond.atom2}
        if proton in pair:
            continue
        if carbon in pair and pair & {first, second}:
            length = math.dist(atoms[bond.atom1].ideal_position, atoms[bond.atom2].ideal_position)
            bond = replace(bond, ideal_length=length)
        bonds.append(bond)
    version = f"declared-{residue}-acetate-v1"
    derived = replace(graph, state_id=version, atoms=tuple(atoms.values()),
                      bonds=tuple(bonds), net_charge=graph.net_charge-1)
    provenance = AuthorityProvenance(AuthorityMode.USER_MAPPED, f"{residue} {pin}; acetate {ACT_PIN}; "
                                     f"{carbon}/{first}/{second} from C/O/OXT", canonical_graph_digest(derived), version)
    state = replace(acid.state, graph=derived, authority=provenance)
    labels = verify_cip(derived, {n: a.ideal_position for n, a in atoms.items()})
    planes = tuple(p for p in acid.planar_groups if set(p) <= atoms.keys())
    return replace(acid, state=state, verified_cip=labels, planar_groups=planes)
