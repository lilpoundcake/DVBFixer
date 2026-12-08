"""Probe local geometry of a named peripheral deletion; no linked-state assignment."""

import math

import numpy as np

from dvbfixer.ccd import ccd_to_heavy_atom_graph
from dvbfixer.chemical_reconstruction.measurement import angle_degrees
from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source
from dvbfixer.diagnose.geometry import VDW_RADII_ANGSTROM
from dvbfixer.pdb_component_reconstruction import _external_links


def probe(source, component, site, target):
    """Return a coordinate and diagnostics, never a prepared file or FF approval."""
    graph = ccd_to_heavy_atom_graph(component)
    lines, atoms = _parse_source(source)
    group = [a for a in atoms if (a.chain_id, a.sequence_number, a.insertion_code) == site]
    if not group or any(
        a.alternate_location
        or a.residue_name != component.component_id
        or float(lines[a.line_index][54:60]) != 1
        for a in group
    ):
        raise ValueError("ambiguous or partially occupied target")
    links = _external_links(lines, atoms, group)
    if any(link.component_atom.name == target for link in links):
        raise ValueError("cannot propose an external link endpoint")
    xyz = {a.name: np.array(a.position) for a in group}
    ideal = {a.name: np.array(a.ideal_position) for a in graph.atoms}
    adjacent = {name: set() for name in ideal}
    for bond in graph.bonds:
        adjacent[bond.atom1].add(bond.atom2)
        adjacent[bond.atom2].add(bond.atom1)
    if target in xyz or len(xyz) != len(group) or len(adjacent[target]) != 1:
        raise ValueError("requires one missing peripheral target")
    (parent,) = adjacent[target]
    anchors = sorted({parent} | (adjacent[parent] - {target}))
    if len(anchors) < 3 or not set(anchors) <= xyz.keys():
        raise ValueError("insufficient local anchors")
    local = np.array([ideal[k] - ideal[parent] for k in anchors])
    observed = np.array([xyz[k] - xyz[parent] for k in anchors])
    if min(np.linalg.matrix_rank(local), np.linalg.matrix_rank(observed)) < 2:
        raise ValueError("degenerate local frame")
    u, _, vt = np.linalg.svd(local.T @ observed)
    rotation = u @ np.diag([1.0, 1.0, np.linalg.det(u @ vt)]) @ vt
    point = np.round(xyz[parent] + (ideal[target] - ideal[parent]) @ rotation, 3)
    rms = np.linalg.norm(local @ rotation - observed) / math.sqrt(len(anchors))
    angle_error = max(
        abs(
            angle_degrees(xyz[k], xyz[parent], point)
            - angle_degrees(ideal[k], ideal[parent], ideal[target])
        )
        for k in anchors
        if k != parent
    )
    excluded = {target}
    for _ in range(3):
        excluded |= {n for a in excluded for n in adjacent[a]}
    owned = {a.serial for a in group if a.name in excluded}
    element = next(a.element for a in graph.atoms if a.name == target)
    margin, nearest = min(
        (
            math.dist(point, a.position)
            - VDW_RADII_ANGSTROM[element]
            - VDW_RADII_ANGSTROM.get(a.element, 1.7)
            + 0.9,
            (a.chain_id, a.sequence_number, a.name),
        )
        for a in atoms
        if a.serial not in owned
    )
    return dict(
        point=point.tolist(),
        anchors=anchors,
        anchor_rms_A=rms,
        angle_error_deg=angle_error,
        contact_margin_A=margin,
        nearest=nearest,
        declared_links=len(links),
        local_pass=bool(rms <= 0.35 and angle_error <= 12 and margin > 0),
    )
