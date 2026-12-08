"""Local CCD geometry for a single terminal carbonyl O or linear alkyl methyl."""
import math
from dataclasses import replace
from hashlib import sha256

import numpy as np

from dvbfixer.chemical_reconstruction.measurement import angle_degrees
from dvbfixer.chemical_reconstruction.planar_geometry import planar_exterior_tip
from dvbfixer.diagnose.geometry import VDW_RADII_ANGSTROM
from dvbfixer.domain.nonprotein_reconstruction import (
    AtomCoordinate,
    AtomMovement,
    CoordinateSource,
    ReconstructionStatus,
    ValidationFinding,
)
from dvbfixer.domain.structure_identity import ExactAtomRef
from dvbfixer.nonprotein_reconstruction import _classify, _geometry_digest, _validate_geometry
from dvbfixer.pdb_component_reconstruction import (
    build_reconstruction_request,
    materialize_reconstruction,
)


def local_terminal_atom(source, component, r, rigid):
    """Only revisit the rigid-fit gate; keep all chemical and geometric checks."""
    failed = rigid.result
    if [f.code for f in failed.findings] != ["anchor-rmsd"] or failed.external_links:
        return rigid, None
    request, lines, atoms, selected = build_reconstruction_request(
        source, component, model=r.model, chain_id=r.chain_id, sequence_number=r.sequence_number,
        insertion_code=r.insertion_code, occurrence=r.occurrence)
    graph = failed.resolved_graph
    ideal = {a.name: a.ideal_position for a in graph.atoms}
    fixed = {a.identity.name: a.position for a in request.observed_atoms}
    missing = [a for a in graph.atoms if a.name not in fixed]
    if len(missing) != 1 or missing[0].formal_charge != 0:
        return rigid, None
    tip = missing[0].name
    adjacent = {a.name: {} for a in graph.atoms}
    for bond in graph.bonds:
        adjacent[bond.atom1][bond.atom2] = bond
        adjacent[bond.atom2][bond.atom1] = bond
    if len(adjacent[tip]) != 1:
        return rigid, None
    carbon, bond = next(iter(adjacent[tip].items()))
    first_two = sorted(adjacent[carbon].keys()-{tip})
    if missing[0].element == "C":
        point = _alkyl_tip(component, adjacent, fixed, ideal, atoms, selected, tip)
        if point is None:
            return rigid, None
        method = ValidationFinding("local-alkyl-tip", "local CCD trans methyl; bounded staggered contact comparison")
    elif (missing[0].element == "O" and bond.order == 2 and len(first_two) == 2
          and any(a.name == carbon and a.element == "C" for a in graph.atoms)
          and all(adjacent[carbon][n].order == 1 for n in first_two)):
        first, second = first_two
        angles = [angle_degrees(ideal[n], ideal[carbon], ideal[tip]) for n in first_two]
        included = angle_degrees(ideal[first], ideal[carbon], ideal[second])
        if abs(sum(angles)+included-360) > 1:
            raise ValueError("CCD reference lacks a planar carbonyl frame")
        point = planar_exterior_tip(fixed[carbon], fixed[first], fixed[second], length=bond.ideal_length,
                                    first_angle=angles[0], second_angle=angles[1])
        for xyz in (point, tuple(round(v, 3) for v in point)):
            if any(abs(angle_degrees(fixed[n], fixed[carbon], xyz)-target) > 5
                   for n, target in zip(first_two, angles, strict=True)):
                raise ValueError("local carbonyl angle exceeds 5-degree CCD deviation")
        method = ValidationFinding("local-carbonyl", "fixed-neighbour planar CCD construction")
    else:
        return rigid, None
    coords = tuple(AtomCoordinate(ExactAtomRef(r, a.name), a.element, fixed.get(a.name, point),
                                  CoordinateSource.OBSERVED if a.name in fixed else CoordinateSource.SOURCE_TEMPLATE,
                                  a.name) for a in graph.atoms)
    for xyz in (point, tuple(round(v, 3) for v in point)):
        measured = tuple(replace(c, position=xyz) if c.identity.name == tip else c for c in coords)
        findings = _validate_geometry(request, graph, measured)
        if findings:
            raise ValueError(f"{method.code} geometry: "+", ".join(f.code for f in findings))
    result = replace(failed, status=ReconstructionStatus.SUCCEEDED, component_class=_classify(request, graph),
                     coordinates=coords,
                     movements=tuple(AtomMovement(a.identity, 0.) for a in request.observed_atoms),
                     findings=(method,),
                     output_digest=_geometry_digest(r, graph, request.external_links, coords))
    output, added = materialize_reconstruction(lines, atoms, selected, component, result)
    return replace(rigid, result=result, output_sha256=sha256(output).hexdigest(), added_atom_names=added), output


def _alkyl_tip(component, adjacent, fixed, ideal, atoms, selected, tip):
    """Only a CCD CH3–CH2–CH2–C end with a nondegenerate local reference frame."""
    chain = [tip]
    hydrogens = {a.name for a in component.atoms if a.element == "H"}
    carbons = {a.name for a in component.atoms if a.element == "C" and a.formal_charge == 0}
    for required_h in (3, 2, 2):
        atom = chain[-1]
        h_count = sum(1 for b in component.bonds if b.order == "SING" and
                      ((b.atom1 == atom and b.atom2 in hydrogens) or
                       (b.atom2 == atom and b.atom1 in hydrogens)))
        following = adjacent[atom].keys() - set(chain)
        if (atom not in carbons or h_count != required_h or len(following) != 1
                or any(b.order != 1 for b in adjacent[atom].values())):
            return None
        chain.append(next(iter(following)))
    _, parent, second, third = chain
    if third not in carbons:
        return None

    def frame(coords):
        axis = np.subtract(coords[second], coords[parent])
        axis /= np.linalg.norm(axis)
        normal = np.cross(axis, np.subtract(coords[third], coords[second]))
        if np.linalg.norm(normal) < .1:
            raise ValueError("local alkyl anchors are collinear")
        normal /= np.linalg.norm(normal)
        return np.array([axis, np.cross(normal, axis), normal])

    anchor_angle = angle_degrees(fixed[parent], fixed[second], fixed[third])
    if abs(anchor_angle - angle_degrees(ideal[parent], ideal[second], ideal[third])) > 12:
        raise ValueError("local alkyl anchors outside CCD angle tolerance")
    x, y, z = frame(ideal) @ np.subtract(ideal[tip], ideal[parent])
    if abs(math.atan2(z, -y)) > math.radians(15):
        return None  # The CCD does not specify a near-trans reference torsion.
    basis = frame(fixed)
    exempt = {a.serial for a in selected if a.name in chain}
    shell = [a for a in atoms if a.serial not in exempt and math.dist(a.position, fixed[parent]) < 8]
    clearances = []
    proposals = []
    for offset in (0, 120, -120):
        cos, sin = math.cos(math.radians(offset)), math.sin(math.radians(offset))
        local = np.array([x, y*cos-z*sin, y*sin+z*cos])
        point = tuple(np.round(fixed[parent] + local @ basis, 3))
        clearance = min((math.dist(point, a.position) - VDW_RADII_ANGSTROM["C"]
                         - VDW_RADII_ANGSTROM.get(a.element, 1.7) for a in shell), default=math.inf)
        clearances.append(clearance)
        proposals.append(point)
    # Do not silently choose another rotamer when the environment contradicts
    # the dictionary, or claim a pose in the absence of distinguishing contacts.
    if clearances[0] <= -.9 or not clearances[0] > max(clearances[1:]) + .002:
        raise ValueError("terminal methyl: context does not independently favor the CCD trans proposal")
    return proposals[0]
