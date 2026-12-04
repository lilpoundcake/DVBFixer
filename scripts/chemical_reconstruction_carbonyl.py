"""Private local geometry for a single missing neutral terminal carbonyl oxygen."""
from dataclasses import replace
from hashlib import sha256

from dvbfixer.chemical_reconstruction.measurement import angle_degrees
from dvbfixer.chemical_reconstruction.planar_geometry import planar_exterior_tip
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


def local_carbonyl(source, component, r, rigid):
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
    if len(missing) != 1 or missing[0].element != "O" or missing[0].formal_charge != 0:
        return rigid, None
    oxygen = missing[0].name
    adjacent = {a.name: {} for a in graph.atoms}
    for bond in graph.bonds:
        adjacent[bond.atom1][bond.atom2] = bond
        adjacent[bond.atom2][bond.atom1] = bond
    if len(adjacent[oxygen]) != 1:
        return rigid, None
    carbon, bond = next(iter(adjacent[oxygen].items()))
    first_two = sorted(adjacent[carbon].keys()-{oxygen})
    if (bond.order != 2 or len(first_two) != 2 or not any(a.name == carbon and a.element == "C" for a in graph.atoms)
            or any(adjacent[carbon][n].order != 1 for n in first_two)):
        return rigid, None
    first, second = first_two
    angles = [angle_degrees(ideal[n], ideal[carbon], ideal[oxygen]) for n in first_two]
    included = angle_degrees(ideal[first], ideal[carbon], ideal[second])
    if abs(sum(angles)+included-360) > 1:
        raise ValueError("CCD reference lacks a planar carbonyl frame")
    point = planar_exterior_tip(fixed[carbon], fixed[first], fixed[second], length=bond.ideal_length,
                                first_angle=angles[0], second_angle=angles[1])
    coords = tuple(AtomCoordinate(ExactAtomRef(r, a.name), a.element, fixed.get(a.name, point),
                                  CoordinateSource.OBSERVED if a.name in fixed else CoordinateSource.SOURCE_TEMPLATE,
                                  a.name) for a in graph.atoms)
    for xyz in (point, tuple(round(v, 3) for v in point)):
        if any(abs(angle_degrees(fixed[n], fixed[carbon], xyz)-target) > 5
               for n, target in zip(first_two, angles, strict=True)):
            raise ValueError("local carbonyl angle exceeds 5-degree CCD deviation")
        measured = tuple(replace(c, position=xyz) if c.identity.name == oxygen else c for c in coords)
        findings = _validate_geometry(request, graph, measured)
        if findings:
            raise ValueError("local carbonyl geometry: "+", ".join(f.code for f in findings))
    result = replace(failed, status=ReconstructionStatus.SUCCEEDED, component_class=_classify(request, graph),
                     coordinates=coords,
                     movements=tuple(AtomMovement(a.identity, 0.) for a in request.observed_atoms),
                     findings=(ValidationFinding("local-carbonyl", "fixed-neighbour planar CCD construction"),),
                     output_digest=_geometry_digest(r, graph, request.external_links, coords))
    output, added = materialize_reconstruction(lines, atoms, selected, component, result)
    return replace(rigid, result=result, output_sha256=sha256(output).hexdigest(), added_atom_names=added), output
