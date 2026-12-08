"""Observed Zn(II)/Ca(II) sites under the stock nonbonded Amber ion model."""

import math
from itertools import combinations

from dvbfixer.chemical_reconstruction.measurement import angle_degrees
from dvbfixer.protein_completion.links import parse_declared_links


def key(atom):
    return atom.chain_id, atom.sequence_number, atom.insertion_code, atom.name


def coordination(lines, atoms, group, component):
    """Require one intact cation and agreement of LINK, coordinates and donor shell."""
    name = component.component_id
    if (
        name not in {"ZN", "CA"}
        or component.ambiguous
        or component.formal_charge != 2
        or component.bonds
        or [(a.name, a.element, a.formal_charge) for a in component.atoms] != [(name, name, 2)]
    ):
        raise ValueError(f"{name}: expected a single divalent CCD ion")
    if len(group) != 1:
        raise ValueError(f"{name}: ambiguous ion site")
    ion = group[0]
    if (
        ion.name != name
        or ion.element != name
        or ion.alternate_location
        or float(lines[ion.line_index][54:60]) != 1
        or lines[ion.line_index][78:80].strip() not in ("", "2+")
    ):
        raise ValueError(f"{name}: incomplete or ambiguous ion state")
    index = {key(a): a for a in atoms}
    partners = set()
    lo, hi = (1.8, 2.4) if name == "ZN" else (2.1, 2.8)
    for link in parse_declared_links(lines, atoms):
        ends = {
            (a.component.chain_id, a.component.sequence_number, a.component.insertion_code, a.name)
            for a in (link.left, link.right)
        }
        if key(ion) not in ends:
            continue
        donor = index[(ends - {key(ion)}).pop()]
        distance = math.dist(ion.position, donor.position)
        if (
            donor.element not in ({"N", "O"} if name == "ZN" else {"O"})
            or float(lines[donor.line_index][54:60]) != 1
            or not lo <= distance <= hi
            or link.reported_distance is None
            or abs(distance - link.reported_distance) > 0.05
        ):
            raise ValueError(f"{name}: incompatible declared donor {key(donor)}")
        partners.add(key(donor))
    shell = {
        key(a)
        for a in atoms
        if a is not ion
        and a.element not in {"H", "D"}
        and math.dist(ion.position, a.position) <= hi
    }
    if shell != partners or len(partners) not in ({4} if name == "ZN" else {6, 7, 8}):
        raise ValueError(
            f"{name}: declared partners do not resolve a complete supported coordination shell"
        )
    if name == "ZN":
        donors = [index[k] for k in partners]
        if (
            sum(a.residue_name == "HIS" and a.name in {"NE2", "ND1"} for a in donors) != 3
            or not any(a.residue_name == "HOH" and a.name == "O" for a in donors)
            or any(
                abs(angle_degrees(a.position, ion.position, b.position) - 109.47) > 20
                for a, b in combinations(donors, 2)
            )
        ):
            raise ValueError("Zn site requires a tetrahedral three-histidine/water shell")
    serials = {index[k].serial for k in partners}
    for line in lines:
        if line.startswith("CONECT"):
            ids = [int(line[i : i + 5]) for i in range(6, len(line.rstrip()), 5)]
            if ids and (
                (ids[0] == ion.serial and not set(ids[1:]) <= serials)
                or (ion.serial in ids[1:] and ids[0] not in serials)
            ):
                raise ValueError(f"{name}: undeclared ion CONECT partner")
    return {frozenset((key(ion), k)) for k in partners}


def chelate_contacts(topology, coordination, positions):
    """Recognize the carbon behind two coordinated oxygens of one carboxylate."""
    from collections import defaultdict

    from openmm import unit
    from scripts.chemical_reconstruction_whole_h import key as topology_key

    neighbors = defaultdict(set)
    xyz = positions.value_in_unit(unit.angstrom)
    for a, b in topology.bonds():
        neighbors[a].add(b)
        neighbors[b].add(a)
    contacts = set()
    for carbon, bonded in neighbors.items():
        if (carbon.residue.name, carbon.name) not in {("GLU", "CD"), ("ASP", "CG")}:
            continue
        oxygens = [topology_key(o) for o in bonded if o.element.symbol == "O"]
        if len(oxygens) != 2:
            continue
        for edge in coordination:
            if oxygens[0] not in edge:
                continue
            (ion,) = edge - {oxygens[0]}
            if ion[-1] != "CA" or frozenset((ion, oxygens[1])) not in coordination:
                continue
            ca = next(a for a in topology.atoms() if topology_key(a) == ion)
            if 2.7 <= math.dist(xyz[ca.index], xyz[carbon.index]) <= 3.4:
                contacts.add(frozenset((ion, topology_key(carbon))))
    return contacts
