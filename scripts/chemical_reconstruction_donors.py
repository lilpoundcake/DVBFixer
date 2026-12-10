"""Rebuild one missing named donor per intact local group, never the metal site."""
import math
from pathlib import Path

import numpy as np
from Bio.SVDSuperimposer import SVDSuperimposer
from openmm.app import PDBFile
from scipy.optimize import least_squares

from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source
from dvbfixer.ffutils.dat import DatRecord
from dvbfixer.model.diffusion.protein_atoms import CANONICAL_HEAVY_ATOMS
from dvbfixer.protein_completion.links import parse_declared_links
from scripts.chemical_reconstruction_backbone_file import insert_atoms
from scripts.chemical_reconstruction_geometry_comparison import audit, authority
from scripts.chemical_reconstruction_metal import chelate_contacts, coordination, key


def repair_chelate_center(source, row, calcium, directory):
    """Superpose the three retained neighbors of one missing carboxylate carbon."""
    residue = row["residue"]
    if residue not in {"GLU", "ASP"} or row["state"] != residue:
        return None
    center, anchors = (("CD", ("CG", "OE1", "OE2")) if residue == "GLU" else
                       ("CG", ("CB", "OD1", "OD2")))
    if row["atoms"] != [center]:
        return None
    site = tuple(row["site"])
    lines, atoms = _parse_source(source)
    declared = parse_declared_links(lines, atoms)
    oxygens = {(*site, n) for n in anchors[1:]}
    partners = {}
    for link in declared:
        ends = [(a.component.chain_id, a.component.sequence_number, a.component.insertion_code, a.name)
                for a in (link.left, link.right)]
        for donor, ion in (ends, ends[::-1]):
            if donor in oxygens and ion[-1] == "CA":
                partners.setdefault(ion, set()).add(donor)
    ions = [a for a in atoms if a.residue_name == "CA" and partners.get(key(a)) == oxygens]
    if not ions:
        return None
    if len(ions) != 1:
        raise ValueError(f"{site}: ambiguous bidentate calcium site")
    ion, = ions
    shell = coordination(lines, atoms, [a for a in atoms if key(a)[:3] == key(ion)[:3]], calcium)
    group = [a for a in atoms if key(a)[:3] == site]
    observed = {a.name: a.position for a in group}
    ideal = {a.name: a.ideal_position for a in authority(residue, residue, *site).state.graph.atoms}
    fit = SVDSuperimposer()
    fit.set(np.array([observed[n] for n in anchors]), np.array([ideal[n] for n in anchors]))
    fit.run()
    rot, trans = fit.get_rotran()
    point = tuple(np.round(ideal[center] @ rot + trans, 3))
    result = insert_atoms(lines, atoms, group, {center: point})
    path = directory / f"chelate-{ion.serial}-{group[0].serial}.pdb"
    path.write_bytes(result)
    pdb = PDBFile(str(path))
    edge = frozenset(((*site, center), key(ion)))
    if edge not in chelate_contacts(pdb.topology, shell, pdb.positions):
        raise ValueError(f"{site}: proposed carbon does not satisfy bidentate geometry")
    return result, dict(site=site, atom=center, state=residue, residue=residue,
                        partner=key(ion), role="chelate-center")


def repair_donors(source, authorities, states, directory, decisions):
    """Use retained ring/amide/carboxylate atoms and a measured LINK distance."""
    record = DatRecord(description="Declared Zn/Ca coordinating protein atoms")
    if not {"ZN", "CA"}.intersection(authorities):
        return source, record
    lines, atoms = _parse_source(source)
    index = {key(a): a for a in atoms}
    ions = {k for k, a in index.items() if a.residue_name in {"ZN", "CA"} and
            a.residue_name in authorities and a.name == a.residue_name}
    missing = {}
    for line in lines:
        if not line.startswith("LINK  "):
            continue
        left = (line[21], line[22:26].strip(), line[26].strip(), line[12:16].strip())
        right = (line[51], line[52:56].strip(), line[56].strip(), line[42:46].strip())
        for donor, ion in ((left, right), (right, left)):
            if ion in ions and donor not in index:
                if donor in missing:
                    raise ValueError(f"{donor}: ambiguous missing donor declaration")
                missing[donor] = ion
    if not missing:
        return source, record
    groups = {}
    shell_view = source
    for donor, ion in missing.items():
        group = [a for k, a in index.items() if k[:3] == donor[:3]]
        if not group or any(a.alternate_location or a.element in {"H", "D"} or
                            float(lines[a.line_index][54:60]) != 1 for a in group):
            raise ValueError(f"{donor}: unresolved donor residue")
        residue = group[0].residue_name
        if set(CANONICAL_HEAVY_ATOMS.get(residue, ())) - {a.name for a in group} != {donor[-1]}:
            raise ValueError(f"{donor}: expected a single missing atom in a complete donor group")
        metal = index[ion].residue_name
        if residue == "HIS" and metal == "ZN" and donor[-1] in {"ND1", "NE2"}:
            if "HIP" in states:
                raise ValueError("declared damaged HIS=HIP conflicts with a coordinating neutral histidine")
            anchors = {"CG", "ND1", "CD2", "CE1", "NE2"} - {donor[-1]}
            state = "HIE" if donor[-1] == "ND1" else "HID"
        elif metal == "CA" and residue in {"ASP", "GLU", "ASN", "GLN"} and donor[-1].startswith("O") and donor[-1] != "O":
            short = residue in {"ASP", "ASN"}
            anchors = ({"CB", "CG", "OD1", "OD2"} if short else {"CG", "CD", "OE1", "OE2"})
            if residue in {"ASN", "GLN"}:
                anchors.remove("OD2" if short else "OE2")
                anchors.add("ND2" if short else "NE2")
            anchors.discard(donor[-1])
            state = residue
        else:
            raise ValueError(f"{donor}: unsupported missing {residue} donor to {metal}")
        if residue != "HIS" and residue not in states:
            raise ValueError(f"{donor}: residue state {residue} not admitted")
        groups[donor] = residue, state, sorted(anchors)
        # Placeholder is only for the existing strict LINK identity parser.
        # Its position is never used in fitting or in coordination validation.
        ls, ats = _parse_source(shell_view)
        shell_view = insert_atoms(ls, ats, [a for a in ats if key(a)[:3] == donor[:3]],
                                  {donor[-1]: group[0].position})
    distances = {}
    for link in parse_declared_links(*_parse_source(shell_view)):
        ends = []
        for ref in (link.left, link.right):
            r = ref.component
            ends.append((r.chain_id, r.sequence_number, r.insertion_code, ref.name))
        for donor, ion in (ends, ends[::-1]):
            if donor in missing:
                if missing[donor] != ion or link.reported_distance is None:
                    raise ValueError(f"{donor}: conflicting or unmeasured coordination")
                distances[donor] = link.reported_distance
    for donor, ion in missing.items():
        residue, state, anchors = groups[donor]
        # The HIP authority supplies histidine ring heavy geometry only; no
        # HIP proton or charge is imported into this neutral coordination state.
        geom_state = "HIP" if residue == "HIS" else residue
        graph = authority(residue, geom_state, *donor[:3]).state.graph
        ideal = {a.name: np.array(a.ideal_position) for a in graph.atoms}
        ref = np.array([ideal[n] for n in anchors])
        fixed = np.array([index[(*donor[:3], n)].position for n in anchors])
        if min(np.linalg.matrix_rank(p - p.mean(axis=0)) for p in (ref, fixed)) < 2:
            raise ValueError(f"{donor}: degenerate donor anchors")
        fit = SVDSuperimposer()
        fit.set(fixed, ref)
        fit.run()
        rot, trans = fit.get_rotran()
        start = ideal[donor[-1]] @ rot + trans
        spans = np.linalg.norm(ref - ideal[donor[-1]], axis=1)
        metal_xyz = np.array(index[ion].position)
        center = fixed.mean(axis=0)
        normal = np.linalg.svd(fixed-center)[2][-1]

        def residual(p, fixed=fixed, spans=spans, start=start, metal_xyz=metal_xyz,
                     distance=distances[donor], center=center, normal=normal):
            return np.r_[(np.linalg.norm(fixed-p, axis=1)-spans)/0.05,
                         (np.linalg.norm(p-metal_xyz)-distance)/0.015,
                         np.dot(p-center, normal)/0.012, (p-start)/0.10]

        result = least_squares(residual, start, bounds=(start-0.4, start+0.4))
        if not result.success or not np.isfinite(result.x).all():
            raise ValueError(f"{donor}: donor fit did not converge")
        pos = tuple(np.round(result.x, 3))
        ls, ats = _parse_source(source)
        source = insert_atoms(ls, ats, [a for a in ats if key(a)[:3] == donor[:3]], {donor[-1]: pos})
        record.added_atoms.append(dict(chain=donor[0], resid=donor[1], icode=donor[2],
                                       atom=donor[-1], resname=residue, element=donor[-1][0]))
        if residue == "HIS":
            if record.variant_overrides is None:
                record.variant_overrides = {}
            record.variant_overrides[":".join(donor[:3])] = state
        decisions.append(dict(site=donor[:3], atom=donor[-1], residue=residue, state=state,
                              partner=ion, measured=distances[donor], fitted=math.dist(pos, metal_xyz)))
    ls, ats = _parse_source(source)
    checked = Path(directory) / "donor-checkpoint.pdb"
    checked.write_bytes(source)
    for ion in set(missing.values()):
        group = [a for a in ats if key(a)[:3] == ion[:3]]
        shell = coordination(ls, ats, group, authorities[index[ion].residue_name])
        for donor, partner in missing.items():
            if ion != partner:
                continue
            residue, state, _ = groups[donor]
            atom = next(a for a in ats if key(a) == donor)
            findings = audit(str(checked), residue, "HIP" if residue == "HIS" else state,
                             donor[:3], {donor[-1]: atom.position}, coordination=shell)
            if findings:
                raise ValueError(f"{donor}: donor geometry refused: {findings}")
    return source, record
