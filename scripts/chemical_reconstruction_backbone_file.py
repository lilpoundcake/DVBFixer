"""Rebuild partial backbone masks and verified free C-terminal oxygens."""

import math
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from Bio.SVDSuperimposer import SVDSuperimposer
from openmm.app import PDBFile
from scripts.chemical_reconstruction_file_controls import inventory
from scripts.chemical_reconstruction_geometry_comparison import audit, authority, topology
from scripts.chemical_reconstruction_geometry_rescue import regularize
from scripts.chemical_reconstruction_single_gap import incoming_peptide_frame, unit
from scripts.chemical_reconstruction_singleton_lattice import search_singleton

from dvbfixer.chemical_reconstruction.measurement import angle_degrees
from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source
from dvbfixer.diagnose.geometry import VDW_RADII_ANGSTROM
from dvbfixer.ffutils.dat import DatRecord
from dvbfixer.ffutils.geometry import ChiralityError, assert_all_l
from dvbfixer.model.diffusion.protein_atoms import CANONICAL_HEAVY_ATOMS
from dvbfixer.pdb_component_reconstruction import (
    _component_ref,
    _external_links,
    _format_generated_atom,
    update_master_counts,
)
from dvbfixer.pdbutils.sequence_evidence import observed_peptide_continuity
from dvbfixer.renumber import _align_residues_to_reference, parse_seqres
from dvbfixer.terminal_caps import CAP_RESNAMES

BACKBONE = {"N", "CA", "C", "O"}


def insert_atoms(lines, atoms, group, points):
    a = group[0]
    serial = (
        max(
            [x.serial for x in atoms]
            + [int(l[6:11]) for l in lines if l.startswith("TER") and l[6:11].strip()]
        )
        + 1
    )
    rows = update_master_counts(
        lines, len(atoms) + len(points), sum(l.startswith("CONECT") for l in lines)
    ).copy()
    i = max(x.line_index for x in group) + 1
    while i < len(rows) and rows[i].startswith("ANISOU"):
        i += 1
    for offset, (name, xyz) in enumerate(points.items()):
        line = _format_generated_atom(
            serial=serial + offset,
            name=name,
            element=name[0],
            position=xyz,
            residue_name=a.residue_name,
            chain_id=a.chain_id,
            sequence_number=a.sequence_number,
            insertion_code=a.insertion_code,
        )
        rows.insert(i + offset, a.record + line[6:])
    return "".join(rows).encode("ascii")


def free_ends(lines, atoms):
    """Only add a carboxylate to the final observed protein residue of a chain."""
    chains = {}
    for a in atoms:
        if (
            a.residue_name in CANONICAL_HEAVY_ATOMS
            or a.record == "ATOM  "
            or a.residue_name in CAP_RESNAMES
        ):
            chains.setdefault(a.chain_id, {})[_component_ref(a)] = a.residue_name
    seqres = parse_seqres(lines)
    for chain, residues in chains.items():
        last = next(reversed(residues))
        if residues[last] not in CANONICAL_HEAVY_ATOMS:
            continue
        group = [a for a in atoms if _component_ref(a) == last]
        if any(a.name == "OXT" for a in group):
            continue
        if chain in seqres:
            observed = [(int(r.sequence_number), r.insertion_code, n) for r, n in residues.items()]
            continuity = observed_peptide_continuity(lines, chain, [(n, i) for n, i, _ in observed])
            _, placement = _align_residues_to_reference(observed, seqres[chain], continuity)
            if (
                not placement
                or placement.ambiguous
                or placement.end != len(seqres[chain])
                or placement.substitutions
            ):
                continue
        else:
            idx = group[-1].line_index + 1
            while idx < len(lines) and lines[idx].startswith("ANISOU"):
                idx += 1
            if idx >= len(lines) or not lines[idx].startswith("TER"):
                continue
        if any(link.component_atom.name == "C" for link in _external_links(lines, atoms, group)):
            continue
        yield last, residues[last]


def terminal_oxygen(group, atoms):
    pos = {a.name: np.array(a.position) for a in group}
    if not {"CA", "C", "O"} <= pos.keys():
        raise ValueError("terminal OXT needs observed CA, C and O")
    c, ca, o = (pos[n] for n in ("C", "CA", "O"))
    if not (
        1.4 <= np.linalg.norm(c - ca) <= 1.65
        and 1.15 <= np.linalg.norm(c - o) <= 1.35
        and 105 <= angle_degrees(ca, c, o) <= 135
    ):
        a = group[0]
        raise ValueError(f"{a.chain_id}/{a.residue_name}{a.sequence_number}{a.insertion_code}: "
                         "invalid terminal carboxylate anchors")
    bisector = (c - ca) / np.linalg.norm(c - ca) + (c - o) / np.linalg.norm(c - o)
    point = tuple(np.round(c + 1.25 * bisector / np.linalg.norm(bisector), 3))
    for a in atoms:
        if a in group and a.name in {"CA", "C", "O", "N", "CB", "HA", "HA2", "HA3"}:
            continue
        if (
            math.dist(point, a.position)
            < 1.52 + VDW_RADII_ANGSTROM.get(a.element.upper(), 1.7) - 0.9
        ):
            raise ValueError(
                f"OXT clashes with {a.chain_id}/{a.residue_name}{a.sequence_number}/{a.name}"
            )
    return point


def joint_backbone(path, lines, atoms, group, mask, site, residue, state):
    """Local template fits initialize one bounded solve over just the missing atoms."""
    graph = authority(residue, state, *site).state.graph
    ideal = {
        a.name: np.array(a.ideal_position)
        for a in graph.atoms
        if a.name in CANONICAL_HEAVY_ATOMS[residue]
    }
    observed = {a.name: np.array(a.position) for a in group if a.name in ideal}
    # Infer named bonds, never use placeholder coordinates as observations.
    if "SG" in mask:
        raise ValueError("joint backbone repair cannot infer a missing disulfide partner")
    path.write_bytes(insert_atoms(lines, atoms, group, dict.fromkeys(mask, group[0].position)))
    coords, elements, adj = topology(str(path))
    mobile = {(*site, n) for n in mask}
    if not mobile <= coords.keys() or set(elements.values()) - VDW_RADII_ANGSTROM.keys():
        raise ValueError("unresolved joint-repair atom names or contact radii")
    fixed = {k: v for k, v in coords.items() if k not in mobile}
    anchors = observed.copy()
    right_n = None
    for atom, partner in (("N", "C"), ("C", "N")):
        external = [k for k in adj[*site, atom] if k[:3] != site]
        if len(external) != 1 or external[0][-1] != partner:
            raise ValueError("joint reconstruction requires two identifiable peptide flanks")
        flank = external[0][:3]
        required = ("CA", "C", "O") if atom == "N" else ("N", "CA")
        flank_atoms = [
            a
            for a in atoms
            if (a.chain_id, a.sequence_number, a.insertion_code) == flank and a.name in required
        ]
        if (
            len(flank_atoms) != len(required)
            or any(
                a.alternate_location or float(lines[a.line_index][54:60]) != 1 for a in flank_atoms
            )
            or not all((*flank, n) in fixed for n in required)
        ):
            raise ValueError("incomplete joint-repair peptide flank")
        if atom == "N":
            n, ca = incoming_peptide_frame({k: np.array(fixed[*flank, k]) for k in required})
            anchors.setdefault("N", n)
            anchors.setdefault("CA", ca)
        else:
            right_n = np.array(fixed[*flank, "N"])
    starts = {}
    for name in mask:
        if name in anchors:
            starts[name] = anchors[name]
            continue
        # Expand by covalent distance so distal rotamers cannot dominate a
        # backbone fit (and vice versa for a mixed backbone/sidechain mask).
        shell = {name}
        while True:
            names = sorted(shell & anchors.keys())
            source = np.array([ideal[n] for n in names])
            target = np.array([anchors[n] for n in names])
            if len(names) >= 3 and all(
                np.linalg.matrix_rank(p - p.mean(axis=0)) >= 2 for p in (source, target)
            ):
                fit = SVDSuperimposer()
                fit.set(target, source)
                fit.run()
                rot, trans = fit.get_rotran()
                starts[name] = ideal[name] @ rot + trans
                break
            expanded = shell | {
                k[-1] for n in shell for k in adj[*site, n] if k[:3] == site and k[-1] in ideal
            }
            if shell == expanded:
                raise ValueError("insufficient noncollinear anchors for joint reconstruction")
            shell = expanded
    if "O" in mask:
        placement = observed | starts
        c = placement["C"]
        starts["O"] = c + 1.24 * unit(unit(c - placement["CA"]) + unit(c - right_n))
    attempts = []
    for angle_guard in (False, True):
        points = regularize(
            fixed, elements, adj, residue, state, site, starts, angle_guard=angle_guard
        )
        rounded = {n: tuple(np.round(p, 3)) for n, p in points.items()}
        issues = set()
        for candidate in (points, rounded):
            issues.update(audit(str(path), residue, state, site, candidate, fixed_context=fixed))
        attempts.append(dict(angle_guard=angle_guard, findings=sorted(issues)))
        if not issues:
            return rounded, dict(method="joint-template-regularization", attempts=attempts)
        if issues != {"angle"}:
            break
    raise ValueError(f"{site}: joint geometry refused: {sorted(issues)}")


def repair_backbone(source, directory, decisions):
    record = DatRecord(description="Backbone and free C-terminal heavy atoms")
    lines, atoms = _parse_source(source)
    cases = []
    for (r, residue), mask in inventory(source).items():
        if BACKBONE.intersection(mask):
            cases.append((r, residue, mask))
    cases.extend((r, name, ["OXT"]) for r, name in free_ends(lines, atoms))
    with TemporaryDirectory(dir=directory) as temp:
        for i, (r, residue, mask) in enumerate(cases):
            lines, atoms = _parse_source(source)
            group = [a for a in atoms if _component_ref(a) == r]
            if (
                r.alternate_location
                or r.occurrence != 1
                or any(float(lines[a.line_index][54:60]) != 1 for a in group)
            ):
                raise ValueError("backbone target has ambiguous identity or partial occupancy")
            name = mask[0]
            path = Path(temp) / f"topology-{i}.pdb"
            site = (r.chain_id, r.sequence_number, r.insertion_code)
            state = "HIP" if residue == "HIS" else residue
            if len(mask) > 1:
                points, details = joint_backbone(
                    path, lines, atoms, group, mask, site, residue, state
                )
            elif name == "OXT":
                points = {name: terminal_oxygen(group, atoms)}
                details = {"method": "terminal-planar-carboxylate"}
            else:
                # The record supplies only a named node to OpenMM for template
                # bond inference. Its temporary coordinates never enter the search.
                path.write_bytes(insert_atoms(lines, atoms, group, {name: group[0].position}))
                coords, _, _ = topology(str(path))
                fixed = {k: v for k, v in coords.items() if k != (*site, name)}
                result, details = search_singleton(str(path), residue, state, site, name, fixed)
                if not result:
                    raise ValueError(f"{site}/{name}: {details}")
                points = result
            source = insert_atoms(lines, atoms, group, points)
            for name in points:
                entry = dict(
                    chain=r.chain_id,
                    resid=r.sequence_number,
                    icode=r.insertion_code,
                    resname=residue,
                    atom=name,
                    element=name[0],
                )
                decisions.append({**entry, **details})
                record.added_atoms.append(entry)
    return source, record


def verify_backbone(path, record):
    """Audit the final coordinates, including additions from neighbouring sites."""
    groups = {}
    for row in record.added_atoms:
        site = (row["chain"], row["resid"], row["icode"])
        groups.setdefault((site, row["resname"]), set()).add(row["atom"])
    if not groups:
        return
    structure = PDBFile(str(path))
    try:
        assert_all_l(structure.topology, structure.positions)
    except ChiralityError as exc:
        raise ValueError(str(exc)) from exc
    _, atoms = _parse_source(path.read_bytes())
    coords, _, _ = topology(str(path))
    for (site, name), names in groups.items():
        if "OXT" in names:
            group = [a for a in atoms if (a.chain_id, a.sequence_number, a.insertion_code) == site]
            remaining = [a for a in group if a.name != "OXT"]
            predicted = terminal_oxygen(
                remaining, [a for a in atoms if a not in group or a.name != "OXT"]
            )
            if math.dist(coords[*site, "OXT"], predicted) > 0.002:
                raise ValueError(f"{site}: rounded OXT no longer matches terminal geometry")
        generated = {n: coords[*site, n] for n in names - {"OXT"}}
        if generated:
            findings = audit(str(path), name, "HIP" if name == "HIS" else name, site, generated)
            if findings:
                raise ValueError(f"{site}: composed backbone geometry failed: {findings}")
