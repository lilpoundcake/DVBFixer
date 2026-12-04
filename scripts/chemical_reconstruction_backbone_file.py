"""Rebuild single backbone holes and verified free C-terminal oxygens."""

import math
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from openmm.app import PDBFile
from scripts.chemical_reconstruction_file_controls import inventory
from scripts.chemical_reconstruction_geometry_comparison import audit, topology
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


def insert(lines, atoms, group, name, xyz):
    a = group[0]
    serial = (
        max(
            [x.serial for x in atoms]
            + [int(l[6:11]) for l in lines if l.startswith("TER") and l[6:11].strip()]
        )
        + 1
    )
    line = _format_generated_atom(
        serial=serial,
        name=name,
        element=name[0],
        position=xyz,
        residue_name=a.residue_name,
        chain_id=a.chain_id,
        sequence_number=a.sequence_number,
        insertion_code=a.insertion_code,
    )
    rows = update_master_counts(lines, len(atoms) + 1, sum(l.startswith("CONECT") for l in lines))
    i = max(x.line_index for x in group) + 1
    while i < len(rows) and rows[i].startswith("ANISOU"):
        i += 1
    rows.insert(i, a.record + line[6:])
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
        raise ValueError("invalid terminal carboxylate anchors")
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


def repair_backbone(source, directory, decisions):
    record = DatRecord(description="Backbone and free C-terminal heavy atoms")
    lines, atoms = _parse_source(source)
    cases = []
    for (r, residue), mask in inventory(source).items():
        if BACKBONE.intersection(mask):
            if len(mask) != 1:
                raise ValueError(f"{r}: combined backbone and other heavy-atom loss not supported")
            cases.append((r, residue, mask[0]))
    cases.extend((r, name, "OXT") for r, name in free_ends(lines, atoms))
    with TemporaryDirectory(dir=directory) as temp:
        for i, (r, residue, name) in enumerate(cases):
            lines, atoms = _parse_source(source)
            group = [a for a in atoms if _component_ref(a) == r]
            if (
                r.alternate_location
                or r.occurrence != 1
                or any(float(lines[a.line_index][54:60]) != 1 for a in group)
            ):
                raise ValueError("backbone target has ambiguous identity or partial occupancy")
            if name == "OXT":
                point = terminal_oxygen(group, atoms)
                details = {"method": "terminal-planar-carboxylate"}
            else:
                # The record supplies only a named node to OpenMM for template
                # bond inference. Its temporary coordinates never enter the search.
                path = Path(temp) / f"topology-{i}.pdb"
                path.write_bytes(insert(lines, atoms, group, name, group[0].position))
                coords, _, _ = topology(str(path))
                site = (r.chain_id, r.sequence_number, r.insertion_code)
                fixed = {k: v for k, v in coords.items() if k != (*site, name)}
                state = "HIP" if residue == "HIS" else residue
                result, details = search_singleton(str(path), residue, state, site, name, fixed)
                if not result:
                    raise ValueError(f"{site}/{name}: {details}")
                point = result[name]
            source = insert(lines, atoms, group, name, point)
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
