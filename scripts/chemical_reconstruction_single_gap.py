"""Private closure of unambiguously numbered, single internal SEQRES gaps."""

from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scripts.chemical_reconstruction_geometry_comparison import audit, authority, topology
from scripts.chemical_reconstruction_geometry_rescue import regularize

from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source
from dvbfixer.ffutils.dat import DatRecord
from dvbfixer.model.diffusion.protein_atoms import CANONICAL_HEAVY_ATOMS
from dvbfixer.pdb_component_reconstruction import _format_generated_atom, update_master_counts
from dvbfixer.pdbutils.sequence_evidence import observed_peptide_continuity
from dvbfixer.renumber import _align_residues_to_reference, parse_seqres


def unit(vector):
    length = np.linalg.norm(vector)
    if length < 1e-8:
        raise ValueError("degenerate gap anchor geometry")
    return vector / length


def frame(axis, toward):
    x = unit(axis)
    z = unit(np.cross(x, toward))
    return np.array([x, np.cross(z, x), z])


def incoming_peptide_frame(l):
    """Ideal trans N and CA inferred from a preceding CA/C/O plane (Å)."""
    n = l["C"] + 1.33 * unit(unit(l["C"] - l["CA"]) + unit(l["C"] - l["O"]))
    axis = unit(l["C"] - n)
    transverse = unit(np.cross(axis, np.cross(axis, l["CA"] - l["C"])))
    theta = np.radians(122)
    ca = n + 1.46 * (np.cos(theta) * axis + np.sin(theta) * transverse)
    return n, ca


def close_gap(lines, atoms, left, right, site, name, directory, decisions):
    if any(a.alternate_location or float(lines[a.line_index][54:60]) != 1 for a in left + right):
        raise ValueError("ambiguous or partial occupancy at gap anchor")
    l = {a.name: np.array(a.position) for a in left}
    r = {a.name: np.array(a.position) for a in right}
    if not {"CA", "C", "O"} <= l.keys() or not {"N", "CA"} <= r.keys() or "OXT" in l:
        raise ValueError("incomplete or terminated gap anchors")
    distance = np.linalg.norm(l["C"] - r["N"])
    if not 2 <= distance <= 5.9:
        raise ValueError("anchor distance incompatible with single-residue closure")
    state = "HIP" if name == "HIS" else name
    graph = authority(name, state, *site).state.graph
    ideal = {
        a.name: np.array(a.ideal_position)
        for a in graph.atoms
        if a.name in CANONICAL_HEAVY_ATOMS[name]
    }
    if ideal.keys() != set(CANONICAL_HEAVY_ATOMS[name]):
        raise ValueError("incomplete gap template")
    # Trans peptide plane of the left anchor sets N and the direction to CA.
    n, ca = incoming_peptide_frame(l)
    template = frame(ideal["N"] - ideal["CA"], ideal["C"] - ideal["CA"])
    target = frame(n - ca, r["N"] - ca)
    serial = max(
        [a.serial for a in atoms]
        + [int(l[6:11]) for l in lines if l.startswith("TER") and l[6:11].strip()]
    )
    index = right[0].line_index

    def render(points):
        rows = update_master_counts(
            lines, len(atoms) + len(points), sum(l.startswith("CONECT") for l in lines)
        )
        rows = rows.copy()
        for i, (atom, pos) in enumerate(points.items(), 1):
            line = _format_generated_atom(
                serial=serial + i,
                name=atom,
                element=atom[0],
                position=pos,
                residue_name=name,
                chain_id=site[0],
                sequence_number=site[1],
                insertion_code=site[2],
            )
            rows.insert(index + i - 1, "ATOM  " + line[6:])
        return "".join(rows).encode("ascii")

    with TemporaryDirectory(dir=directory) as tmp:
        for angle in (0, 60, -60, 120, -120, 180):
            t = np.radians(angle)
            rotated = frame(target[0], np.cos(t) * target[1] + np.sin(t) * target[2])
            start = {k: (v - ideal["CA"]) @ template.T @ rotated + ca for k, v in ideal.items()}
            path = Path(tmp) / f"{angle}.pdb"
            path.write_bytes(render(start))
            coords, elems, adj = topology(str(path))

            def valid_links(adjacency):
                actual = {
                    (k[-1], other)
                    for k, partners in adjacency.items()
                    if k[:3] == site
                    for other in partners
                    if other[:3] != site
                }
                expected = {
                    (atom, (a.chain_id, a.sequence_number, a.insertion_code, partner))
                    for atom, a, partner in (("N", left[0], "C"), ("C", right[0], "N"))
                }
                return actual == expected

            if not valid_links(adj):
                raise ValueError("gap template requires exactly two external peptide bonds")
            fixed = {k: v for k, v in coords.items() if k[:3] != site}
            try:
                result = regularize(fixed, elems, adj, name, state, site, start)
                pdb = render(result)
                final = Path(tmp) / f"final-{angle}.pdb"
                final.write_bytes(pdb)
                final_coords, _, final_adj = topology(str(final))
                if not valid_links(final_adj):
                    raise ValueError("external connectivity changed after closure")
                written = {k[-1]: v for k, v in final_coords.items() if k[:3] == site}
                issues = audit(str(final), name, state, site, written)
            except ValueError as exc:
                issues = [str(exc)]
            decisions.append(dict(site=site, residue=name, start_degrees=angle, findings=issues))
            if not issues:
                return pdb, [
                    dict(
                        chain=site[0],
                        resid=site[1],
                        icode=site[2],
                        atom=k,
                        resname=name,
                        element=k[0],
                    )
                    for k in written
                ]
    raise ValueError(f"{site}: no single-residue closure passed rounded geometry")


def fill_single_gaps(source, directory, decisions, *, intentional_deletions=()):
    record = DatRecord(description="Internal single-residue closure")
    lines, atoms = _parse_source(source)
    sequences = parse_seqres(lines)
    if not sequences:
        raise ValueError("single-gap closure needs a SEQRES reference")
    for chain, sequence in sequences.items():
        lines, atoms = _parse_source(source)
        groups = {}
        for a in atoms:
            if a.chain_id == chain and a.residue_name in CANONICAL_HEAVY_ATOMS:
                groups.setdefault(
                    (int(a.sequence_number), a.insertion_code, a.residue_name), []
                ).append(a)
        if not groups:
            continue
        ordered = list(groups)
        continuity = observed_peptide_continuity(lines, chain, [k[:2] for k in ordered])
        _, alignment = _align_residues_to_reference(ordered, sequence, continuity)
        if not alignment or alignment.ambiguous or alignment.substitutions:
            raise ValueError(f"unresolved SEQRES alignment in chain {chain}")
        for i, (a, b) in enumerate(zip(alignment.positions, alignment.positions[1:])):
            if b == a + 1:
                continue
            left, right = ordered[i : i + 2]
            numbered_gap = {(chain,str(n),"") for n in range(left[0]+1,right[0])}
            if numbered_gap and len(numbered_gap)==b-a-1 and numbered_gap <= set(intentional_deletions):
                decisions.append(dict(after=left,chain=chain,status="retained-intentional-deletion"))
                continue
            if (
                b != a + 2
                or right[0] != left[0] + 2
                or left[1]
                or right[1]
                or continuity[i] is not False
            ):
                raise ValueError(f"unsupported gap in chain {chain} after {left}")
            site = (chain, str(left[0] + 1), "")
            lines, atoms = _parse_source(source)
            if any((p.chain_id, p.sequence_number, p.insertion_code) == site for p in atoms):
                raise ValueError("gap identity already occupied")
            flanks = [
                [
                    p
                    for p in atoms
                    if p.chain_id == chain
                    and (int(p.sequence_number), p.insertion_code, p.residue_name) == k
                ]
                for k in (left, right)
            ]
            if any(
                l.startswith(("TER", "ATOM  ", "HETATM", "MODEL", "ENDMDL"))
                for l in lines[flanks[0][-1].line_index + 1 : flanks[1][0].line_index]
            ):
                raise ValueError("cannot close gap across explicit segment boundary")
            name = sequence[a + 1]
            if name not in CANONICAL_HEAVY_ATOMS:
                raise ValueError("gap residue is not canonical")
            source, added = close_gap(lines, atoms, *flanks, site, name, directory, decisions)
            record.added_atoms.extend(added)
    return source, record
