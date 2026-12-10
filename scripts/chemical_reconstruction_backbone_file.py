"""Rebuild partial backbone masks and verified free C-terminal oxygens."""

import math
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from Bio.SVDSuperimposer import SVDSuperimposer
from openmm.app import PDBFile

from dvbfixer.chemical_reconstruction.contracts import Observation, Unit
from dvbfixer.chemical_reconstruction.measurement import angle_degrees
from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source
from dvbfixer.diagnose.chemistry import _BOND_LEN_WARN_FRAC, _CANONICAL_BOND_NM_BY_NAMES
from dvbfixer.diagnose.geometry import VDW_RADII_ANGSTROM
from dvbfixer.domain.structure_identity import ExactAtomRef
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
from scripts.chemical_reconstruction_file_controls import inventory
from scripts.chemical_reconstruction_geometry_comparison import (
    HEAVY_POLICY,
    audit,
    authority,
    topology,
)
from scripts.chemical_reconstruction_geometry_rescue import regularize
from scripts.chemical_reconstruction_single_gap import incoming_peptide_frame, unit
from scripts.chemical_reconstruction_singleton_lattice import search_singleton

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


def free_ends(lines, atoms, declared=(), *, fragments=None, observed_fragments=False):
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
    remaining = set(declared)
    for chain, residues in chains.items():
        last = next(reversed(residues))
        if residues[last] not in CANONICAL_HEAVY_ATOMS:
            continue
        group = [a for a in atoms if _component_ref(a) == last]
        label = f"{chain}:{last.sequence_number}" + (
            f":{last.insertion_code}" if last.insertion_code else ""
        )
        explicit = label in remaining
        i = group[-1].line_index + 1
        while i < len(lines) and lines[i].startswith("ANISOU"):
            i += 1
        terminated = i < len(lines) and lines[i].startswith("TER")
        if explicit:
            if (
                not terminated
                or any(
                    link.component_atom.name == "C" for link in _external_links(lines, atoms, group)
                )
            ):
                raise ValueError(f"{label}: declared free C-end needs TER and an unlinked carbonyl")
            remaining.remove(label)
        if any(a.name == "OXT" for a in group):
            continue
        if chain in seqres and not explicit:
            observed = [(int(r.sequence_number), r.insertion_code, n) for r, n in residues.items()]
            continuity = observed_peptide_continuity(lines, chain, [(n, i) for n, i, _ in observed])
            _, placement = _align_residues_to_reference(observed, seqres[chain], continuity)
            if (fragments is not None and terminated and placement and not placement.ambiguous
                    and not placement.substitutions and placement.end < len(seqres[chain])
                    and not any(link.component_atom.name == "C" for link in _external_links(lines, atoms, group))):
                fragments.append(dict(site=label, residue=residues[last],
                                      missing_suffix=len(seqres[chain]) - placement.end))
                if observed_fragments:
                    yield last, residues[last]
                    continue
            if (
                not placement
                or placement.ambiguous
                or placement.end != len(seqres[chain])
                or placement.substitutions
            ):
                continue
        elif not terminated:
            continue
        if any(link.component_atom.name == "C" for link in _external_links(lines, atoms, group)):
            continue
        yield last, residues[last]
    if remaining:
        raise ValueError(f"not final observed canonical C-ends: {sorted(remaining)}")


def terminal_oxygen(group, atoms, details=None):
    pos = {a.name: np.array(a.position) for a in group}
    if not {"CA", "C", "O"} <= pos.keys():
        raise ValueError("terminal OXT needs observed CA, C and O")
    c, ca, o = (pos[n] for n in ("C", "CA", "O"))
    co = np.linalg.norm(c - o)
    # A moderately stretched observed carbonyl still defines a direction.
    # Stop at diagnose's carbonyl outlier threshold, not its looser error tier.
    max_co = 10 * _CANONICAL_BOND_NM_BY_NAMES["C", "O"] * (1 + _BOND_LEN_WARN_FRAC)
    if not (
        1.4 <= np.linalg.norm(c - ca) <= 1.65
        and 1.15 <= co <= max_co
        and 105 <= angle_degrees(ca, c, o) <= 135
    ):
        a = group[0]
        raise ValueError(
            f"{a.chain_id}/{a.residue_name}{a.sequence_number}{a.insertion_code}: "
            f"invalid terminal carboxylate anchors (observed C–O {co:.3f} Å)"
        )
    if co > 1.35 and details is not None:
        a = group[0]
        details["anchor_warning"] = (
            f"{a.chain_id}/{a.residue_name}{a.sequence_number}{a.insertion_code}: "
            f"observed terminal C–O {co:.3f} Å exceeds 1.350 Å; kept fixed for OXT placement"
        )
    bisector = (c - ca) / np.linalg.norm(c - ca) + (c - o) / np.linalg.norm(c - o)
    direction = bisector / np.linalg.norm(bisector)
    normal = np.cross(ca - c, o - c)
    tangent = np.cross(normal / np.linalg.norm(normal), direction)
    contacts = []
    for a in atoms:
        if a in group and a.name in {"CA", "C", "O", "N", "CB", "HA", "HA2", "HA3"}:
            continue
        minimum = 1.52 + VDW_RADII_ANGSTROM.get(a.element.upper(), 1.7) - 0.9
        # Triangle inequality, including rounding of all three coordinates.
        if math.dist(c, a.position) <= 1.251 + minimum:
            contacts.append((a, minimum))

    best_margin = -math.inf
    # Keep the bisector first; then try nearest angular displacements first.
    # At the admitted CA-C-O angles, ±30° covers the allowed planar interval.
    offsets = [0.] + [sign * step / 4 for step in range(1, 121) for sign in (-1, 1)]
    for offset in offsets:
        theta = math.radians(offset)
        point = tuple(np.round(c + 1.25 * (math.cos(theta) * direction + math.sin(theta) * tangent), 3))
        # ff19SB ffbonded.itp: CX/CT-C-O2 117°, O2-C-O2 126°, C-O2 1.25 Å.
        if offset and any(
            abs(angle_degrees(anchor, c, point) - ideal) > HEAVY_POLICY.angle_tolerance_degrees
            for anchor, ideal in ((ca, 117.), (o, 126.))
        ):
            continue
        margin = math.inf
        for atom, minimum in contacts:
            separation = math.dist(point, atom.position)
            if separation - minimum < margin:
                margin = separation - minimum
                blocker, distance, cutoff = atom, separation, minimum
        if margin >= 0:
            if offset and details is not None:
                details.update(method="terminal-planar-angle-search", offset_degrees=offset)
            return point
        if margin > best_margin:
            best_margin = margin
            limiting_contact = (
                f"{blocker.chain_id}/{blocker.residue_name}{blocker.sequence_number}"
                f"{blocker.insertion_code}/{blocker.name}: {distance:.3f} Å < {cutoff:.3f} Å"
            )
    raise ValueError(f"OXT planar search exhausted; best limiting contact {limiting_contact}")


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
    # When the complete phenyl group is missing, its first fitted orientation
    # can point into an occupied pocket. Try the other two staggered families
    # before refusing. Never rotate an observed ring atom or the fixed CB.
    if residue == "PHE" and set(mask) == {"CG", "CD1", "CD2", "CE1", "CE2", "CZ"}:
        from scipy.spatial.transform import Rotation

        cb = observed["CB"]
        axis = unit(cb - observed["CA"])
        for angle in (120, -120):
            rotation = Rotation.from_rotvec(math.radians(angle) * axis)
            rotated = {n: cb + rotation.apply(pos - cb) for n, pos in starts.items()}
            points = regularize(fixed, elements, adj, residue, state, site, rotated, angle_guard=True)
            rounded = {n: tuple(np.round(p, 3)) for n, p in points.items()}
            issues = set()
            for candidate in (points, rounded):
                issues.update(audit(str(path), residue, state, site, candidate, fixed_context=fixed))
            attempts.append(dict(cb_rotation=angle, findings=sorted(issues)))
            if not issues:
                return rounded, dict(method="joint-phenyl-torsion", attempts=attempts)
    raise ValueError(f"{site}: joint geometry refused: {sorted(issues)}")


def disulfide_sulfur(lines, atoms, group, mask, site, directory):
    """Search the single CA–CB torsion for a declared fixed partner in the same frame."""
    from dvbfixer.protein_completion.links import parse_declared_links

    marker = (*site, "SG")
    if "SG" not in mask or not any(l.startswith("SSBOND") for l in lines):
        return None
    placeholder = insert_atoms(lines, atoms, group, {"SG": group[0].position})
    reference = _parse_source(placeholder)
    partners = set()
    declared = parse_declared_links(*reference)

    def key(ref):
        r = ref.component
        return r.chain_id, r.sequence_number, r.insertion_code, ref.name

    for link in declared:
        edge = {key(link.left), key(link.right)}
        if marker in edge:
            if link.record != "SSBOND":
                raise ValueError("missing SG has a non-disulfide link")
            partners.update(edge - {marker})
    if not partners:
        return None
    if len(partners) != 1 or set(mask) != {"SG"}:
        raise ValueError("single-SG repair requires one declared and observed partner")
    (partner,) = partners
    if any(
        partner in {key(l.left), key(l.right)} and marker not in {key(l.left), key(l.right)}
        for l in declared
    ):
        raise ValueError("disulfide partner has another declared link")
    by_key = {(a.chain_id, a.sequence_number, a.insertion_code, a.name): a for a in atoms}
    if any(
        k not in by_key
        or by_key[k].alternate_location
        or float(lines[by_key[k].line_index][54:60]) != 1
        for k in (partner, (*partner[:3], "CB"))
    ):
        raise ValueError("incomplete or ambiguous disulfide partner")
    cb, ca, sg, other_cb = [
        np.array(by_key[k].position)
        for k in ((*site, "CB"), (*site, "CA"), partner, (*partner[:3], "CB"))
    ]
    axis = unit(ca - cb)
    lateral = unit(np.cross(axis, sg - cb))
    radial = np.cross(lateral, axis)
    graph = authority("CYS", "CYS", *site).state.graph
    ideal = {a.name: a.ideal_position for a in graph.atoms}
    theta = np.radians(angle_degrees(ideal["SG"], ideal["CB"], ideal["CA"]))
    length = math.dist(ideal["SG"], ideal["CB"])
    candidates = []
    for phi in np.radians(np.arange(360)):
        p = tuple(
            np.round(
                cb
                + length
                * (
                    np.cos(theta) * axis
                    + np.sin(theta) * (np.cos(phi) * radial + np.sin(phi) * lateral)
                ),
                3,
            )
        )
        d = math.dist(p, sg)
        if not 1.95 <= d <= 2.15:
            continue
        angles = (angle_degrees(cb, p, sg), angle_degrees(p, sg, other_cb))
        if all(90 <= v <= 117 for v in angles):
            candidates.append((abs(d - 2.03) / 0.05 + sum(abs(v - 104) / 10 for v in angles), p))
    with TemporaryDirectory(dir=directory) as tmp:
        for i, (_, p) in enumerate(sorted(candidates)):
            path = Path(tmp) / f"ss-{i}.pdb"
            path.write_bytes(insert_atoms(lines, atoms, group, {"SG": p}))
            _, _, adj = topology(str(path))
            if (
                adj[marker] - {(*site, "CB")} != {partner}
                or adj[partner] - {(*partner[:3], "CB")} != {marker}
                or audit(str(path), "CYS", "CYS", site, {"SG": p})
            ):
                continue
            return p, partner
    raise ValueError("no SG torsion satisfied the declared disulfide and local geometry")


def repair_sidechain(source, directory, preparation, identity, residue, state, mask, evidence):
    """Audit the sidechain proposal in context; retry without a PDBFixer start."""
    from scripts.chemical_reconstruction_geometry_rescue import rescue
    from scripts.chemical_reconstruction_sidechain_only import sidechain_site

    site = identity.chain_id, identity.sequence_number, identity.insertion_code
    lines, atoms = _parse_source(source)
    group = [a for a in atoms if _component_ref(a) == identity]
    if any(a.alternate_location or float(lines[a.line_index][54:60]) != 1 for a in group):
        raise ValueError("ambiguous or partial occupancy at sidechain target")
    expected_names = set(CANONICAL_HEAVY_ATOMS[residue]) | {"OXT"}
    # For a plane defined by three retained atoms, an out-of-plane fourth
    # retained atom is a lower bound no position of a missing atom can fix.
    # Avoid an unproductive lattice search while keeping the original limit.
    if residue in {"PHE", "TYR", "TRP", "HIS"}:
        from dvbfixer.chemical_reconstruction.contracts import ConstraintKind

        observed = {a.name: np.array(a.position) for a in group}
        for constraint in authority(residue, state, *site).constraints(
                minimum_volume=.05, planar_tolerance_angstrom=.05):
            names = [ref.name for ref in constraint.atoms]
            if (constraint.kind != ConstraintKind.PLANARITY or not set(mask).intersection(names)
                    or not set(names[:3]) <= observed.keys()):
                continue
            a, b, c = (observed[n] for n in names[:3])
            normal = unit(np.cross(b-a, c-a))
            for n in names[3:]:
                if n in observed:
                    deviation = abs(float(np.dot(observed[n]-a, normal)))
                    if deviation > constraint.upper:
                        raise ValueError(f"{site}: fixed {n} is {deviation:.4f} Å outside the plane "
                                         f"of fixed {names[:3]} (limit {constraint.upper:.4f} Å)")
    observed_h = [a for a in group if a.element == "H"]
    fixed_hydroxyl = None
    if any(a.name not in expected_names or a.element != a.name[0] for a in group if a.element != "H"):
        raise ValueError("heavy sidechain repair requires canonical observed heavy atoms at the target")
    if observed_h:
        # Inspect the incomplete source, before any candidate has been inserted.
        # An orphan H cannot establish its own parent from a guessed coordinate.
        with TemporaryDirectory(dir=directory) as tmp:
            path = Path(tmp) / "observations.pdb"
            path.write_bytes(source)
            coords, _, neighbors = topology(str(path))
            for hydrogen in observed_h:
                marker = (*site, hydrogen.name)
                bonded = neighbors.get(marker, set())
                hydroxyl = {"THR": ("OG1", "HG1"), "SER": ("OG", "HG")}.get(residue)
                if (not bonded and hydroxyl and hydrogen.name == hydroxyl[1]
                        and hydroxyl[0] in mask and "CB" not in mask):
                    fixed_hydroxyl = hydroxyl
                    continue
                if len(bonded) != 1:
                    raise ValueError(f"{marker}: observed H needs one surviving heavy parent")
                parent = next(iter(bonded))
                if (parent[:3] != site or parent[-1] not in expected_names
                        or not 0.7 <= math.dist(coords[parent], hydrogen.position) <= 1.5):
                    raise ValueError(f"{marker}: incompatible observed H parent")
    linked = disulfide_sulfur(lines, atoms, group, mask, site, directory)
    if linked is not None:
        point, partner = linked
        evidence.update(method="declared-disulfide-torsion", partner=partner)
        addition = Observation(ExactAtomRef(identity, "SG"), "S", point, Unit.ANGSTROM)
        return (addition,), (addition,)
    if any(link.component_atom.name in mask for link in _external_links(lines, atoms, group)):
        raise ValueError("missing sidechain anchor requires linkage-aware reconstruction")
    try:
        _, additions = sidechain_site(preparation, identity, residue, state, mask, evidence)
        start = {o.identity.name: o.position for o in additions}
    except ValueError as exc:
        evidence["initial_refusal"] = str(exc)
        start = None
    with TemporaryDirectory(dir=directory) as tmp:
        path = Path(tmp) / "candidate.pdb"
        path.write_bytes(
            insert_atoms(lines, atoms, group, start or dict.fromkeys(mask, group[0].position))
        )
        coords, elements, adj = topology(str(path))
        mobile = {(*site, n) for n in mask}
        if "SG" in mask and any(k[:3] != site for k in adj[*site, "SG"]):
            raise ValueError("cannot infer an unobserved SG partner from proposal coordinates")
        fixed = {k: v for k, v in coords.items() if k not in mobile}
        result = rescue(str(path), residue, state, site, [("sidechain", start)], fixed)
        evidence["geometry_attempts"] = result["attempts"]
        points = result["positions"]
        if points is None:
            points, details = joint_backbone(
                Path(tmp) / "joint.pdb", lines, atoms, group, mask, site, residue, state
            )
            evidence["joint"] = details
        if fixed_hydroxyl:
            from scipy.spatial.transform import Rotation

            oxygen, h = fixed_hydroxyl
            ref = {a.name: a.ideal_position for a in authority(residue, state, *site).state.graph.atoms}
            cb = np.array(fixed[(*site, "CB")])
            axis = unit(cb - fixed[(*site, "CA")])
            hpos = fixed[(*site, h)]
            reference_length = math.dist(ref[oxygen], ref[h])
            if math.dist(cb, hpos) > (math.dist(ref["CB"], ref[oxygen]) + reference_length
                                     + 2 * HEAVY_POLICY.bond_tolerance_angstrom):
                raise ValueError(f"{site}: observed hydroxyl H is unreachable from fixed CB")
            reference_angle = angle_degrees(ref["CB"], ref[oxygen], ref[h])
            # With only O missing in THR, the observed methyl fixes the CB
            # stereochemistry. Never rotate it to fit the measured hydroxyl.
            angles = (0, 120, -120) if residue == "SER" or "CG2" in mask else (0,)
            starts = [{n: cb + Rotation.from_rotvec(math.radians(a) * axis).apply(p - cb)
                       for n, p in points.items()} for a in angles]
            for trial in sorted(starts, key=lambda p: abs(math.dist(p[oxygen], hpos) - reference_length)):
                proposal = regularize(fixed, elements, adj, residue, state, site, trial,
                                      fixed_hydroxyl=fixed_hydroxyl, angle_guard=True)
                rounded = {n: tuple(np.round(p, 3)) for n, p in proposal.items()}
                if all(
                    abs(math.dist(p[oxygen], hpos) - reference_length) <= HEAVY_POLICY.bond_tolerance_angstrom
                    and abs(angle_degrees(cb, p[oxygen], hpos) - reference_angle) <= HEAVY_POLICY.angle_tolerance_degrees
                    and not audit(str(path), residue, state, site, p, fixed_context=fixed)
                    for p in (proposal, rounded)
                ):
                    points = rounded
                    evidence["fixed_hydroxyl"] = dict(oxygen=oxygen, hydrogen=h)
                    break
            else:
                raise ValueError(f"{site}: no heavy proposal satisfies the observed hydroxyl H")
        if "SG" in mask and any(
            k[-1] == "SG" and math.dist(v, points["SG"]) < 2.3 for k, v in fixed.items()
        ):
            raise ValueError("ambiguous nearby sulfur for newly placed SG")
    additions = tuple(
        Observation(ExactAtomRef(identity, n), n[0], tuple(points[n]), Unit.ANGSTROM) for n in mask
    )
    return additions, additions


def repair_backbone(source, directory, decisions, free_c_ends=(), *, fragments=None, observed_fragments=False):
    record = DatRecord(description="Backbone and free C-terminal heavy atoms")
    lines, atoms = _parse_source(source)
    cases = []
    for (r, residue), mask in inventory(source).items():
        if BACKBONE.intersection(mask):
            cases.append((r, residue, mask))
    cases.extend((r, name, ["OXT"]) for r, name in free_ends(
        lines, atoms, free_c_ends, fragments=fragments, observed_fragments=observed_fragments))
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
                details = {"method": "terminal-planar-carboxylate"}
                points = {name: terminal_oxygen(group, atoms, details)}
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


def verify_backbone(path, record, *, coordination=()):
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
            findings = audit(str(path), name, "HIP" if name == "HIS" else name, site, generated,
                             coordination=coordination)
            if findings:
                raise ValueError(f"{site}: composed backbone geometry failed: {findings}")
