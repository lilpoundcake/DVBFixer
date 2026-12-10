"""Private ff19SB protein/water protonation and independent on-disk system gate."""
import hashlib
import math
from dataclasses import replace
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from openmm import Vec3, unit
from openmm.app import ForceField, Modeller, PDBFile
from scripts.chemical_reconstruction_file_controls import atom_key, compose, inventory

from dvbfixer.chemical_reconstruction.contracts import Observation, Unit
from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source
from dvbfixer.domain.structure_identity import ExactAtomRef
from dvbfixer.ffutils.dat import DatRecord
from dvbfixer.ffutils.geometry import (
    assert_all_l,
    detect_misplaced_hydrogens,
    repair_misplaced_hydrogens,
)
from dvbfixer.ffutils.variants import build_variants_list, fix_lyn_hz_naming
from dvbfixer.model.diffusion.protein_atoms import CANONICAL_HEAVY_ATOMS
from dvbfixer.prepare.pipeline import _run_propka_reduce_variants
from dvbfixer.prepare.water import fit_triangle
from dvbfixer.protein_completion.links import parse_declared_links

XML = ("amber19/protein.ff19SB.xml", "amber19/tip3p.xml")


def key(atom):
    r = atom.residue
    return r.chain.id, r.id, r.insertionCode.strip(), atom.name


def bonds(topology):
    return {frozenset((key(a), key(b))) for a, b in topology.bonds()}


def _bind_input_names(pdb, fixed):
    """Map only a proven N-terminal H1 -> OpenMM H, in the working view."""
    parsed = {key(a): a for a in pdb.topology.atoms()}
    if len(parsed) != pdb.topology.getNumAtoms():
        raise ValueError("duplicate OpenMM input atom identity")
    missing, extra = fixed.keys() - parsed.keys(), parsed.keys() - fixed.keys()
    aliases = {}
    if missing or extra:
        edges = bonds(pdb.topology)
        xyz = pdb.positions.value_in_unit(unit.angstrom)
        for original in sorted(missing):
            canonical = (*original[:3], "H")
            if original[3] != "H1" or canonical not in extra:
                continue
            atom, observed = parsed[canonical], fixed[original]
            res = atom.residue
            if (res.name not in CANONICAL_HEAVY_ATOMS or res.name != observed.residue_name
                or res != next(res.chain.residues()) or observed.element != "H" or atom.element.symbol != "H"
                or atom.id != str(observed.serial)
                or frozenset((canonical, (*original[:3], "N"))) not in edges
                or tuple(round(v, 3) for v in xyz[atom.index]) != observed.position):
                continue
            aliases[original] = canonical
        if missing != aliases.keys() or extra != set(aliases.values()):
            raise ValueError("OpenMM input naming does not preserve exact source atoms: "
                             f"missing={sorted(missing)[:8]}, unexpected={sorted(extra)[:8]}")
    return {aliases.get(k, k): atom for k, atom in fixed.items()}, aliases


def fit_generated_water(model, ff, fixed):
    """Keep the proposed orientation; impose the loaded rigid-water triangle at fixed O."""
    water = [r for r in model.topology.residues() if r.name == "HOH"]
    if not water:
        return 0
    system = ff.createSystem(model.topology, rigidWater=True)
    lengths = {}
    for i in range(system.getNumConstraints()):
        a, b, d = system.getConstraintParameters(i)
        lengths[frozenset((a, b))] = d.value_in_unit(unit.nanometer)
    xyz = np.asarray(model.positions.value_in_unit(unit.nanometer))
    count = 0
    for residue in water:
        atoms = {a.name: a for a in residue.atoms()}
        if atoms.keys() != {"O", "H1", "H2"}:
            raise ValueError("unexpected water inventory")
        o, h, k = (atoms[n].index for n in ("O", "H1", "H2"))
        if key(atoms["H1"]) in fixed or key(atoms["H2"]) in fixed:
            continue
        oh, ok, hh = [lengths[frozenset(pair)] for pair in ((o, h), (o, k), (h, k))]
        if oh != ok or not 0 < hh < 2*oh:
            raise ValueError("invalid symmetric rigid-water constraints")
        fit_triangle(model.positions, xyz, o, h, k, oh, hh)
        count += 1
    return count


def reorient_generated_water(model, affected, fixed, *, require_clearance=False):
    """Try rigid rotations at fixed O for a clashing, fully generated water-H pair."""
    from scipy.spatial.transform import Rotation

    from dvbfixer.diagnose.geometry import VDW_RADII_ANGSTROM

    atoms = list(model.topology.atoms())
    xyz = np.array(model.positions.value_in_unit(unit.angstrom))

    def clearance(points, neighbors, radii):
        return np.min(np.linalg.norm(points[:, None, :] - neighbors, axis=2) - radii)

    changed = 0
    for r in model.topology.residues():
        if r.name != "HOH":
            continue
        h = [a for a in r.atoms() if a.element.symbol == "H"]
        if (
            len(h) != 2
            or not affected.intersection(key(a) for a in h)
            or any(key(a) in fixed for a in h)
        ):
            continue
        center = xyz[next(a.index for a in r.atoms() if a.name == "O")]
        near = [a for a in atoms if a.residue != r and math.dist(center, xyz[a.index]) < 5.0]
        neighbors = xyz[[a.index for a in near]]
        radii = [VDW_RADII_ANGSTROM.get(a.element.symbol.upper(), 1.7) for a in near]
        indices = [a.index for a in h]
        offsets = xyz[indices] - center

        best, score = xyz[indices], clearance(xyz[indices], neighbors, radii)
        for rotation in Rotation.create_group("I"):
            candidate = np.round(center + rotation.apply(offsets), 3)
            value = clearance(candidate, neighbors, radii)
            if value > score + 0.001:
                best, score = candidate, value
        if require_clearance and score <= VDW_RADII_ANGSTROM["H"] - .9 + .002:
            continue
        if not np.array_equal(best, xyz[indices]):
            for i, point in zip(indices, best, strict=True):
                model.positions[i] = Vec3(*point) * unit.angstrom
                xyz[i] = point
            changed += 1
    return changed


def reorient_generated_hydroxyl(model, findings, fixed):
    """Scan only the C–O rotor at a clashing new alcohol hydrogen."""
    from collections import defaultdict

    from scipy.spatial.transform import Rotation

    from dvbfixer.diagnose.geometry import VDW_RADII_ANGSTROM

    affected = {(a.chain, a.resid, a.icode, a.atom) for m in findings for a in m.atoms}
    adjacent = defaultdict(set)
    for a, b in model.topology.bonds():
        adjacent[a].add(b)
        adjacent[b].add(a)
    xyz = np.array(model.positions.value_in_unit(unit.angstrom))
    changed = 0
    for h in model.topology.atoms():
        if (
            h.element.symbol != "H"
            or key(h) not in affected
            or key(h) in fixed
            or len(adjacent[h]) != 1
        ):
            continue
        (o,) = adjacent[h]
        if (
            o.element.symbol != "O"
            or len(adjacent[o]) != 2
            or o.residue.name not in {"SER", "THR", "TYR"}
        ):
            continue
        (c,) = adjacent[o] - {h}
        axis = xyz[o.index] - xyz[c.index]
        axis /= np.linalg.norm(axis)
        exempt = {h, o, c} | adjacent[c]
        neighbors = [
            a
            for a in model.topology.atoms()
            if a not in exempt and math.dist(xyz[a.index], xyz[o.index]) < 5.0
        ]
        if not neighbors:
            continue
        pts = xyz[[a.index for a in neighbors]]
        radii = [VDW_RADII_ANGSTROM.get(a.element.symbol.upper(), 1.7) for a in neighbors]
        candidates = np.round(
            xyz[o.index]
            + Rotation.from_rotvec(np.radians(np.arange(360))[:, None] * axis).apply(
                xyz[h.index] - xyz[o.index]
            ),
            3,
        )
        scores = np.min(np.linalg.norm(candidates[:, None, :] - pts, axis=2) - radii, axis=1)
        i = int(np.argmax(scores))
        if scores[i] > scores[0] + 0.001:
            xyz[h.index] = candidates[i]
            model.positions[h.index] = Vec3(*candidates[i]) * unit.angstrom
            changed += 1
    return changed


def clear_generated_h_contacts(model, fixed, added_heavy):
    """Resolve short H contacts to repairs by small rigid rotations of new H only."""
    from scipy.spatial import cKDTree
    from scipy.spatial.transform import Rotation

    from dvbfixer.diagnose.geometry import VDW_RADII_ANGSTROM

    if not added_heavy:
        return []
    atoms = list(model.topology.atoms())
    xyz = np.round(model.positions.value_in_unit(unit.angstrom), 3)
    graph = [set() for _ in atoms]
    for a, b in model.topology.bonds():
        graph[a.index].add(b.index)
        graph[b.index].add(a.index)
    tree = cKDTree(xyz)
    affected = set()
    for a in atoms:
        if key(a) not in added_heavy:
            continue
        excluded = {a.index}
        for _ in range(3):
            excluded |= {j for i in excluded for j in graph[i]}
        cutoff = VDW_RADII_ANGSTROM[a.element.symbol.upper()] + VDW_RADII_ANGSTROM["H"] - .9
        for j in tree.query_ball_point(xyz[a.index], cutoff):
            if j not in excluded and atoms[j].element.symbol == "H" and len(graph[j]) == 1:
                affected.update(graph[j])
    rotations = []
    water_h = set()
    for parent in sorted(affected):
        atom = atoms[parent]
        hydrogens = sorted(i for i in graph[parent] if atoms[i].element.symbol == "H")
        if atom.residue.name == "HOH":
            water_h.update(key(atoms[i]) for i in hydrogens)
            continue
        anchors = graph[parent] - set(hydrogens)
        if (len(anchors) != 1 or any(key(atoms[i]) in fixed for i in hydrogens)
                or not ((atom.element.symbol == "N" and len(hydrogens) == 3)
                        or (atom.element.symbol == "O" and atom.residue.name in {"SER", "THR", "TYR"}
                            and len(hydrogens) == 1))):
            continue
        anchor, = anchors
        # Every H in the rigid group has the same 1–3 bond exclusions.
        omit = graph[parent] | {parent} | graph[anchor]
        nearby = [i for i in tree.query_ball_point(xyz[parent], 6.) if i not in omit]
        if not nearby:
            continue
        limits = np.array([VDW_RADII_ANGSTROM.get(atoms[i].element.symbol.upper(), 1.7)
                           + VDW_RADII_ANGSTROM["H"] - .9 for i in nearby])
        axis = xyz[parent] - xyz[anchor]
        axis /= np.linalg.norm(axis)
        offsets = xyz[hydrogens] - xyz[parent]
        for angle in (sign * deg for deg in range(2, 31, 2) for sign in (-1, 1)):
            candidate = np.round(xyz[parent] + Rotation.from_rotvec(math.radians(angle)*axis).apply(offsets), 3)
            if np.all(np.linalg.norm(candidate[:, None, :] - xyz[nearby], axis=2) > limits + .002):
                for i, p in zip(hydrogens, candidate, strict=True):
                    xyz[i] = p
                    model.positions[i] = Vec3(*p) * unit.angstrom
                rotations.append(dict(parent=key(atom), degrees=angle, hydrogens=[key(atoms[i]) for i in hydrogens]))
                break
    if water_h:
        changed = reorient_generated_water(model, water_h, fixed, require_clearance=True)
        if changed:
            rotations.append(dict(reoriented_waters=changed))
    return rotations


def protonate(source, upstream, directory, ph, declared, report, sulfate_prmtop=None, *, ligand_templates=None,
              ligands=None, requested_variants=None, use_propka=True, use_reduce=True,
              his_default="HIE", cys_ss_pka=99.99):
    if not math.isfinite(ph) or not 0 <= ph <= 14:
        raise ValueError("pH outside supported range [0,14]")
    lines, atoms = _parse_source(source)
    allowed = set(CANONICAL_HEAVY_ATOMS) | {"HOH"}
    supplements = dict(ligand_templates or {})
    ligands = ligands or {}
    allowed.update(name for name, _, _ in ligands.values())
    extra_xml = None
    if sulfate_prmtop is not None:
        from scripts.chemical_reconstruction_sulfate_system import sulfate_xml, verify_sulfates

        with TemporaryDirectory(dir=directory) as tmp:
            snapshot = Path(tmp)/"sulfate.prmtop"
            snapshot.write_bytes(Path(sulfate_prmtop).read_bytes())
            report["sulfate_prmtop_sha256"] = hashlib.sha256(snapshot.read_bytes()).hexdigest()
            extra_xml = sulfate_xml(snapshot)
            supplements["SO4.xml"] = extra_xml
        allowed.add("SO4")
    if inventory(source) or any(a.residue_name not in allowed for a in atoms):
        raise ValueError("whole-H needs complete canonical protein and water; ligand parameterization is separate")
    fixed = {(a.chain_id, a.sequence_number, a.insertion_code, a.name): a for a in atoms}
    components = {k[:3]: atom_key(a).component for k, a in fixed.items()}
    if len(fixed) != len(atoms) or any(a.alternate_location or a.occurrence != 1 for a in atoms):
        raise ValueError("ambiguous PDB atom or residue identity")
    with TemporaryDirectory(dir=directory) as tmp:
        path = Path(tmp)/"checkpoint.pdb"
        path.write_bytes(source)
        pdb = PDBFile(str(path))
        base_bonds = bonds(pdb.topology)
        fixed, aliases = _bind_input_names(pdb, fixed)
        report["input_name_aliases"] = [{"source": old, "openmm": new} for old, new in aliases.items()]
        broken = []
        for edge in base_bonds:
            a, b = sorted(edge)
            if a[:3] != b[:3] and {a[-1], b[-1]} == {"C", "N"}:
                distance = math.dist(fixed[a].position, fixed[b].position)
                if not 1 <= distance <= 1.8:
                    broken.append((a, b, distance))
        if broken:
            report["invalid_peptide_bonds"] = sorted(broken)
            raise ValueError(f"{len(broken)} OpenMM peptide bonds incompatible with observed coordinates")
        coordination = set()
        metal_sites = {site for site, (name, _, _) in ligands.items() if name in {"ZN", "CA"}}
        for link in parse_declared_links(lines, atoms):
            edge = frozenset((a.component.chain_id, a.component.sequence_number, a.component.insertion_code, a.name)
                             for a in (link.left, link.right))
            edge = frozenset(aliases.get(k, k) for k in edge)
            if any(k[:3] in metal_sites for k in edge):
                if edge in base_bonds:
                    raise ValueError("nonbonded ion has a covalent topology edge")
                coordination.add(edge)
                continue
            if edge not in base_bonds:
                raise ValueError(f"{link.record} absent from OpenMM topology: {edge}")
        ss = [b for b in base_bonds if all(n[-1] == "SG" for n in b)]
        endpoints = {k[:3] for b in ss for k in b}
        if len(endpoints) != 2*len(ss):
            raise ValueError("ambiguous disulfide assignment")
        stages = {}
        decisions = _run_propka_reduce_variants(path, ph, None, stage_status=stages,
                                                use_propka=use_propka, use_reduce=use_reduce,
                                                his_default=his_default, cys_ss_pka=cys_ss_pka)
    report.update(ph=ph, engines=stages, forcefield=XML, disulfides=len(ss))
    if stages != {"propka": "completed" if use_propka else "disabled",
                  "reduce": "completed" if use_reduce else "disabled"}:
        raise ValueError(f"incomplete protonation engines: {stages}")
    variants = {(c, str(n), i): v for (c, n, i), v in decisions.items()}
    variants.update(dict.fromkeys(endpoints, "CYX"))
    for label,variant in (requested_variants or {}).items():
        site = tuple(label.split(":"))
        if (site in endpoints) != (variant=="CYX"):
            raise ValueError(f"{label}: requested state conflicts with disulfide connectivity")
        variants[site] = variant
    if any(v == "CYX" and k not in endpoints for k, v in variants.items()):
        raise ValueError("predicted disulfide state without a topology bond")
    prior = upstream or DatRecord()
    required = dict(declared)
    for k, state in declared.items():
        if state in {"HIP", "HID", "HIE"}:
            label = ":".join(k)
            if (requested_variants or {}).get(label, state) != state:
                raise ValueError(f"{label}: requested variant conflicts with declared {state}")
            variants[k] = state
    for label, v in (prior.variant_overrides or {}).items():
        parts = label.split(":")
        site = (parts[0], parts[1], parts[2].strip() if len(parts) == 3 else "")
        if site in declared and v != declared[site]:
            raise ValueError(f"{label}: upstream variant conflicts with bound state {declared[site]}")
        required[site] = v
    for k, name in required.items():
        residue = fixed.get((*k, "CA"))
        predicted = variants.get(k, residue.residue_name) if residue else None
        if predicted != name:
            raise ValueError(f"whole-H prediction conflicts with bound state: {k} requires {name}, "
                             f"whole-H selected {predicted}")
    ff = ForceField(*XML, *(StringIO(xml) for xml in supplements.values()))
    model = Modeller(pdb.topology, pdb.positions)
    model.addHydrogens(ff, pH=min(ph, 9.99), variants=build_variants_list(model.topology, variants))
    fit_generated_water(model, ff, fixed)
    repair_misplaced_hydrogens(model.topology, model.positions)
    fix_lyn_hz_naming(model.topology, variants)
    report["waters_fit_to_tip3p"] = fit_generated_water(model, ff, fixed)
    if ligands:
        from openmm import Context, LocalEnergyMinimizer, Platform, VerletIntegrator
        from scripts.chemical_reconstruction_ligand_system import ligand_clashes
        from scripts.chemical_reconstruction_metal import chelate_contacts

        chelates = (
            chelate_contacts(model.topology, coordination, model.positions)
            if coordination
            else set()
        )
        report["bidentate_carboxylate_contacts"] = sorted(sorted(pair) for pair in chelates)
        clashes = ligand_clashes(model.topology, model.positions, ligands, coordination | chelates)
        report["ligand_contacts_before_relax"] = [
            dict(overlap=m.value, atoms=[a.to_dict() for a in m.atoms]) for m in clashes
        ]
        if clashes:
            affected = {(a.chain, a.resid, a.icode, a.atom) for m in clashes for a in m.atoms}
            report["reoriented_generated_waters"] = reorient_generated_water(model, affected, fixed)
            clashes = ligand_clashes(
                model.topology, model.positions, ligands, coordination | chelates
            )
        from scipy.spatial import cKDTree

        model_atoms = list(model.topology.atoms())
        xyz = np.round(model.positions.value_in_unit(unit.angstrom), 3)
        affected = {(a.chain, a.resid, a.icode, a.atom) for m in clashes for a in m.atoms}
        for i, j in cKDTree(xyz).query_pairs(0.70):
            if model_atoms[i].residue != model_atoms[j].residue:
                affected.update((key(model_atoms[i]), key(model_atoms[j])))
        affected.update(
            key(f.h_atom) for f in detect_misplaced_hydrogens(model.topology, model.positions)
        )
        affected -= fixed.keys()
        if affected:
            local = ff.createSystem(model.topology, rigidWater=False, constraints=None)
            mobile = []
            for a in model.topology.atoms():
                if key(a) in affected and a.element.symbol == "H" and a.residue.name != "HOH":
                    mobile.append(a.index)
                else:
                    local.setParticleMass(a.index, 0)
            if mobile:
                context = Context(
                    local, VerletIntegrator(0.001), Platform.getPlatformByName("Reference")
                )
                context.setPositions(model.positions)
                LocalEnergyMinimizer.minimize(context, maxIterations=200)
                relaxed = context.getState(getPositions=True).getPositions()
                for i in mobile:
                    model.positions[i] = relaxed[i]
                report["relaxed_generated_hydrogens"] = len(mobile)
        remaining = ligand_clashes(
            model.topology, model.positions, ligands, coordination | chelates
        )
        if remaining:
            report["reoriented_generated_hydroxyls"] = reorient_generated_hydroxyl(
                model, remaining, fixed
            )
    # Test the actual PDB grid after the local H relaxation. A marginal
    # sibling separation can cross the cutoff on serialization.
    for atom in model.topology.atoms():
        if key(atom) not in fixed:
            p = model.positions[atom.index].value_in_unit(unit.angstrom)
            model.positions[atom.index] = Vec3(*(round(v, 3) for v in p)) * unit.angstrom
    report["rounded_h_repairs"] = repair_misplaced_hydrogens(model.topology, model.positions)
    report["repair_contact_rotations"] = clear_generated_h_contacts(
        model, fixed, {(a["chain"], a["resid"], a["icode"].strip(), a["atom"]) for a in prior.added_atoms
                       if a["element"] not in {"H", "D"}}
    )
    if ligands:
        final_xyz = np.round(model.positions.value_in_unit(unit.angstrom), 3)
        affected = {
            key(model_atoms[k])
            for i, j in cKDTree(final_xyz).query_pairs(0.70)
            if model_atoms[i].residue != model_atoms[j].residue
            for k in (i, j)
        }
        if affected:
            report["rounded_water_rotations"] = reorient_generated_water(model, affected, fixed)
    positions = model.positions.value_in_unit(unit.angstrom)
    generated = []
    seen = set()
    for a in model.topology.atoms():
        k = key(a)
        if k in seen:
            raise ValueError(f"duplicate atom after H placement: {k}")
        seen.add(k)
        xyz = positions[a.index]
        if k in fixed:
            # A zero-mass fixed atom can round through a single-precision
            # OpenMM Context. Its PDB coordinate must remain identical; the
            # writer always copies its original line, never this position.
            if tuple(round(v, 3) for v in xyz) != fixed[k].position:
                raise ValueError(f"whole-H would move an input atom at PDB precision: {k}")
        else:
            if a.element.symbol != "H" or k[:3] not in components:
                raise ValueError("non-hydrogen or new residue generated by whole-H")
            generated.append(Observation(ExactAtomRef(components[k[:3]], k[3]), "H",
                                         tuple(round(v, 3) for v in xyz), Unit.ANGSTROM))
    if not fixed.keys() <= seen:
        raise ValueError("selected protonation would remove or rename an input H")
    expected_bonds = bonds(model.topology)
    if {b for b in expected_bonds if b <= fixed.keys()} != base_bonds:
        raise ValueError("whole-H changed fixed-atom bonds")
    overrides = dict(prior.variant_overrides or {})
    overrides.update({":".join(k): v for k, v in variants.items() if not (k in required and k[2] == ""
                     and ":".join(k[:2]) in overrides)})
    provenance = replace(prior, variant_overrides=overrides or None)
    report["variants"] = overrides

    def direct_system(path):
        final = PDBFile(str(path))
        if bonds(final.topology) != expected_bonds:
            raise ValueError("on-disk topology differs from protonated topology")
        assert_all_l(final.topology, final.positions)
        files = list(XML)
        for filename, xml in supplements.items():
            supplemental = path.parent/filename
            supplemental.write_text(xml)
            files.append(str(supplemental))
        system = ForceField(*files).createSystem(final.topology)
        if extra_xml:
            report["verified_sulfates"] = verify_sulfates(system, final.topology)
        if ligands:
            from scripts.chemical_reconstruction_ligand_system import verify_ligands

            report["verified_ligands"] = verify_ligands(
                system, final.topology, final.positions, ligands, coordination | chelates
            )
            if coordination:
                saved_lines, saved_atoms = _parse_source(path.read_bytes())
                links = parse_declared_links(saved_lines, saved_atoms)
                saved = {
                    frozenset(
                        (
                            r.component.chain_id,
                            r.component.sequence_number,
                            r.component.insertion_code,
                            r.name,
                        )
                        for r in (link.left, link.right)
                    )
                    for link in links
                }
                if not coordination <= saved:
                    raise ValueError("saved ion coordination LINK missing")
                indices = {key(a): a for a in final.topology.atoms()}
                xyz = final.positions.value_in_unit(unit.angstrom)
                for edge in coordination:
                    (donor,) = (indices[k] for k in edge if k[:3] not in metal_sites)
                    if donor.element.symbol == "N" and any(
                        donor in pair and any(a.element.symbol == "H" for a in pair)
                        for pair in final.topology.bonds()
                    ):
                        raise ValueError("metal-coordinating nitrogen is protonated")
                report["nonbonded_coordination"] = [
                    dict(
                        atoms=sorted(edge),
                        distance_A=math.dist(*(xyz[indices[k].index] for k in edge)),
                    )
                    for edge in sorted(coordination, key=sorted)
                ]
            report["supplemental_forcefields"] = list(supplements)
        report["direct_system_particles"] = system.getNumParticles()
        findings = detect_misplaced_hydrogens(final.topology, final.positions)
        if findings:
            report["geometry_findings"] = [(key(f.h_atom), f.reason) for f in findings]
            raise ValueError(f"{len(findings)} misplaced hydrogens after rounding")
        if system.getNumParticles() != len(seen):
            raise ValueError("on-disk force-field particle count mismatch")

    return compose(directory, source, generated, upstream=provenance, validate_pdb=direct_system,
                   description="Private whole-protein protonation including inherited reconstruction ownership")
