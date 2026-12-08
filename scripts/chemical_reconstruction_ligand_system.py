"""CCD-authorized ligand hydrogens and GAFF2 templates for the private file driver."""

import math
from itertools import combinations
from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np
from openmm import NonbondedForce, unit
from rdkit import Chem
from scripts.chemical_reconstruction_ligand_file import (
    complete_isolated_bonds,
    occupied_label,
    retained_chloride,
)

from dvbfixer.ccd import ccd_to_all_atom_graph, load_ccd_component
from dvbfixer.chemical_reconstruction.ccd_authority import _molecule, verify_cip
from dvbfixer.chemical_reconstruction.measurement import angle_degrees
from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source
from dvbfixer.ffutils.dat import DatRecord
from dvbfixer.parametrize import _compute_resp_charges_pyscf
from dvbfixer.pdb_component_reconstruction import (
    _component_ref,
    _external_links,
    _format_generated_atom,
)


def hydrogen_positions(graph, group):
    observed = {a.name: np.array(a.position) for a in group}
    ideal = {a.name: np.array(a.ideal_position) for a in graph.atoms}
    heavy = {a.name: a.element for a in graph.atoms if a.element != "H"}
    if {a.name: a.element for a in group} != heavy or len(group) != len(heavy):
        raise ValueError("ligand checkpoint must contain the exact CCD heavy atoms")
    adjacent = {a: set() for a in ideal}
    for bond in graph.bonds:
        adjacent[bond.atom1].add(bond.atom2)
        adjacent[bond.atom2].add(bond.atom1)
    points = observed.copy()
    for h in ideal.keys() - heavy.keys():
        if len(adjacent[h]) != 1 or not adjacent[h] <= heavy.keys():
            raise ValueError("unsupported CCD hydrogen parent")
        (parent,) = adjacent[h]
        shell = {parent}
        while True:
            expanded = shell | {b for a in shell for b in adjacent[a] if b in heavy}
            anchors = sorted(expanded - {parent})
            local = np.array([ideal[a] - ideal[parent] for a in anchors])
            actual = np.array([observed[a] - observed[parent] for a in anchors])
            if len(anchors) >= 2 and min(np.linalg.matrix_rank(p) for p in (local, actual)) >= 2:
                break
            if expanded == shell:
                raise ValueError("insufficient CCD hydrogen orientation anchors")
            shell = expanded
        u, _, vt = np.linalg.svd(local.T @ actual)
        rot = u @ np.diag([1.0, 1.0, np.linalg.det(u @ vt)]) @ vt
        points[h] = np.round(observed[parent] + (ideal[h] - ideal[parent]) @ rot, 3)
    points = {name: tuple(map(float, xyz)) for name, xyz in points.items()}
    verify_cip(graph, points)
    for center, others in adjacent.items():
        for a, b in combinations(others, 2):
            if a in heavy and b in heavy:
                continue
            target, actual = (angle_degrees(p[a], p[center], p[b]) for p in (ideal, points))
            if abs(target - actual) > 12:
                raise ValueError(f"ligand CCD hydrogen angle failed at {center}")
    return points


def materialize_instance(source, graph, identity):
    lines, atoms = _parse_source(source)
    group = [a for a in atoms if _component_ref(a) == identity]
    if _external_links(lines, atoms, group):
        raise ValueError("ligand parameters require an isolated component")
    points = hydrogen_positions(graph, group)
    serial = max(
        [a.serial for a in atoms]
        + [int(l[6:11]) for l in lines if l.startswith("TER") and l[6:11].strip()]
    )
    ids = {a.name: a.serial for a in group}
    hydrogens, entries = [], []
    for atom in graph.atoms:
        if atom.element != "H":
            continue
        serial += 1
        k = identity
        hydrogens.append(
            _format_generated_atom(
                serial=serial,
                name=atom.name,
                element="H",
                position=points[atom.name],
                residue_name=graph.component_id,
                chain_id=k.chain_id,
                sequence_number=k.sequence_number,
                insertion_code=k.insertion_code,
            )
        )
        ids[atom.name] = serial
        entries.append(
            dict(
                chain=k.chain_id,
                resid=k.sequence_number,
                icode=k.insertion_code,
                atom=atom.name,
                resname=graph.component_id,
                element="H",
            )
        )
    i = group[-1].line_index + 1
    while i < len(lines) and lines[i].startswith("ANISOU"):
        i += 1
    lines[i:i] = hydrogens
    result = complete_isolated_bonds(lines,len(atoms)+len(entries),ids,[(b.atom1,b.atom2) for b in graph.bonds])
    return result, entries, points


def parameterize(graph, points, directory):
    from openff.toolkit import Molecule
    from openff.units import unit as offunit
    from openmmforcefields.generators import GAFFTemplateGenerator

    directory.mkdir()
    mol = _molecule(graph, points)
    reference = _molecule(graph, {atom.name: atom.ideal_position for atom in graph.atoms})
    for model in (mol, reference):
        Chem.AssignStereochemistryFrom3D(model)
    if any(b.GetStereo() != r.GetStereo() for b, r in zip(mol.GetBonds(), reference.GetBonds(), strict=True)):
        raise ValueError("observed ligand double-bond geometry conflicts with the CCD")
    path = directory / "ligand.sdf"
    Chem.MolToMolFile(mol, str(path))
    molecule = Molecule.from_rdkit(mol, hydrogens_are_explicit=True)
    expected = [a.element for a in graph.atoms]
    if [a.symbol.upper() for a in molecule.atoms] != expected or not np.allclose(
        molecule.conformers[0].m_as(offunit.angstrom), [points[a.name] for a in graph.atoms]
    ):
        raise ValueError("OpenFF changed CCD atom order")
    charges = np.asarray(_compute_resp_charges_pyscf(path, net_charge=graph.net_charge))
    if (
        not np.isfinite(charges).all()
        or len(charges) != len(expected)
        or abs(charges.sum() - graph.net_charge) > 1e-4
    ):
        raise ValueError("RESP charge inventory mismatch")
    # OpenMM matches residues by graph isomorphism, not atom names. Give
    # symmetry-equivalent atoms the same RESP charge before template export.
    ranks = np.array(Chem.CanonicalRankAtoms(mol, breakTies=False, includeChirality=True))
    for rank in set(ranks):
        charges[ranks == rank] = charges[ranks == rank].mean()
    molecule.partial_charges = charges * offunit.elementary_charge
    gen = GAFFTemplateGenerator(forcefield="gaff-2.11")
    root = ET.fromstring(gen.generate_residue_template(molecule))
    template = root.find("Residues/Residue")
    template.set("name", graph.component_id)
    mapping = {a.name: g.name for a, g in zip(molecule.atoms, graph.atoms, strict=True)}
    by_name = {}
    for atom in template.findall("Atom"):
        name = mapping[atom.get("name")]
        atom.set("name", name)
        by_name[name] = float(atom.get("charge"))
    if any(abs(by_name[a.name] - q) > 1e-6 for a, q in zip(graph.atoms, charges, strict=True)):
        raise ValueError("GAFF template changed RESP charges")
    for bond in template.findall("Bond"):
        for key in ("atomName1", "atomName2"):
            bond.set(key, mapping[bond.get(key)])
    return ET.tostring(root, encoding="unicode"), Path(gen.gaff_xml_filename).read_text(), by_name


def prepare_ligand_system(source, prior, declarations, directory, *, occupied=()):
    directory.mkdir()
    templates, expected = {}, {}
    record = prior or DatRecord()
    for name, cif, digest in declarations:
        component = load_ccd_component(Path(cif), name, expected_sha256=digest)
        lines, atoms = _parse_source(source)
        groups = dict.fromkeys(
            _component_ref(a) for a in atoms if a.residue_name == name
        )
        if not groups:
            raise ValueError("declared ligand absent from heavy checkpoint")
        if name in {"ZN", "CA"}:
            from scripts.chemical_reconstruction_metal import coordination

            for k in groups:
                coordination(lines, atoms, [a for a in atoms if _component_ref(a) == k], component)
                expected[k.chain_id, k.sequence_number, k.insertion_code] = (name, {name: 2.}, set())
            continue
        if name == "CL":
            for k in groups:
                retained_chloride(lines, atoms, [a for a in atoms if _component_ref(a) == k], component,
                                  occupied=occupied_label(k, name) in occupied)
                expected[k.chain_id, k.sequence_number, k.insertion_code] = (name, {"CL": -1.}, set())
            continue  # The loaded Amber water/ion XML already contains Cl-.
        if name == "PO4":
            from scripts.chemical_reconstruction_ligand_file import retained_phosphate

            for k in groups:
                retained_phosphate(lines, atoms, [a for a in atoms if _component_ref(a) == k], component)
        elif component.provisional_class != "A":
            raise ValueError("generic ligand parameters require isolated CCD Class A")
        graph = ccd_to_all_atom_graph(component)
        for i, k in enumerate(groups):
            source, entries, points = materialize_instance(source, graph, k)
            if record.merge(DatRecord(added_atoms=entries)) != len(entries):
                raise ValueError("overlapping ligand hydrogen ownership")
            if i == 0:
                try:
                    xml, base, charges = parameterize(graph, points, directory / name)
                except Exception as exc:
                    raise ValueError(f"{name} GAFF2/RESP parameterization failed: {exc}") from exc
                templates["gaff-2.11.xml"] = base
                templates[f"ligand-{name}.xml"] = xml
            expected[k.chain_id, k.sequence_number, k.insertion_code] = (
                name,
                charges,
                {frozenset((b.atom1, b.atom2)) for b in graph.bonds},
            )
    return source, record, templates, expected


def ligand_clashes(topology, positions, expected, coordination=()):
    from dvbfixer.diagnose.steric import steric_overlap_measurements_python
    return [m for m in steric_overlap_measurements_python(topology,positions,include_water=True)
            if m.value>=.9 and any((a.chain,a.resid,a.icode) in expected for a in m.atoms)
            and frozenset((a.chain,a.resid,a.icode,a.atom) for a in m.atoms) not in coordination]


def verify_ligands(system, topology, positions, expected, coordination=()):
    force = next(f for f in system.getForces() if isinstance(f, NonbondedForce))
    seen = set()
    for r in topology.residues():
        key = r.chain.id, r.id, r.insertionCode.strip()
        if key not in expected:
            continue
        name, charges, edges = expected[key]
        if (
            r.name != name
            or {a.name for a in r.atoms()} != charges.keys()
            or list(r.external_bonds())
            or {frozenset((a.name, b.name)) for a, b in r.internal_bonds()} != edges
        ):
            raise ValueError(f"{key}: on-disk ligand graph mismatch")
        for a in r.atoms():
            charge, sigma, epsilon = force.getParticleParameters(a.index)
            q = charge.value_in_unit(unit.elementary_charge)
            if not math.isclose(q, charges[a.name], abs_tol=1e-6):
                raise ValueError(f"{key}/{a.name}: on-disk ligand charge mismatch")
            if name in {"ZN", "CA", "CL"} and not (sigma.value_in_unit(unit.nanometer) > 0
                                                   and epsilon.value_in_unit(unit.kilojoule_per_mole) > 0):
                raise ValueError(f"{key}: ion lacks nonbonded size or well depth")
        seen.add(key)
    if seen != expected.keys():
        raise ValueError("missing parameterized ligand")
    for measurement in ligand_clashes(topology,positions,expected,coordination):
        raise ValueError(f"on-disk ligand severe clash: {measurement.atoms}, overlap {measurement.value:.3f} Å")
    return len(seen)
