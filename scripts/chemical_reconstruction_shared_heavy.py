"""Build only named heavy atoms for the common prepare pipeline, in retained context."""
import json
import sys
from pathlib import Path

from openmm import NonbondedForce, unit
from openmm.app import ForceField, PDBFile

from dvbfixer.ccd import load_ccd_component
from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source
from dvbfixer.chemical_reconstruction.source_preparation import prepare_source
from dvbfixer.ffutils.dat import DatRecord
from dvbfixer.ffutils.variants import VARIANT_TO_PARENT
from dvbfixer.model.diffusion.protein_atoms import CANONICAL_HEAVY_ATOMS
from dvbfixer.pdb_component_reconstruction import _component_ref
from dvbfixer.protein_completion.links import parse_declared_links
from scripts.chemical_reconstruction_backbone_file import (
    BACKBONE,
    insert_atoms,
    joint_backbone,
    repair_sidechain,
    terminal_oxygen,
    verify_backbone,
)
from scripts.chemical_reconstruction_donors import repair_chelate_center, repair_donors
from scripts.chemical_reconstruction_geometry_comparison import audit, topology
from scripts.chemical_reconstruction_metal import chelate_contacts, coordination, key
from scripts.chemical_reconstruction_singleton_lattice import search_singleton


def validate_shells(path, repairs, authorities, *, with_h=False):
    """Resolve shell identities from the PDB and distinguish metal contacts from bonds."""
    data = path.read_text().splitlines(True)
    if with_h:
        for i, line in enumerate(data):
            offsets = (17,) if line.startswith(("ATOM  ", "HETATM")) else (17, 47) if line.startswith("LINK  ") else ()
            for start in offsets:
                name = line[start:start+3]
                line = line[:start] + VARIANT_TO_PARENT.get(name, name) + line[start+3:]
            data[i] = line
    lines, atoms = _parse_source("".join(data).encode("ascii"))
    pdb = PDBFile(str(path))
    _, elements, graph = topology(str(path))
    index = {key(a): a for a in atoms}
    contacts = set()
    states = {}
    for ion in {tuple(r["partner"]) for r in repairs}:
        shell = coordination(lines, atoms, [a for a in atoms if key(a)[:3] == ion[:3]],
                             authorities[index[ion].residue_name])
        chelates = chelate_contacts(pdb.topology, shell, pdb.positions)
        for r in repairs:
            if tuple(r["partner"]) != ion:
                continue
            edge = frozenset(((*r["site"], r["atom"]), ion))
            if edge not in (chelates if r.get("role") == "chelate-center" else shell):
                raise ValueError(f"{edge}: repaired endpoint absent from validated shell")
        for edge in shell:
            donor, = edge - {ion}
            if donor in graph[ion]:
                raise ValueError(f"{edge}: unexpected covalent metal bond")
            if index[donor].residue_name == "HIS":
                states[":".join(donor[:3])] = "HIE" if donor[-1] == "ND1" else "HID"
                if with_h:
                    other = (*donor[:3], "NE2" if donor[-1] == "ND1" else "ND1")
                    if sum(elements[k] == "H" for k in graph[other]) != 1:
                        raise ValueError(f"{donor}: incorrect neutral histidine tautomer")
            if with_h and index[donor].residue_name != "HOH" and any(elements[k] == "H" for k in graph[donor]):
                raise ValueError(f"{donor}: coordinating donor unexpectedly protonated")
            if with_h and index[donor].residue_name in {"ASP", "GLU"} and donor[-1] != "O":
                carbon = (*donor[:3], "CG" if index[donor].residue_name == "ASP" else "CD")
                oxygens = [k for k in graph[carbon] if elements[k] == "O"]
                if len(oxygens) != 2 or any(elements[h] == "H" for k in oxygens for h in graph[k]):
                    raise ValueError(f"{carbon}: coordinated carboxylate is not deprotonated")
        contacts.update(shell | chelates)
    return contacts, states


def saved_metal_readback(path, proof):
    repairs = proof["repairs"]
    contacts, _ = validate_shells(path, repairs, load_ions(proof["declarations"]), with_h=True)
    if contacts != {frozenset(map(tuple, edge)) for edge in proof["contacts"]}:
        raise ValueError("published metal shell differs from the accepted heavy stage")
    xyz = topology(str(path))[0]
    for r in repairs:
        site = tuple(r["site"])
        state = "HIP" if r["residue"] == "HIS" else r["state"]  # Ring heavy geometry only.
        findings = audit(str(path), r["residue"], state, site, {r["atom"]: xyz[(*site, r["atom"])]},
                         coordination=contacts)
        if findings:
            raise ValueError(f"{site}: published metal repair failed local geometry: {findings}")
    pdb = PDBFile(str(path))
    xml = proof["ff_xmls"]
    if any("GLYCAM" in f for f in xml):
        from dvbfixer.ffutils import build_glycam_system
        ff = build_glycam_system(xml, pdb.topology, pdb.positions)
    else:
        ff = ForceField(*xml)
    system = ff.createSystem(pdb.topology)
    forces = [force for force in system.getForces() if isinstance(force, NonbondedForce)]
    if len(forces) != 1 or system.getNumParticles() != pdb.topology.getNumAtoms():
        raise ValueError("metal readback requires one nonbonded model and a complete particle map")
    from dvbfixer.prepare.hydrogen_contacts import key as topology_key

    ions = {tuple(r["partner"]) for r in repairs}
    for atom in pdb.topology.atoms():
        if topology_key(atom) in ions:
            charge = forces[0].getParticleParameters(atom.index)[0].value_in_unit(unit.elementary_charge)
            if abs(charge - 2.) > 1e-6:
                raise ValueError("force field does not assign the declared divalent ion charge")
    return system.getNumParticles()


def load_ions(declarations):
    return {name: load_ccd_component(Path(path), name, expected_sha256=digest)
            for name, path, digest in declarations}


def build(directory):
    source = (directory / "snapshot.pdb").read_bytes()
    sites = json.loads((directory / "mask.json").read_bytes())
    record = DatRecord(description="Chemical heavy atoms for shared prepare")
    evidence = []
    manifest = directory / "ions.json"
    declarations = json.loads(manifest.read_bytes()) if manifest.exists() else []
    ions = load_ions(declarations)
    repairs = []
    source, donors = repair_donors(source, ions, {row["residue"] for row in sites}, directory, repairs)
    allowed = {(*row["site"], a) for row in sites for a in row["atoms"]}
    if not donors.added_keys() <= allowed:
        raise ValueError("declared donor is not in the shared heavy mask")
    record.merge(donors)
    for i, row in enumerate(sites):
        lines, atoms = _parse_source(source)
        site = tuple(row["site"])
        name, mask = row["residue"], set(row["atoms"])
        group = [a for a in atoms if (a.chain_id, a.sequence_number, a.insertion_code) == site]
        if not group or {a.residue_name for a in group} != {name} or name not in CANONICAL_HEAVY_ATOMS:
            raise ValueError(f"{site}: expected one canonical target residue")
        observed = {a.name for a in group}
        repaired = {n for n in mask if (*site, n) in donors.added_keys()}
        if repaired:
            if mask != repaired or (name == "HIS" and row["state"] not in
                                    {"HIS", donors.variant_overrides[":".join(site)]}):
                raise ValueError(f"{site}: incompatible donor mask or protonation state")
            continue
        if name == "HIS" and row["state"] != "HIP":
            raise ValueError(f"{site}: unqualified damaged residue state {row['state']}")
        if mask - {"OXT"} != set(CANONICAL_HEAVY_ATOMS[name]) - observed or mask & observed:
            raise ValueError(f"{site}: declared and canonical missing atoms disagree")
        state = row["state"]
        details = {"site": site, "mask": sorted(mask)}
        main_mask = sorted(mask - {"OXT"})
        path = directory / f"site-{i}.pdb"
        if "CA" in ions:
            chelate = repair_chelate_center(source, row, ions["CA"], directory)
            if chelate is not None:
                source, repair = chelate
                repairs.append(repair)
                record.added_atoms.append(dict(chain=site[0], resid=site[1], icode=site[2],
                                               resname=name, atom=repair["atom"], element="C"))
                continue
        points = {}
        if BACKBONE.intersection(main_mask):
            if len(main_mask) == 1:
                atom, = main_mask
                path.write_bytes(insert_atoms(lines, atoms, group, {atom: group[0].position}))
                fixed = {k: v for k, v in topology(str(path))[0].items() if k != (*site, atom)}
                points, details["backbone"] = search_singleton(str(path), name, state, site, atom, fixed)
                if not points:
                    raise ValueError(f"{site}: backbone singleton refused")
            else:
                points, details["backbone"] = joint_backbone(path, lines, atoms, group, main_mask, site, name, state)
        elif main_mask:
            _, additions = repair_sidechain(source, directory, prepare_source(source), _component_ref(group[0]),
                                             name, state, main_mask, details)
            points = {o.identity.name: o.position for o in additions}
        if set(points) != set(main_mask):
            raise ValueError(f"{site}: incomplete proposal")
        if points:
            source = insert_atoms(lines, atoms, group, points)
        if "OXT" in mask:
            lines, atoms = _parse_source(source)
            group = [a for a in atoms if (a.chain_id, a.sequence_number, a.insertion_code) == site]
            source = insert_atoms(lines, atoms, group, {"OXT": terminal_oxygen(group, atoms, details)})
        for atom in sorted(mask):
            record.added_atoms.append(dict(chain=site[0], resid=site[1], icode=site[2],
                                           resname=name, atom=atom, element=atom[0]))
        evidence.append(details)
    candidate = directory / "candidate.pdb"
    candidate.write_bytes(source)
    repaired_lines, repaired_atoms = _parse_source(source)
    generated = record.added_keys()
    donor_edges = {frozenset(((*r["site"], r["atom"]), tuple(r["partner"])))
                   for r in repairs if r.get("role") != "chelate-center"}
    for link in parse_declared_links(repaired_lines, repaired_atoms):
        edge = frozenset((e.component.chain_id, e.component.sequence_number, e.component.insertion_code, e.name)
                         for e in (link.left, link.right))
        if edge & generated and link.record != "SSBOND" and edge not in donor_edges:
            raise ValueError(f"{edge}: shared heavy repair cannot invent a linked donor")
    contacts = set()
    if repairs:
        contacts, states = validate_shells(candidate, repairs, ions)
        record.variant_overrides = states or None
        (directory / "metal-proof.json").write_text(json.dumps(dict(declarations=declarations, repairs=repairs,
                                                    contacts=sorted(map(sorted, contacts)))))
    verify_backbone(candidate, record, coordination=contacts)
    record.save(directory / "candidate.dat")
    return evidence + repairs


if __name__ == "__main__":
    work = Path(sys.argv[1])
    try:
        if len(sys.argv) == 3:
            proof = json.loads((work / "metal-proof.json").read_bytes())
            decision = dict(status="accepted", particles=saved_metal_readback(Path(sys.argv[2]), proof))
        else:
            decision = dict(status="accepted", sites=build(work))
    except ValueError as exc:
        decision = dict(status="refused", reason=str(exc))
    (work / "decision.json").write_text(json.dumps(decision, indent=2))
    sys.exit(int(decision["status"] != "accepted"))
