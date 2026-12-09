"""CCD-bound ligand stage for the private whole-file reconstruction driver."""
import math
from collections import Counter
from itertools import combinations

from scripts.chemical_reconstruction_carbonyl import local_terminal_atom

from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source
from dvbfixer.domain.structure_identity import ExactAtomRef
from dvbfixer.ffutils.dat import DatRecord
from dvbfixer.model.diffusion.protein_atoms import CANONICAL_HEAVY_ATOMS
from dvbfixer.pdb_component_reconstruction import (
    _component_ref,
    _external_links,
    reconstruct_pdb_component,
    update_master_counts,
)


def occupied_label(r, name):
    return f"{r.chain_id}:{r.sequence_number}:{r.insertion_code}:{name}"


def retained_phosphate(lines, atoms, group, component):
    """A complete, isolated orthophosphate with the declared PO4(3-) graph."""
    from dvbfixer.chemical_reconstruction.measurement import angle_degrees

    oxygen = {"O1", "O2", "O3", "O4"}
    expected = {"P": "P", **dict.fromkeys(oxygen, "O")}
    if (component.ambiguous or component.formal_charge != -3 or component.component_id != "PO4"
            or {a.name: a.element for a in component.atoms} != expected
            or len(component.bonds) != 4 or {frozenset((b.atom1,b.atom2)) for b in component.bonds}
            != {frozenset(("P", o)) for o in oxygen}):
        raise ValueError("phosphate requires an explicit orthophosphate trianion CCD")
    if (len(group) != 5 or {a.name:a.element for a in group} != expected
            or any(a.alternate_location for a in group) or _external_links(lines, atoms, group)):
        raise ValueError("orthophosphate retention requires all five isolated heavy atoms")
    xyz = {a.name: a.position for a in group}
    if (any(not 1.4 <= math.dist(xyz["P"],xyz[o]) <= 1.7 for o in oxygen)
            or any(abs(angle_degrees(xyz[a],xyz["P"],xyz[b])-109.47)>12 for a,b in combinations(oxygen,2))):
        raise ValueError("observed orthophosphate outside tetrahedral geometry")


def retained_chloride(lines, atoms, group, component, *, occupied=False):
    """Admit only an observed isolated Cl-; never generate an ion position."""
    if (component.component_id != "CL" or component.formal_charge != -1 or component.bonds
        or component.ambiguous or [(a.name, a.element, a.formal_charge) for a in component.atoms]
        != [("CL", "CL", -1)]):
        raise ValueError("chloride context requires a pinned single-atom Cl- dictionary")
    atom = group[0]
    label = f"{atom.chain_id}/CL{atom.sequence_number}{atom.insertion_code}"
    occupancy = float(lines[atom.line_index][54:60])
    occupancy_ok = 0 < occupancy < 1 if occupied else occupancy == 1
    if (len(group) != 1 or atom.name != "CL" or atom.element != "CL" or atom.alternate_location
        or not occupancy_ok
        or lines[atom.line_index][78:80].strip() not in ("", "1-")):
        raise ValueError(f"{label}: chloride retention requires one full-occupancy unambiguous Cl-")
    if _external_links(lines, atoms, group):
        raise ValueError(f"{label}: linked chloride is not isolated context")
    for other in atoms:
        if other is atom:
            continue
        # Refuse potential undocumented coordination or covalent attachment.
        cutoff = 2.3 if other.element in {"C", "N", "O", "P", "S", "F", "CL", "BR", "I"} else 4.
        if other.element not in {"H", "D"} and math.dist(atom.position, other.position) < cutoff:
            raise ValueError(f"{label}: close {other.element} contact; chloride isolation unverified")


def complete_isolated_bonds(lines, count, ids, edges):
    """Keep existing records; add only missing edges of the declared component."""
    expected = {tuple(sorted((ids[a],ids[b]))) for a,b in edges}
    existing = set()
    selected = set(ids.values())
    for line in lines:
        if line.startswith("CONECT"):
            numbers = [int(line[i:i+5]) for i in range(6,len(line.rstrip()),5) if line[i:i+5].strip()]
            if numbers and numbers[0] in selected:
                existing.update(tuple(sorted((numbers[0],v))) for v in numbers[1:])
    if existing-expected:
        raise ValueError("isolated ligand connectivity conflicts with declared graph")
    bonds = [f"CONECT{a:5d}{b:5d}\n" for a,b in sorted(expected-existing)]
    rows = update_master_counts(lines,count,sum(l.startswith("CONECT") for l in lines)+len(bonds)).copy()
    end = next((i for i,l in enumerate(rows) if l.startswith("MASTER") or l.strip()=="END"),len(rows))
    rows[end:end] = bonds
    return "".join(rows).encode("ascii")


def repair_ligands(source, authorities, decisions, *, local=False, retain_sulfate=False, occupied=()):
    _, atoms = _parse_source(source)
    targets = dict.fromkeys((_component_ref(a), a.residue_name) for a in atoms
                            if a.residue_name not in CANONICAL_HEAVY_ATOMS and a.residue_name != "HOH")
    record = DatRecord(description="Authorized ligand heavy atoms")
    if retain_sulfate:
        from scripts.chemical_reconstruction_sulfate_system import repair_sulfate_oxygen
        sulfates = [r for r, name in targets if name == "SO4"]
        if not sulfates:
            raise ValueError("sulfate parameters supplied without a sulfate")
        for r in sulfates:
            source,added = repair_sulfate_oxygen(source,r)
            if added:
                record.added_atoms.append(added)
                decisions.append(dict(method="sulfate-tetrahedron",**added))
            del targets[r, "SO4"]
    names = {name for _, name in targets}
    unused = set(occupied) - {occupied_label(r, name) for r, name in targets}
    if unused or len(set(occupied)) != len(occupied):
        raise ValueError(f"unmatched or duplicate occupied-component declaration: {sorted(unused)}")
    if names != authorities.keys():
        raise ValueError(f"CCD declarations differ from input: missing {sorted(names-authorities.keys())}, "
                         f"unused {sorted(authorities.keys()-names)}")
    for r, name in targets:
        component = authorities[name]
        old_lines, old_atoms = _parse_source(source)
        selected = {a.serial: a for a in old_atoms if _component_ref(a) == r}
        label = occupied_label(r, name)
        present = label in occupied
        if present:
            partial = {a.name:float(old_lines[a.line_index][54:60]) for a in selected.values()
                       if float(old_lines[a.line_index][54:60]) != 1}
            values = set(partial.values())
            if (len(values) != 1 or not 0 < next(iter(values)) < 1
                    or any(a.alternate_location for a in selected.values())):
                raise ValueError(f"{label}: occupied state requires one partial occupancy and no altlocs")
            decisions.append(dict(method="declared-occupied-component", site=label, occupancy=values.pop(),
                                  partially_occupied_atoms=sorted(partial)))
        if name in {"CA", "ZN"}:
            from scripts.chemical_reconstruction_metal import coordination

            contacts = coordination(old_lines, old_atoms, list(selected.values()), component)
            decisions.append(dict(method="nonbonded-coordination", site=label,
                                  contacts=sorted(sorted(edge) for edge in contacts), ccd_sha256=component.provenance.sha256))
            continue
        if name == "CL":
            retained_chloride(old_lines, old_atoms, list(selected.values()), component, occupied=present)
            decisions.append(dict(method="retain-isolated-chloride", chain=r.chain_id,
                                  number=r.sequence_number, icode=r.insertion_code,
                                  residue=name, ccd_sha256=component.provenance.sha256))
            continue
        for atom in selected.values():
            site = f"{r.chain_id}/{name}{r.sequence_number}{r.insertion_code}/{atom.name}"
            if atom.residue_name != name:
                raise ValueError(f"{site}: ambiguous residue name {atom.residue_name}")
            if atom.element in {"H", "D"}:
                raise ValueError(f"{site}: explicit ligand H/D")
            occupancy = float(old_lines[atom.line_index][54:60])
            if occupancy != 1 and not present:
                raise ValueError(f"{site}: partial occupancy {occupancy:.2f} (expected 1.00)")
        if name == "PO4":
            retained_phosphate(old_lines, old_atoms, list(selected.values()), component)
            decisions.append(dict(method="retain-isolated-phosphate", site=label, ccd_sha256=component.provenance.sha256))
            continue
        allowed = {frozenset((b.atom1, b.atom2)) for b in component.bonds}
        for line in old_lines:
            if line.startswith("CONECT"):
                serials = [int(line[j:j+5]) for j in range(6, len(line.rstrip()), 5)]
                if serials and serials[0] in selected:
                    for other in serials[1:]:
                        if other in selected and frozenset((selected[serials[0]].name, selected[other].name)) not in allowed:
                            raise ValueError(f"{name}: input CONECT contradicts CCD graph")
        bundle, output = reconstruct_pdb_component(
            source, component, model=r.model, chain_id=r.chain_id, sequence_number=r.sequence_number,
            insertion_code=r.insertion_code, occurrence=r.occurrence)
        rigid_findings = [f.code for f in bundle.result.findings]
        if local and output is None:
            bundle, output = local_terminal_atom(source, component, r, bundle)
        decisions.append(dict(residue=name, chain=r.chain_id, number=r.sequence_number, icode=r.insertion_code,
                              ccd_sha256=component.provenance.sha256, input_sha256=bundle.input_sha256,
                              output_sha256=bundle.output_sha256, added=list(bundle.added_atom_names),
                              rigid_findings=rigid_findings, findings=[f.code for f in bundle.result.findings]))
        if output is None:
            reasons = "; ".join(f"{f.code}: {f.message}" for f in bundle.result.findings)
            if "class-b-unsupported" in {f.code for f in bundle.result.findings}:
                from dvbfixer.glycam import PDB_TO_GLYCAM

                if names <= PDB_TO_GLYCAM.keys():
                    reasons += ("; for a retained heavy-only glycoprotein, try --ff amber+glycam "
                                "with pinned --ccd for: " + ", ".join(sorted(names)))
            raise ValueError(f"{r.chain_id}/{name}{r.sequence_number}{r.insertion_code}: "
                             f"{bundle.result.status.value}: {reasons}")
        new_lines, new_atoms = _parse_source(output)
        expected = {ExactAtomRef(r, n) for n in bundle.added_atom_names}
        additions = [a for a in new_atoms if ExactAtomRef(_component_ref(a), a.name) in expected]
        if len(additions) != len(expected):
            raise ValueError("CCD generated identity count mismatch")
        omit = {a.line_index for a in additions}
        serials = {a.serial for a in additions}
        expected_bonds = Counter()
        target_serials = {a.name: a.serial for a in new_atoms if _component_ref(a) == r}
        for b in bundle.result.resolved_graph.bonds:
            for a, neighbor in ((b.atom1, b.atom2), (b.atom2, b.atom1)):
                if ExactAtomRef(r, a) in expected:
                    expected_bonds[target_serials[a], target_serials[neighbor]] += 1
        observed_bonds = Counter()
        for i, line in enumerate(new_lines):
            if line.startswith("CONECT") and int(line[6:11]) in serials:
                omit.add(i)
                for j in range(11, len(line.rstrip()), 5):
                    observed_bonds[int(line[6:11]), int(line[j:j+5])] += 1
        expected_lines = (update_master_counts(old_lines, len(new_atoms), sum(l.startswith("CONECT") for l in new_lines))
                          if additions else old_lines)
        if observed_bonds != expected_bonds or [l for i, l in enumerate(new_lines) if i not in omit] != expected_lines:
            raise ValueError("CCD bond readback or source-record preservation failed")
        positions = {c.identity: c.position for c in bundle.result.coordinates}
        for a in additions:
            coords = positions[ExactAtomRef(r, a.name)]
            if any(abs(x-y) > .000500001 for x, y in zip(coords, a.position, strict=True)):
                raise ValueError("CCD coordinate readback failed")
            if any(math.dist(a.position, other.position) < .7 for other in old_atoms if _component_ref(other) != r):
                raise ValueError("rounded ligand clashes with retained context")
            record.added_atoms.append(dict(chain=r.chain_id, resid=r.sequence_number, icode=r.insertion_code,
                                           resname=name, atom=a.name, element=a.element))
        source = output
    return source, record
