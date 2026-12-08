"""Private frozen LYS composition controls; publish no pair on a refused file."""
import argparse
import hashlib
import json
import math
from collections import defaultdict
from dataclasses import replace
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

from scripts.chemical_reconstruction_aromatic_inputs import pinned
from scripts.chemical_reconstruction_distal_planes import load
from scripts.chemical_reconstruction_natural_lys import (
    FFBONDED,
    FFBONDED_SHA256,
    PATH,
    PIN,
    SITES,
    authority_for,
    load_amide_authority,
    run_sites,
)

from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source, select_interior_target
from dvbfixer.chemical_reconstruction.research_decode import decode_research_record
from dvbfixer.chemical_reconstruction.staged_contracts import FIXED_POLICY, StagedResult
from dvbfixer.domain.structure_identity import ExactAtomRef
from dvbfixer.ffutils.dat import DatRecord
from dvbfixer.model.diffusion.protein_atoms import CANONICAL_HEAVY_ATOMS
from dvbfixer.pdb_component_reconstruction import (
    _component_ref,
    _format_generated_atom,
    update_master_counts,
)
from dvbfixer.protein_completion.source import _global_ca

PANELS = {
    "1PGB": ("1f7a38180b264722853820aa636f9ff66b458f914061f5a12c1687fd951c2f6d", ("4", "10")),
    "1CSP": ("0b3335beb32172e4e8fab1cf6533db795f88de71f46192904aff67a23a6f5b9e", ("5", "7")),
}
MASK = ["CD", "CE", "CG", "NZ"]


def inventory(source):
    _, atoms = _parse_source(source)
    groups = defaultdict(set)
    for atom in atoms:
        if atom.residue_name in CANONICAL_HEAVY_ATOMS:
            groups[_component_ref(atom), atom.residue_name].add(atom.name)
        elif atom.record == "ATOM  ":
            raise ValueError("unqualified polymer residue: "+atom.residue_name)
    return {(r, n): sorted(set(CANONICAL_HEAVY_ATOMS[n])-names)
            for (r, n), names in groups.items() if not set(CANONICAL_HEAVY_ATOMS[n]) <= names}


def characterize_h():
    source = pinned(PATH, PIN)
    _, atoms = _parse_source(source)
    amide = load_amide_authority(FFBONDED, expected_sha256=FFBONDED_SHA256)
    result = {}
    for chain, number in SITES:
        target = select_interior_target(source, "LYS", chain=chain, number=number)
        graph = authority_for("LYS", "LYS", target, {}).state.graph
        by_name = {a.name: a for a in atoms if _component_ref(a) == target}
        existing = {n for n, a in by_name.items() if a.element in {"H", "D"}}
        parents = defaultdict(set)
        lengths = {}
        for h in (a.name for a in graph.atoms if a.element == "H"):
            bond, = [b for b in graph.bonds if h in (b.atom1, b.atom2)]
            parent = bond.atom2 if h == bond.atom1 else bond.atom1
            parents[parent].add(h)
            if h in existing:
                observed = math.dist(by_name[h].position, by_name[parent].position) if parent in by_name else None
                # The amide bondtypes row is in nm; all CCD bond lengths are in Å.
                target_length = 10*float(amide.bond_row[-2]) if h == "H" else bond.ideal_length
                lengths[h] = dict(parent=parent, ccd_length=bond.ideal_length, observed=observed,
                                  staged_target=target_length,
                                  within_fixed_bound=observed is not None and
                                  abs(target_length-observed) <= FIXED_POLICY.bond_tolerance_angstrom)
        result[f"{chain}/{number}"] = dict(
            bonds=lengths, unrecognized=sorted(existing-lengths.keys()),
            retained_groups={p: sorted(g & existing) for p, g in parents.items() if g & existing},
            mixed_groups=sorted(p for p, g in parents.items() if g & existing and g-existing),
            missing_h=sorted(set.union(*parents.values())-existing))
    return result


def atom_key(atom):
    return ExactAtomRef(_component_ref(atom), atom.name)


def verify_pair(bundle, source, expected, *, prior_entries=()):
    """Reparse the actual two files, without constructing atoms or a DatRecord."""
    lines, atoms = _parse_source(source)
    existing = {atom_key(a) for a in atoms}
    parents = {_component_ref(a): (a.residue_name, a.record) for a in atoms}
    pdb = (bundle/"output.pdb").read_bytes()
    read_lines, read_atoms = _parse_source(pdb)
    new = [a for a in read_atoms if atom_key(a) not in existing]
    indices = {a.line_index for a in new}
    expected_lines = update_master_counts(lines, len(read_atoms), sum(l.startswith("CONECT") for l in read_lines))
    if [l for i, l in enumerate(read_lines) if i not in indices] != expected_lines:
        raise ValueError("source record changed on disk")
    if len(new) != len(expected) or {atom_key(a) for a in new} != expected.keys():
        raise ValueError("on-disk generated inventory mismatch")
    for a in new:
        o = expected[atom_key(a)]
        if (a.element != o.element or a.position != o.position
                or (a.residue_name, a.record) != parents[_component_ref(a)] or read_lines[a.line_index][54:66] != "  1.00  0.00"):
            raise ValueError("on-disk generated atom mismatch")
    dat = DatRecord.load(bundle/"output.dat")
    entries = [dict(chain=a.chain_id, resid=a.sequence_number, icode=a.insertion_code,
                    resname=a.residue_name, atom=a.name, element=a.element) for a in new]
    if sorted(dat.added_atoms, key=str_key) != sorted([*entries, *prior_entries], key=str_key):
        raise ValueError("disk PDB and DatRecord disagree")
    if inventory(pdb):
        raise ValueError("residual canonical heavy damage")
    _global_ca([a for a in read_atoms if a.residue_name in CANONICAL_HEAVY_ATOMS], allow_missing_cb=None)


def compose(directory, source, generated, *, description="Private paired LYS heavy and selected H control",
            prior=None, upstream=None, validate_pdb=None):
    lines, atoms = _parse_source(source)
    existing = {atom_key(a) for a in atoms}
    expected = {o.identity: o for o in generated}
    if len(expected) != len(generated) or expected.keys() & existing:
        raise ValueError("ambiguous generated ownership")
    cross = [math.dist(a.position, b.position) for a, b in combinations(generated, 2)
             if a.identity.component != b.identity.component]
    if cross and min(cross) < .7:
        for a,b in combinations(generated, 2):
            if a.identity.component != b.identity.component and math.dist(a.position,b.position) < .7:
                raise ValueError(f"composed generated sites clashing: {a.identity} and {b.identity} "
                                 f"at {math.dist(a.position,b.position):.3f} Å")
    serial = max([a.serial for a in atoms]+[int(l[6:11]) for l in lines
                                             if l.startswith("TER") and l[6:11].strip()])
    after = defaultdict(list)
    record = DatRecord(description=description)
    names = {_component_ref(a): a.residue_name for a in atoms}
    records = {_component_ref(a): a.record for a in atoms}
    last_indices = {_component_ref(a): a.line_index for a in atoms}
    for o in generated:
        r = o.identity.component
        last = last_indices[r]
        while last+1 < len(lines) and lines[last+1].startswith("ANISOU"):
            last += 1
        serial += 1
        line = _format_generated_atom(serial=serial, name=o.identity.name, element=o.element,
                                      position=o.position, residue_name=names[r], chain_id=r.chain_id,
                                      sequence_number=r.sequence_number, insertion_code=r.insertion_code)
        after[last].append(records[r]+line[6:])
        record.added_atoms.append(dict(chain=r.chain_id, resid=r.sequence_number, icode=r.insertion_code,
                                       resname=names[r], atom=o.identity.name, element=o.element))
    if prior is not None and record.merge(prior) != len(prior.added_atoms):
        raise ValueError("overlapping ligand and protein ownership")
    current_count = len(record.added_atoms)
    prior_entries = list(prior.added_atoms) if prior else []
    if upstream is not None:
        # Re-tally both sets from atom entries, including old records with an
        # empty summary. Preserve all upstream non-ownership metadata.
        inherited = replace(upstream, description=description, added_atoms=[], residue_summary={})
        inherited.merge(DatRecord(added_atoms=upstream.added_atoms))
        if inherited.merge(DatRecord(added_atoms=record.added_atoms)) != current_count:
            raise ValueError("new ownership overlaps upstream .dat")
        record = inherited
        prior_entries.extend(upstream.added_atoms)
    with TemporaryDirectory(dir=directory) as tmp:
        bundle = Path(tmp)/"pair"
        bundle.mkdir()
        pdb = bundle/"output.pdb"
        output_lines = update_master_counts(lines, len(atoms)+len(generated), sum(l.startswith("CONECT") for l in lines))
        pdb.write_bytes("".join(l+"".join(after[i]) for i, l in enumerate(output_lines)).encode("ascii"))
        record.save(bundle/"output.dat")
        verify_pair(bundle, source, expected, prior_entries=prior_entries)
        if upstream is not None and DatRecord.load(bundle/"output.dat") != record:
            raise ValueError("upstream metadata or summary changed on disk")
        if validate_pdb is not None:
            validate_pdb(pdb)
        bundle.rename(directory/"accepted")
    return dict(cross_pairs=len(cross), minimum_distance=min(cross, default=None), added=current_count)


def str_key(entry):
    return tuple(sorted(entry.items()))


def run(root):
    root.mkdir(exist_ok=False)
    (root/"immutable-H.json").write_text(json.dumps(characterize_h(), indent=2))
    for name, (pin, numbers) in PANELS.items():
        directory = root/name
        directory.mkdir()
        original = pinned(Path("tests/fixtures/protein_context/ncac_followup")/(name+".pdb"), pin)
        lines, atoms = _parse_source(original)
        sites = {("A", n): MASK for n in numbers}
        hidden = [a for a in atoms if (a.chain_id, a.sequence_number) in sites
                  and a.residue_name == "LYS" and a.name in MASK]
        if len(hidden) != 8:
            raise ValueError("frozen deletion drift")
        indices = {a.line_index for a in hidden}
        source = "".join(l for i, l in enumerate(lines) if i not in indices and not l.startswith("MASTER")).encode()
        (directory/"input.pdb").write_bytes(source)
        missing = inventory(source)
        declarations = {(select_interior_target(source, "LYS", chain=c, number=n), "LYS"): m
                        for (c, n), m in sites.items()}
        state = dict(inventory=[dict(chain=r.chain_id, resid=r.sequence_number,
                                     icode=r.insertion_code, name=n, missing=m)
                                for (r, n), m in missing.items()])
        if missing != declarations:
            state["refused"] = "file damage exceeds declared targets"
        else:
            panel = directory/"sites"
            run_sites(panel, source, hashlib.sha256(source).hexdigest(), sites)
            manifest = hashlib.sha256((panel/"complete.json").read_bytes()).hexdigest()
            outcomes = load(panel, manifest, "outcomes.json")
            state.update(outcomes=outcomes, manifest=manifest)
            if len(outcomes) == len(sites) and all(v["passed"] for v in outcomes.values()):
                additions = []
                raw = []
                for key in outcomes:
                    saved = load(panel, manifest, key+"-H.json")
                    result = decode_research_record(json.dumps(saved).encode(), StagedResult)
                    for target, envelope in ((additions, result.rounded), (raw, result.raw)):
                        target.extend(envelope.generated_heavy+envelope.generated_hydrogens)
                try:
                    if any(math.dist(a.position,b.position)<.7 for a,b in combinations(raw,2)
                           if a.identity.component != b.identity.component):
                        raise ValueError("raw-H cross-site clash")
                    state["accepted"] = compose(directory, source, additions)
                except ValueError as exc:
                    state["refused"] = str(exc)
            else:
                state["refused"] = "incomplete site cohort"
        (directory/"decision.json").write_text(json.dumps(state, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    run(parser.parse_args().root)
