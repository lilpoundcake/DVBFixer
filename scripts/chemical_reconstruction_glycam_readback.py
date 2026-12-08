"""Reconcile a GLYCAM-prepared control with original names and an exact heavy checkpoint.

Research readback, not a reconstruction backend. Requires a prepared system
whose heavy atoms already agree with the checkpoint at PDB precision.
"""

import argparse
import json
from collections import Counter, defaultdict
from dataclasses import asdict
from pathlib import Path
from tempfile import TemporaryDirectory

from openmm import NonbondedForce
from openmm.app import ForceField, PDBFile

from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source
from dvbfixer.chemical_reconstruction.source_preparation import prepare_source
from dvbfixer.ffutils.dat import DatRecord
from dvbfixer.ffutils.geometry import assert_all_l, detect_misplaced_hydrogens
from dvbfixer.pdb_component_reconstruction import update_master_counts
from dvbfixer.protein_completion.links import parse_declared_links

XML = ("amber14-all.xml", "amber14/GLYCAM_06j-1.xml", "amber14/tip3pfb.xml")


def _atoms(lines):
    return [l for l in lines if l.startswith(("ATOM  ", "HETATM"))]


def _location(line):
    return line[21:27], line[30:54], line[76:78].strip().upper()


def _site(residue):
    return ":".join((residue.chain.id, residue.id, residue.insertionCode.strip()))


def _publish(source, checkpoint, reference, destination):
    if source.with_suffix(".dat").exists():
        raise ValueError("this raw-input control does not accept a pre-existing ownership sidecar")
    projection = prepare_source(source.read_bytes())
    lines = projection.prepared_text.splitlines(True)
    observed = _atoms(lines)
    heavy = _atoms(checkpoint.read_text().splitlines(True))
    prepared = _atoms(reference.read_text().splitlines(True))
    for records in (observed, heavy, prepared):
        if len(set(map(_location, records))) != len(records) or any(l[16] != " " for l in records):
            raise ValueError("ambiguous atom correspondence")
    if Counter(observed) - Counter(heavy):
        raise ValueError("checkpoint lost observed atom records")
    checkpoint_by_position = {_location(l): l for l in heavy}
    if set(checkpoint_by_position) != {_location(l) for l in prepared if l[76:78].strip() != "H"}:
        raise ValueError("GLYCAM heavy positions differ from the heavy checkpoint")
    original = {_location(l): int(l[6:11]) for l in observed}
    last = {l[21:27]: i for i, l in enumerate(lines) if l.startswith(("ATOM  ", "HETATM"))}
    serial = max(
        int(l[6:11]) for l in lines if l.startswith(("ATOM  ", "HETATM", "TER")) and l[6:11].strip()
    )
    after = defaultdict(list)
    dat = DatRecord()
    remap = {}
    for line in prepared:
        loc = _location(line)
        serial_in = int(line[6:11])
        if loc in original:
            remap[serial_in] = original[loc]
            continue
        i = last[line[21:27]]
        parent = lines[i]
        serial += 1
        if serial > 99999:
            raise ValueError("generated serial exceeds PDB limits")
        new = checkpoint_by_position.get(loc, line)
        name = new[12:16]
        entry = parent[:6] + f"{serial:5d} " + name + " " + parent[17:20] + new[20:]
        after[i].append(entry)
        remap[serial_in] = serial
        dat.added_atoms.append(
            dict(
                chain=entry[21],
                resid=entry[22:26].strip(),
                icode=entry[26].strip(),
                resname=entry[17:20].strip(),
                atom=name.strip(),
                element=entry[76:78].strip(),
            )
        )
    rows = [text for i, line in enumerate(lines) for text in (line, *after[i])]
    reference_pdb = PDBFile(str(reference))
    wanted = {
        tuple(sorted((remap[int(a.id)], remap[int(b.id)])))
        for a, b in reference_pdb.topology.bonds()
    }
    existing = set()
    for line in rows:
        if line.startswith("CONECT"):
            ids = [int(line[i : i + 5]) for i in range(6, len(line.rstrip()), 5)]
            existing.update(tuple(sorted((ids[0], n))) for n in ids[1:])
    if existing - wanted:
        raise ValueError("reference no longer contains a deposited bond")
    i = next(
        (i for i, l in enumerate(rows) if l.startswith("MASTER") or l.strip() == "END"), len(rows)
    )
    rows[i:i] = [f"CONECT{a:5d}{b:5d}\n" for a, b in sorted(wanted - existing)]
    path = destination / "prepared.pdb"
    path.write_text(
        "".join(
            update_master_counts(rows, len(prepared), sum(l.startswith("CONECT") for l in rows))
        )
    )
    dat.save(path.with_suffix(".dat"))
    final = PDBFile(str(path))
    if {tuple(sorted((int(a.id), int(b.id)))) for a, b in final.topology.bonds()} != wanted:
        raise ValueError("source-identity graph changed on readback")
    saved_lines, saved_atoms = _parse_source(path.read_bytes())
    links = parse_declared_links(saved_lines, saved_atoms)
    ids = {(a.chain_id, a.sequence_number, a.insertion_code, a.name): a.serial for a in saved_atoms}
    for link in links:
        edge = tuple(
            sorted(
                ids[
                    r.component.chain_id,
                    r.component.sequence_number,
                    r.component.insertion_code,
                    r.name,
                ]
                for r in (link.left, link.right)
            )
        )
        if edge not in wanted:
            raise ValueError(f"{link.record} absent from final GLYCAM graph")
    actual = _atoms(path.read_text().splitlines(True))
    identities = [(l[21:27], l[12:16].strip()) for l in actual]
    if len(set(identities)) != len(identities):
        raise ValueError("duplicate final atom identity after restoring original names")
    added = Counter(actual) - Counter(observed)
    keys = {(l[21], l[22:26].strip(), l[26].strip(), l[12:16].strip()) for l in added}
    if (
        Counter(observed) - Counter(actual)
        or len(keys) != sum(added.values())
        or keys != DatRecord.load(path.with_suffix(".dat")).added_keys()
    ):
        raise ValueError("observation or ownership mismatch")
    ff = ForceField(*XML)
    labels = {
        _site(r): t.name
        for r, t in zip(
            reference_pdb.topology.residues(),
            ff.getMatchingTemplates(reference_pdb.topology),
            strict=True,
        )
    }
    manifest = destination / "templates.json"
    manifest.write_text(json.dumps(dict(forcefield=XML, templates=labels), indent=2))
    selected = json.loads(manifest.read_text())["templates"]
    reference_system = ff.createSystem(reference_pdb.topology)
    final_system = ff.createSystem(
        final.topology, residueTemplates={r: selected[_site(r)] for r in final.topology.residues()}
    )
    old, new = (
        next(f for f in s.getForces() if isinstance(f, NonbondedForce))
        for s in (reference_system, final_system)
    )
    final_indices = {int(a.id): a.index for a in final.topology.atoms()}
    for a in reference_pdb.topology.atoms():
        if old.getParticleParameters(a.index) != new.getParticleParameters(
            final_indices[remap[int(a.id)]]
        ):
            raise ValueError("GLYCAM atom parameters changed under name mapping")
    assert_all_l(final.topology, final.positions)
    if detect_misplaced_hydrogens(final.topology, final.positions):
        raise ValueError("source-identity output contains misplaced hydrogen")
    return dict(
        particles=final_system.getNumParticles(),
        observations=len(observed),
        added=len(keys),
        removed_metadata=[asdict(m) for m in projection.removed_metadata],
        bonds=len(wanted),
        declared_links=len(links),
        templates=len(labels),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("source", "heavy_checkpoint", "glycam_parent_view", "destination"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    args.destination.mkdir(exist_ok=False)
    with TemporaryDirectory(dir=args.destination) as tmp:
        staged = Path(tmp) / "pair"
        staged.mkdir()
        report = _publish(args.source, args.heavy_checkpoint, args.glycam_parent_view, staged)
        (staged / "readback.json").write_text(json.dumps(report, indent=2))
        staged.rename(args.destination / "accepted")


if __name__ == "__main__":
    main()
