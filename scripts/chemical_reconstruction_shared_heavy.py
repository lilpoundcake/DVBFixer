"""Build only named heavy atoms for the common prepare pipeline, in retained context."""
import json
import sys
from pathlib import Path

from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source
from dvbfixer.chemical_reconstruction.source_preparation import prepare_source
from dvbfixer.ffutils.dat import DatRecord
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
from scripts.chemical_reconstruction_geometry_comparison import topology
from scripts.chemical_reconstruction_singleton_lattice import search_singleton


def build(directory):
    source = (directory / "snapshot.pdb").read_bytes()
    sites = json.loads((directory / "mask.json").read_bytes())
    record = DatRecord(description="Chemical heavy atoms for shared prepare")
    evidence = []
    for i, row in enumerate(sites):
        lines, atoms = _parse_source(source)
        site = tuple(row["site"])
        name, mask = row["residue"], set(row["atoms"])
        group = [a for a in atoms if (a.chain_id, a.sequence_number, a.insertion_code) == site]
        if not group or {a.residue_name for a in group} != {name} or name not in CANONICAL_HEAVY_ATOMS:
            raise ValueError(f"{site}: expected one canonical target residue")
        observed = {a.name for a in group}
        if mask - {"OXT"} != set(CANONICAL_HEAVY_ATOMS[name]) - observed or mask & observed:
            raise ValueError(f"{site}: declared and canonical missing atoms disagree")
        state = row["state"]
        details = {"site": site, "mask": sorted(mask)}
        main_mask = sorted(mask - {"OXT"})
        path = directory / f"site-{i}.pdb"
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
    for link in parse_declared_links(repaired_lines, repaired_atoms):
        for endpoint in (link.left, link.right):
            r = endpoint.component
            k = (r.chain_id, r.sequence_number, r.insertion_code, endpoint.name)
            if k in generated and link.record != "SSBOND":
                raise ValueError(f"{k}: shared heavy repair cannot invent a linked donor")
    verify_backbone(candidate, record)
    record.save(directory / "candidate.dat")
    return evidence


if __name__ == "__main__":
    work = Path(sys.argv[1])
    try:
        decision = dict(status="accepted", sites=build(work))
    except ValueError as exc:
        decision = dict(status="refused", reason=str(exc))
    (work / "decision.json").write_text(json.dumps(decision, indent=2))
    sys.exit(int(decision["status"] != "accepted"))
