"""Recheck the file driver's heavy-stage selector without selected-H completion."""
import argparse
import hashlib
import json
import math
from pathlib import Path

from scripts.chemical_reconstruction_all20_controls import (
    HEAVY_POLICY,
    PAIRS,
    audit_source_transport,
    authority_for,
    compile_peptide_request_plan,
    prepare_source,
    prepare_source_probe,
    select_interior_target,
)
from scripts.chemical_reconstruction_carboxylate_state import SOURCES, carboxylate_parent
from scripts.chemical_reconstruction_file_controls import atom_key

from dvbfixer.chemical_reconstruction.conformer_search import audit_search_result, search_conformers
from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source
from dvbfixer.model.diffusion.protein_atoms import CANONICAL_HEAVY_ATOMS


def enroll(single_source=None):
    rows = []
    for residue, state in PAIRS:
        path = single_source or Path("tests/fixtures/regressions/1FR2.pdb" if residue in {"CYS", "TRP", "MET"}
                                     else "tests/fixtures/protein_context/1UBQ.pdb")
        source = path.read_bytes()
        identity = select_interior_target(source, residue, chain="A")
        names = CANONICAL_HEAVY_ATOMS[residue]
        sidechain = [n for n in names if n not in {"N", "CA", "C", "O"}]
        masks = [(n, [n]) for n in names]
        if sidechain:
            masks.append(("sidechain", sidechain))
        for label, mask in masks:
            rows.append(dict(residue=residue, state=residue if residue in SOURCES else state,
                             path=str(path), sha256=hashlib.sha256(source).hexdigest(),
                             number=identity.sequence_number, label=label, mask=mask))
    return rows


def check(row, directory, sidechain_only=False):
    source = Path(row["path"]).read_bytes()
    if hashlib.sha256(source).hexdigest() != row["sha256"]:
        raise ValueError("enrolled source changed")
    residue = row["residue"]
    target = select_interior_target(source, residue, chain="A", number=row["number"])
    lines, atoms = _parse_source(source)
    held = {atom_key(a): a for a in atoms if atom_key(a).component == target and a.name in row["mask"]}
    if {k.name for k in held} != set(row["mask"]):
        raise ValueError("mask absent in reference")
    omit = {a.line_index for a in held.values()}
    damaged = "".join(line for i, line in enumerate(lines) if i not in omit).encode("ascii")
    (directory/"input.pdb").write_bytes(damaged)
    if sidechain_only and not set(row["mask"]) & {"N", "CA", "C", "O"}:
        from scripts.chemical_reconstruction_sidechain_only import sidechain_site

        preparation = prepare_source(damaged)
        if preparation.removed_metadata:
            raise ValueError("source links require metadata repair")
        evidence = {}
        _, additions = sidechain_site(preparation, target, residue, row["state"], row["mask"], evidence)
        return score(additions, held, evidence)
    parent = carboxylate_parent(residue) if residue in SOURCES else None
    authority = authority_for(residue, row["state"], target, {}, parent=parent)
    preparation = prepare_source(damaged)
    if preparation.removed_metadata:
        raise ValueError("source links require metadata repair")
    probe = prepare_source_probe(preparation, authority, withheld=frozenset())
    request = probe.request
    if set(request.ownership.generated) != held.keys() or not audit_source_transport(preparation, probe).passed:
        raise RuntimeError("mask or source transport mismatch")
    plan = compile_peptide_request_plan(request, HEAVY_POLICY)
    roots = tuple(sorted(o.identity for o in request.observations if o.identity.component == target))
    result = search_conformers(request, plan, authority, roots)
    if result.plan and audit_search_result(request, authority, result):
        raise RuntimeError("heavy selection failed independent audit")
    if result.selected_index is None:
        return dict(status="refused", reason=result.reason)
    candidate = result.attempts[result.selected_index].rounded
    return score(candidate.additions, held, {})


def score(additions, held, evidence):
    if {o.identity for o in additions} != held.keys():
        raise RuntimeError("selected additions differ from mask")
    coords = {o.identity.name: o.position for o in additions}
    squared = [math.dist(o.position, held[o.identity].position)**2 for o in additions]
    return dict(status="passed", positions=coords, rmsd=math.sqrt(sum(squared)/len(squared)), **evidence)


def run(output, single_source=None, sidechain_only=False):
    rows = enroll(single_source)
    output.mkdir(exist_ok=False)
    (output/"enrollment.json").write_text(json.dumps(rows, indent=2))
    results = []
    for row in rows:
        directory = output/f"{row['residue']}-{row['label']}"
        directory.mkdir()
        try:
            outcome = check(row, directory, sidechain_only)
        except ValueError as exc:
            outcome = dict(status="refused", reason=str(exc))
        results.append({**row, **outcome})
        (directory/"result.json").write_text(json.dumps(results[-1], indent=2))
    (output/"results.json").write_text(json.dumps(results, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--single-source", type=Path, help="first interior chain-A site of every residue in this PDB")
    parser.add_argument("--sidechain-only", action="store_true", help="use private boundary/singleton sidechain mode")
    run(**vars(parser.parse_args()))
