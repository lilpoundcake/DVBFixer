"""Private file repair: declared peptide states and isolated CCD-mapped ligands."""
import argparse
import hashlib
import json
import math
import sys
from dataclasses import asdict
from itertools import combinations
from pathlib import Path

from scripts.chemical_reconstruction_distal_planes import load
from scripts.chemical_reconstruction_file_controls import atom_key, compose, inventory
from scripts.chemical_reconstruction_ligand_file import repair_ligands
from scripts.chemical_reconstruction_natural_lys import run_declared_sites
from scripts.chemical_reconstruction_sidecar import read_upstream

from dvbfixer.ccd import load_ccd_component
from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source
from dvbfixer.chemical_reconstruction.research_decode import decode_research_record
from dvbfixer.chemical_reconstruction.source_preparation import prepare_source
from dvbfixer.chemical_reconstruction.staged_contracts import StagedResult


def reconstruct(path, directory, states, ccd=(), *, local_carbonyl=False):
    with path.open("rb") as stream:
        source = stream.read(16 * 1024 * 1024 + 1)
    directory.mkdir(exist_ok=False)
    pin = hashlib.sha256(source).hexdigest()
    report = dict(source_sha256=pin, declared_states=sorted(states))
    try:
        _, atoms = _parse_source(source)
        if len({atom_key(a) for a in atoms}) != len(atoms):
            raise ValueError("ambiguous source atom identity")
        preparation = prepare_source(source)
        if preparation.removed_metadata:
            raise ValueError("source links require metadata repair")
        missing = inventory(source)
        upstream, sidecar_pin = read_upstream(path.with_suffix(".dat"), atoms, missing)
        if upstream is not None:
            report["upstream_dat"] = dict(sha256=sidecar_pin, inherited=len(upstream.added_atoms))
        declarations = []
        rows = report["sites"] = []
        for i, ((identity, name), mask) in enumerate(missing.items(), 1):
            key = f"site-{i}"
            rows.append(dict(key=key, identity=asdict(identity), residue=name, missing=mask))
            declarations.append((key, identity.chain_id, identity.sequence_number, name, identity, mask))
        if any(name not in states for _, name in missing):
            raise ValueError("not all damaged residues have a supported declared state; see sites")
        authorities = {}
        for component_id, cif_path, digest in ccd:
            if component_id in authorities:
                raise ValueError("duplicate CCD declaration: "+component_id)
            authorities[component_id] = load_ccd_component(Path(cif_path), component_id, expected_sha256=digest)
        report["ligands"] = []
        source, ligand_record = repair_ligands(source, authorities, report["ligands"], local=local_carbonyl)
        if not missing and not ligand_record.added_atoms:
            report["status"] = "no-missing-canonical-heavy-atoms"
        elif not missing:
            report["pair"] = compose(directory, source, (), description=__doc__, prior=ligand_record, upstream=upstream)
            report["status"] = "accepted"
        else:
            panel = directory/"sites"
            outcomes = run_declared_sites(panel, source, hashlib.sha256(source).hexdigest(), declarations, rows)
            report["outcomes"] = outcomes
            if not all(outcomes[row["key"]]["passed"] for row in rows):
                failures = [f"{row['key']} ({row['identity']['chain_id']}/{row['residue']}"
                            f"{row['identity']['sequence_number']}{row['identity']['insertion_code']}): "
                            f"{outcomes[row['key']]['reason']}" for row in rows if not outcomes[row["key"]]["passed"]]
                raise ValueError("; ".join(failures))
            manifest = hashlib.sha256((panel/"complete.json").read_bytes()).hexdigest()
            report["sites_manifest_sha256"] = manifest
            rounded, raw = [], []
            for key, _, _, _, identity, mask in declarations:
                saved = load(panel, manifest, key+"-H.json")
                result = decode_research_record(json.dumps(saved).encode(), StagedResult)
                if not result.audit or not result.audit.passed:
                    raise ValueError("missing staged acceptance: "+key)
                for atoms_out, envelope in ((rounded, result.rounded), (raw, result.raw)):
                    if envelope is None or sorted(o.identity.name for o in envelope.generated_heavy) != mask:
                        raise ValueError("staged mask mismatch: "+key)
                    additions = envelope.generated_heavy + envelope.generated_hydrogens
                    if any(o.identity.component != identity for o in additions):
                        raise ValueError("staged identity mismatch: "+key)
                    atoms_out.extend(additions)
            if any(math.dist(a.position, b.position) < .7 for a, b in combinations(raw, 2)
                   if a.identity.component != b.identity.component):
                raise ValueError("generated atoms clash across sites before rounding")
            report["pair"] = compose(directory, source, rounded, description=__doc__, prior=ligand_record, upstream=upstream)
            report["status"] = "accepted"
    except ValueError as exc:
        report.update(status="refused", reason=str(exc))
    (directory/"decision.json").write_text(json.dumps(report, indent=2)+"\n")
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("run_directory", type=Path, help="new directory for decisions, evidence and accepted pair")
    parser.add_argument("--states", nargs="+", default=[], choices=("LYS", "GLU", "ASP"),
                        help="declare protonated LYS and/or anionic GLU/ASP at damaged protein sites")
    parser.add_argument("--ccd", nargs=3, action="append", default=[], metavar=("ID", "CIF", "SHA256"),
                        help="local CCD authority for every instance of a ligand (repeatable)")
    parser.add_argument("--local-carbonyl", action="store_true",
                        help="try a local CCD planar construction for one missing carbonyl O on rigid-fit refusal")
    args = parser.parse_args()
    result = reconstruct(args.input, args.run_directory, set(args.states), args.ccd, local_carbonyl=args.local_carbonyl)
    print(result["status"]+": "+str(args.run_directory/"decision.json"))
    if "reason" in result:
        print(result["reason"], file=sys.stderr)
    return int(result["status"] == "refused")


if __name__ == "__main__":
    sys.exit(main())
