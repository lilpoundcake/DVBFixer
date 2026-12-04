"""Private file repair: declared peptide states and isolated CCD-mapped ligands."""
import argparse
import hashlib
import json
import math
import sys
from dataclasses import asdict
from itertools import combinations
from pathlib import Path

from scripts.chemical_reconstruction_backbone_file import repair_backbone, verify_backbone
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


def reconstruct(path, directory, states, ccd=(), *, local_carbonyl=False, whole_protein_ph=None,
                sulfate_prmtop=None, parametrize_sulfate=False, sidechain_only=False, mutations=(),
                standardize=False, strip_heterogens=False, keep_water=False, single_gaps=False):
    edits = (mutations, standardize, strip_heterogens, keep_water)
    if sulfate_prmtop and parametrize_sulfate:
        raise ValueError("choose existing sulfate parameters or a new RESP calculation")
    if whole_protein_ph is not None:
        return _whole_file(path, directory, states, ccd, local_carbonyl, whole_protein_ph, sulfate_prmtop,
                           parametrize_sulfate, sidechain_only, edits, single_gaps)
    if sulfate_prmtop is not None or parametrize_sulfate:
        raise ValueError("sulfate parameters require --whole-protein-ph")
    return _repair_file(path, directory, states, ccd, local_carbonyl, sidechain_only=sidechain_only, edits=edits,
                        single_gaps=single_gaps)


def _whole_file(path, directory, states, ccd, local_carbonyl, ph, sulfate_prmtop, calculate_sulfate, sidechain_only, edits, single_gaps):
    from openmm import OpenMMException
    from scripts.chemical_reconstruction_whole_h import protonate

    from dvbfixer.ffutils.geometry import ChiralityError, HydrogenGeometryError

    directory.mkdir(exist_ok=False)
    stage = directory/"heavy-stage"
    heavy = _repair_file(path, stage, states, ccd, local_carbonyl,
                         retain_sulfate=sulfate_prmtop is not None or calculate_sulfate, sidechain_only=sidechain_only,
                         edits=edits, single_gaps=single_gaps)
    report = dict(heavy_stage=heavy, source_sha256=heavy["source_sha256"], whole_protein={})
    try:
        if heavy["status"] == "refused":
            raise ValueError(heavy["reason"])
        checkpoint = path
        if heavy["status"] == "accepted":
            (stage/"accepted").rename(stage/"checkpoint")
            checkpoint = stage/"checkpoint/output.pdb"
        source = checkpoint.read_bytes()
        pin = hashlib.sha256(source).hexdigest()
        if checkpoint == path and pin != heavy["source_sha256"]:
            raise ValueError("input changed after heavy-stage admission")
        _, atoms = _parse_source(source)
        upstream, dat_pin = read_upstream(checkpoint.with_suffix(".dat"), atoms, {})
        if checkpoint == path and dat_pin != heavy.get("upstream_dat", {}).get("sha256"):
            raise ValueError("input sidecar changed after heavy-stage admission")
        report.update(checkpoint_sha256=pin, checkpoint_dat_sha256=dat_pin)
        declared = {(r["identity"]["chain_id"], r["identity"]["sequence_number"], r["identity"]["insertion_code"]):
                    r["residue"] for r in heavy["sites"]}
        if calculate_sulfate:
            from scripts.chemical_reconstruction_sulfate_system import parametrize_sulfate
            sulfate_prmtop = parametrize_sulfate(source, directory/"parameterization")
        report["pair"] = protonate(source, upstream, directory, ph, declared, report["whole_protein"], sulfate_prmtop)
        report["status"] = "accepted"
    except (ValueError, OpenMMException, ChiralityError, HydrogenGeometryError) as exc:
        report.update(status="refused", reason=str(exc))
    (directory/"decision.json").write_text(json.dumps(report, indent=2)+"\n")
    return report


def _repair_file(path, directory, states, ccd, local_carbonyl, *, retain_sulfate=False, sidechain_only=False,
                 edits=((), False, False, False), single_gaps=False):
    with path.open("rb") as stream:
        source = stream.read(16 * 1024 * 1024 + 1)
    directory.mkdir(exist_ok=False)
    pin = hashlib.sha256(source).hexdigest()
    report = dict(source_sha256=pin, declared_states=sorted(states))
    try:
        _, atoms = _parse_source(source)
        if len({atom_key(a) for a in atoms}) != len(atoms):
            raise ValueError("ambiguous source atom identity")
        if any(a.model != 1 for a in atoms) or len({a.serial for a in atoms}) != len(atoms):
            raise ValueError("private repair requires one model with unique atom serials")
        if any(edits[:3]):
            from scripts.chemical_reconstruction_file_edits import edit_source

            upstream, sidecar_pin = read_upstream(path.with_suffix(".dat"), atoms, {})
            source, upstream, edits_report, mutation_states = edit_source(source, *edits, upstream)
            report["edits"] = edits_report
            states = set(states) | mutation_states
            if upstream:
                damaged = {(r.chain_id, r.sequence_number, r.insertion_code): name for r, name in inventory(source)}
                for label, variant in (upstream.variant_overrides or {}).items():
                    chain, number, ic = (label.split(":")+[""])[:3]
                    if damaged.get((chain, number, ic.strip()), variant) != variant:
                        raise ValueError(f"conflicting upstream variant: {label}={variant}")
        else:
            upstream, sidecar_pin = read_upstream(path.with_suffix(".dat"), atoms, inventory(source))
        preparation = prepare_source(source)
        if preparation.removed_metadata:
            raise ValueError("source links require metadata repair")
        if upstream is not None:
            report["upstream_dat"] = dict(sha256=sidecar_pin, inherited=len(upstream.added_atoms))
        report["backbone"] = []
        source, backbone_record = repair_backbone(source, directory, report["backbone"])
        if single_gaps:
            from scripts.chemical_reconstruction_single_gap import fill_single_gaps

            report["single_gaps"] = []
            source, gap_record = fill_single_gaps(source, directory, report["single_gaps"])
            if backbone_record.merge(gap_record) != len(gap_record.added_atoms):
                raise ValueError("overlapping backbone and gap ownership")
        missing = inventory(source)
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
        source, ligand_record = repair_ligands(source, authorities, report["ligands"], local=local_carbonyl,
                                             retain_sulfate=retain_sulfate)
        if ligand_record.merge(backbone_record) != len(backbone_record.added_atoms):
            raise ValueError("overlapping backbone and ligand ownership")
        if not missing and not ligand_record.added_atoms and not report.get("edits"):
            report["status"] = "no-missing-canonical-heavy-atoms"
        elif not missing:
            report["pair"] = compose(directory, source, (), description=__doc__, prior=ligand_record, upstream=upstream,
                                     validate_pdb=lambda path: verify_backbone(path, backbone_record))
            report["status"] = "accepted"
        elif sidechain_only:
            from scripts.chemical_reconstruction_sidechain_only import sidechain_site

            preparation = prepare_source(source)
            raw, rounded, failures = [], [], []
            if preparation.removed_metadata:
                raise ValueError("sidechain checkpoint requires metadata repair")
            for row, (_, _, _, name, identity, mask) in zip(rows, declarations, strict=True):
                try:
                    before, after = sidechain_site(preparation, identity, name, name, mask, row)
                except ValueError as exc:
                    row["reason"] = str(exc)
                    failures.append(f"{row['key']}: {exc}")
                    continue
                raw.extend(before)
                rounded.extend(after)
            if failures:
                raise ValueError("; ".join(failures))
            if any(math.dist(a.position, b.position) < .7 for a, b in combinations(raw, 2)
                   if a.identity.component != b.identity.component):
                raise ValueError("raw sidechain proposals clash across sites")
            report["pair"] = compose(directory, source, rounded, description="Sidechain heavy-only reconstruction",
                                     prior=ligand_record, upstream=upstream,
                                     validate_pdb=lambda path: verify_backbone(path, backbone_record))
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
            report["pair"] = compose(directory, source, rounded, description=__doc__, prior=ligand_record, upstream=upstream,
                                     validate_pdb=lambda path: verify_backbone(path, backbone_record))
            report["status"] = "accepted"
    except ValueError as exc:
        report.update(status="refused", reason=str(exc))
    (directory/"decision.json").write_text(json.dumps(report, indent=2)+"\n")
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("run_directory", type=Path, help="new directory for decisions, evidence and accepted pair")
    parser.add_argument("--states", nargs="+", default=[],
                        choices=("ARG", "ASN", "ASP", "GLN", "GLU", "LEU", "LYS", "MET", "THR"),
                        help="declare canonical sidechain states at damaged protein sites (anionic ASP/GLU)")
    parser.add_argument("--ccd", nargs=3, action="append", default=[], metavar=("ID", "CIF", "SHA256"),
                        help="local CCD authority for every instance of a ligand (repeatable)")
    parser.add_argument("--local-carbonyl", action="store_true",
                        help="try a local CCD planar construction for one missing carbonyl O on rigid-fit refusal")
    parser.add_argument("--sidechain-only", action="store_true",
                        help="build sidechain heavy atoms without assigning H at peptide boundaries")
    parser.add_argument("--whole-protein-ph", type=float, metavar="PH",
                        help="complete protein and water H with PROPKA/Reduce and verify direct ff19SB system creation")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--sulfate-prmtop", type=Path, help="retain complete sulfate using dvbfixer parametrize prmtop")
    group.add_argument("--parametrize-sulfate", action="store_true", help="run GAFF2/PySCF RESP for retained sulfate")
    parser.add_argument("--mutate", action="append", default=[], metavar="CHAIN:RESNUM:AA",
                        help="replace a peptide sidechain, preserving its backbone")
    parser.add_argument("--standardize", action="store_true", help="convert known modified peptide residues to parents")
    parser.add_argument("--single-gaps", action="store_true", help="close uniquely numbered single internal SEQRES gaps")
    parser.add_argument("--strip-heterogens", action="store_true", help="remove non-polymer heterogens")
    parser.add_argument("--keep-water", action="store_true", help="retain waters when stripping heterogens")
    args = parser.parse_args()
    if (args.sulfate_prmtop or args.parametrize_sulfate) and args.whole_protein_ph is None:
        parser.error("sulfate parameters require --whole-protein-ph")
    result = reconstruct(args.input, args.run_directory, set(args.states), args.ccd, local_carbonyl=args.local_carbonyl,
                         whole_protein_ph=args.whole_protein_ph, sulfate_prmtop=args.sulfate_prmtop,
                         parametrize_sulfate=args.parametrize_sulfate, sidechain_only=args.sidechain_only,
                         mutations=args.mutate, standardize=args.standardize, strip_heterogens=args.strip_heterogens,
                         keep_water=args.keep_water, single_gaps=args.single_gaps)
    print(result["status"]+": "+str(args.run_directory/"decision.json"))
    if "reason" in result:
        print(result["reason"], file=sys.stderr)
    return int(result["status"] == "refused")


if __name__ == "__main__":
    sys.exit(main())
