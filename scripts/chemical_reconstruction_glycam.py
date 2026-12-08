"""Build a GLYCAM working view from pinned CCDs and immutable observed heavy atoms."""

import argparse
import json
import math
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

from openmm.app import Modeller, PDBFile
from scripts.chemical_reconstruction_backbone_file import insert_atoms
from scripts.chemical_reconstruction_glycam_readback import XML, _publish
from scripts.chemical_reconstruction_linked_probe import probe

from dvbfixer.ccd import load_ccd_component
from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source
from dvbfixer.chemical_reconstruction.source_preparation import prepare_source
from dvbfixer.ffutils import build_glycam_system
from dvbfixer.ffutils.geometry import assert_all_l, repair_misplaced_hydrogens
from dvbfixer.ffutils.variants import build_variants_list
from dvbfixer.glycam import PDB_TO_GLYCAM, convert_to_glycam
from dvbfixer.model.diffusion.protein_atoms import CANONICAL_HEAVY_ATOMS
from dvbfixer.prepare.pipeline import _run_propka_reduce_variants
from dvbfixer.protein_completion.links import parse_declared_links


def repair_sugars(source, authorities, decisions):
    lines, atoms = _parse_source(source)
    groups = defaultdict(list)
    protein = defaultdict(set)
    for a in atoms:
        if a.model != 1 or a.alternate_location or a.occurrence != 1 or a.element in {"H", "D"}:
            raise ValueError("GLYCAM requires a single unambiguous heavy-only model")
        if float(lines[a.line_index][54:60]) != 1:
            raise ValueError("GLYCAM requires full occupancy")
        if a.residue_name in CANONICAL_HEAVY_ATOMS:
            protein[a.chain_id, a.sequence_number, a.insertion_code, a.residue_name].add(a.name)
        elif a.residue_name != "HOH":
            groups[(a.chain_id, a.sequence_number, a.insertion_code), a.residue_name].append(a)
    for site, observed in protein.items():
        if observed - {"OXT"} != set(CANONICAL_HEAVY_ATOMS[site[-1]]):
            raise ValueError(f"{site}: GLYCAM requires a complete canonical protein heavy inventory")
    names = {name for _, name in groups}
    if not names or names != authorities.keys() or not names <= PDB_TO_GLYCAM.keys():
        raise ValueError("GLYCAM needs pinned CCDs for exactly the retained sugar types")
    repairs = []
    for (site, name), group in groups.items():
        component = authorities[name]
        expected = {a.name: a for a in component.heavy_atoms}
        observed = {a.name: a for a in group}
        if (
            len(observed) != len(group)
            or component.ambiguous
            or not observed.keys() <= expected.keys()
            or any(a.element != expected[k].element for k, a in observed.items())
        ):
            raise ValueError(f"{site}: incompatible CCD inventory")
        missing = [k for k in expected.keys() - observed.keys() if not expected[k].leaving]
        if not missing:
            continue
        if len(missing) != 1 or expected[missing[0]].element != "O":
            raise ValueError(f"{site}: unsupported glycan deletion {missing}")
        (target,) = missing
        result = probe(source, component, site, target)
        if not result["local_pass"] or not result["declared_links"]:
            raise ValueError(f"{site}/{target}: linked CCD placement refused: {result}")
        repairs.append((site, target, result["point"]))
        decisions.append(dict(site=site, atom=target, **result))
    if len(repairs) > 1:
        raise ValueError("only one peripheral oxygen deletion per linked complex is supported")
    for site, target, point in repairs:
        lines, atoms = _parse_source(source)
        group = [a for a in atoms if (a.chain_id, a.sequence_number, a.insertion_code) == site]
        source = insert_atoms(lines, atoms, group, {target: point})
    return source


def _hydrogens(template, residue):
    observed = {a.name: a.element for a in residue.atoms()}
    if observed != {a.name: a.element for a in template.atoms if a.element.symbol != "H"}:
        raise ValueError(f"{residue}: heavy atoms differ from selected GLYCAM template")
    pairs = []
    for i, j in template.bonds:
        a, b = template.atoms[i], template.atoms[j]
        if a.element.symbol == "H":
            pairs.append((a.name, b.name))
        elif b.element.symbol == "H":
            pairs.append((b.name, a.name))
    return pairs


def audit_sugar_graph(path, authorities, source):
    """Compare every retained sugar's heavy edges with its CCD in original names."""
    _, atoms = _parse_source(path.read_bytes())
    by_serial = {a.serial: a for a in atoms}
    original_lines, original_atoms = _parse_source(source)
    declared = parse_declared_links(original_lines, original_atoms)

    def key(a):
        return (a.chain_id, a.sequence_number, a.insertion_code, a.name)

    announced = {
        frozenset(
            (r.component.chain_id, r.component.sequence_number, r.component.insertion_code, r.name)
            for r in (link.left, link.right)
        )
        for link in declared
    }
    groups = defaultdict(dict)
    for a in atoms:
        if a.residue_name in authorities and a.element != "H":
            groups[key(a)[:3]][a.name] = a
    internal = defaultdict(set)
    inferred = []
    for left, right in PDBFile(str(path)).topology.bonds():
        a, b = (by_serial[int(atom.id)] for atom in (left, right))
        if (
            a.element == "H"
            or b.element == "H"
            or not {a.residue_name, b.residue_name} & authorities.keys()
        ):
            continue
        x, y = key(a), key(b)
        if x[:3] == y[:3]:
            internal[x[:3]].add(frozenset((a.name, b.name)))
        elif frozenset((x, y)) not in announced:
            # Only a missing Asn N-glycosylation annotation may be inferred.
            sugar, asn = (a, b) if a.residue_name in authorities else (b, a)
            if not (
                asn.residue_name == "ASN"
                and asn.name == "ND2"
                and sugar.name == "C1"
                and sugar.residue_name in {"NAG", "NDG"}
                and 1.25 <= math.dist(a.position, b.position) <= 1.65
            ):
                raise ValueError(f"unverified inferred external sugar bond {x}–{y}")
            inferred.append((x, y))
    for site, group in groups.items():
        component = authorities[next(iter(group.values())).residue_name]
        expected = {
            frozenset((b.atom1, b.atom2))
            for b in component.bonds
            if b.atom1 in group and b.atom2 in group
        }
        if expected != internal[site]:
            raise ValueError(
                f"{site}: saved heavy bond graph differs from {component.component_id} CCD"
            )
    return inferred


def run(args, report):
    raw = args.input.read_bytes()
    projection = prepare_source(raw)
    if projection.removed_metadata and not args.clean_conect:
        raise ValueError("GLYCAM input requires explicit --clean-conect")
    if not args.keep_water and any(
        l[17:20] == "HOH"
        for l in projection.prepared_text.splitlines()
        if l.startswith(("ATOM  ", "HETATM"))
    ):
        raise ValueError("use --keep-water for a retained, observed water environment")
    authorities = {
        name: load_ccd_component(Path(path), name, expected_sha256=digest)
        for name, path, digest in args.ccd
    }
    if len(authorities) != len(args.ccd):
        raise ValueError("duplicate CCD declaration")
    report["ccd_sha256"] = {name: c.provenance.sha256 for name, c in authorities.items()}
    report["placements"] = []
    checkpoint = args.directory / "heavy.pdb"
    checkpoint.write_bytes(
        repair_sugars(projection.prepared_text.encode("ascii"), authorities, report["placements"])
    )
    working = args.directory / "glycam-heavy.pdb"
    convert_to_glycam(str(checkpoint), str(working), add_roh=False)
    pdb = PDBFile(str(working))
    assert_all_l(pdb.topology, pdb.positions)
    ff = build_glycam_system(list(XML), pdb.topology, pdb.positions)
    stages = {}
    states = _run_propka_reduce_variants(checkpoint, args.ph, None, stage_status=stages)
    if stages != {"propka": "completed", "reduce": "completed"}:
        raise ValueError(f"protonation engines incomplete: {stages}")
    states = {(ch, str(n), ic): state for (ch, n, ic), state in states.items()}
    variants = build_variants_list(pdb.topology, states) or [None] * pdb.topology.getNumResidues()
    for r in pdb.topology.residues():
        if r.name not in CANONICAL_HEAVY_ATOMS and r.name != "HOH":
            if r.name not in ff._templates:
                raise ValueError(f"{r}: unknown linked GLYCAM template")
            variants[r.index] = _hydrogens(ff._templates[r.name], r)
    model = Modeller(pdb.topology, pdb.positions)
    model.addHydrogens(ff, pH=min(args.ph, 9.99), variants=variants)
    repair_misplaced_hydrogens(model.topology, model.positions)
    reference = args.directory / "glycam-reference.pdb"
    with reference.open("w") as stream:
        PDBFile.writeFile(model.topology, model.positions, stream, keepIds=True)
    # OpenMM does not write every bond for mixed polymer/carbohydrate sites.
    lines = reference.read_text().splitlines(True)
    ids = [int(l[6:11]) for l in lines if l.startswith(("ATOM  ", "HETATM"))]
    lines = [l for l in lines if not l.startswith("CONECT") and l.strip() != "END"]
    lines.extend(f"CONECT{ids[a.index]:5d}{ids[b.index]:5d}\n" for a, b in model.topology.bonds())
    reference.write_text("".join(lines) + "END\n")
    with TemporaryDirectory(dir=args.directory) as tmp:
        pair = Path(tmp) / "pair"
        pair.mkdir()
        report["readback"] = _publish(args.input, checkpoint, reference, pair)
        report["inferred_glycosylation"] = audit_sugar_graph(
            pair / "prepared.pdb", authorities, projection.prepared_text.encode("ascii")
        )
        for ext in ("pdb", "dat"):
            (pair / f"prepared.{ext}").rename(pair / f"output.{ext}")
        pair.rename(args.directory / "accepted")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--ccd", nargs=3, action="append", required=True)
    parser.add_argument("--ph", type=float, required=True)
    parser.add_argument("--clean-conect", action="store_true")
    parser.add_argument("--keep-water", action="store_true")
    args = parser.parse_args()
    args.directory.mkdir(exist_ok=False)
    report = {}
    try:
        run(args, report)
        report["status"] = "accepted"
    except Exception as exc:
        report.update(status="refused", reason=str(exc))
        raise
    finally:
        (args.directory / "decision.json").write_text(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
