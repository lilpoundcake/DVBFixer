"""Case-tested LEaP preparation of deposited 1JST ATP, with an explicit particle map."""

import argparse
import hashlib
import json
import math
import shutil
import subprocess
import sys
from collections import Counter, defaultdict
from dataclasses import asdict
from pathlib import Path

import numpy as np
from openmm import Context, Platform, VerletIntegrator, XmlSerializer, unit
from openmm.app import AmberPrmtopFile, PDBFile
from scipy.spatial import cKDTree
from scripts.chemical_reconstruction_backbone_file import insert_atoms
from scripts.chemical_reconstruction_linked_probe import probe

from dvbfixer.ccd import load_ccd_component
from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source
from dvbfixer.chemical_reconstruction.source_preparation import prepare_source
from dvbfixer.ffutils.dat import DatRecord
from dvbfixer.ffutils.geometry import assert_all_l, detect_misplaced_hydrogens
from dvbfixer.pdb_component_reconstruction import update_master_counts
from dvbfixer.protein_completion.links import parse_declared_links

# Independent native/held-out controls: docs/research/1jst-deposited-atp-readback.json.
# The fingerprint binds all force terms, charges, ordering and nonbonded exceptions;
# never admit an untested chemical assembly just because createSystem succeeds.
SYSTEM_SHA256 = "7147717236d6f60e9eb8f6698320591539b7dfcc5c25d31c568b2aa1fb883f82"
PINS = {
    "ATP.lib": "5da96bd9277aac3b7e8cd4d9f2b0cb6e206e7b0c06a0fe9627c53e4d84fca367",
    "ATP.frcmod": "ed31e49aa3f72cec6fd4b67d56499d843ae63e9ee2daf5ad220768572b4247b2",
}
CCD = {
    "ATP": "06d876e9fe28b6981725288cd03943818ef6faf4839782c2a0a8929d65c85336",
    "MN": "34069721472535643756eb140039ced4053cec1f4814f69658e7b244ee2bebc6",
    "TPO": "d642585cb6396dd78eccb0240a3ed654a27b772881e719b8d3d298cd57d57b1b",
}


def key(atom):
    return atom.chain_id, atom.sequence_number, atom.insertion_code, atom.name


def checkpoint(source, authorities, report):
    lines, atoms = _parse_source(source)
    if any(
        a.model != 1
        or a.alternate_location
        or a.occurrence != 1
        or a.element in {"H", "D"}
        or float(lines[a.line_index][54:60]) != 1
        for a in atoms
    ):
        raise ValueError("the deposited-ATP model requires unambiguous full-occupancy heavy atoms")
    repairs = []
    for chain in ("A", "C"):
        for name, number in (("TPO", "160"), ("MN", "299"), ("ATP", "300")):
            site = chain, number, ""
            group = [a for a in atoms if key(a)[:3] == site]
            component = authorities[name]
            expected = {a.name: a.element for a in component.heavy_atoms}
            if name == "TPO":
                del expected["OXT"]  # peptide-linked, not the isolated dictionary species
            if not group or any(
                a.residue_name != name or expected.get(a.name) != a.element for a in group
            ):
                raise ValueError(f"{site}: incompatible {name} heavy inventory")
            missing = expected.keys() - {a.name for a in group}
            if missing:
                if missing != {"TPO": {"O1P"}, "ATP": {"N6"}}.get(name):
                    raise ValueError(f"{site}: unsupported {name} deletion {sorted(missing)}")
                (target,) = missing
                proposal = probe(source, component, site, target)
                if not proposal["local_pass"]:
                    raise ValueError(f"{site}/{target}: rounded CCD geometry failed")
                repairs.append((group, target, proposal))
    if len(repairs) > 1:
        raise ValueError("the deposited-ATP model supports one peripheral deletion per complex")
    for group, target, proposal in repairs:
        report["placement"] = dict(site=key(group[0])[:3], target=target, **proposal)
        source = insert_atoms(lines, atoms, group, {target: proposal["point"]})
    return source


def build(heavy, stage):
    lines, atoms = _parse_source(heavy)
    last_site = None
    work = []
    for line in lines:
        if line.startswith(("ATOM  ", "HETATM")):
            if line[17:20].strip() in {"ATP", "MN", "HOH"} and line[21:27] != last_site:
                work.append("TER\n")
            last_site = line[21:27]
            work.append(line)
        elif line.startswith("TER"):
            work.append(line)
    (stage / "working.pdb").write_text("".join(work) + "END\n")
    for name, pin in PINS.items():
        data = (Path(sys.prefix) / "dat/SIRAH/AAparams" / name).read_bytes()
        if hashlib.sha256(data).hexdigest() != pin:
            raise ValueError(f"unverified installed ATP parameters: {name}")
        (stage / name).write_bytes(data)
    (stage / "build.leap").write_text(
        "source leaprc.protein.ff19SB\nsource leaprc.phosaa19SB\nsource leaprc.water.tip3p\n"
        "source leaprc.gaff2\nloadamberparams ATP.frcmod\nloadoff ATP.lib\nm = loadpdb working.pdb\n"
        "saveamberparm m system.prmtop system.inpcrd\nsavepdb m leap.pdb\nquit\n"
    )
    with (stage / "leap.log.txt").open("w") as log:
        subprocess.run(
            [str(Path(sys.prefix) / "bin/tleap"), "-f", "build.leap"],
            cwd=stage,
            stdout=log,
            stderr=subprocess.STDOUT,
            check=True,
        )
    return atoms


def materialize(source, heavy, stage, bundle):
    lines, observed = _parse_source(source)
    sites = list(dict.fromkeys(key(a)[:3] for a in heavy))
    expected = {key(a): a for a in heavy}
    fixed = {key(a): a for a in observed}
    last = {key(a)[:3]: a.line_index for a in observed}
    dat = DatRecord()
    ids = []
    additions = defaultdict(list)
    serial = max(
        [a.serial for a in observed]
        + [int(l[6:11]) for l in lines if l.startswith("TER") and l[6:11].strip()]
    )
    matched = set()
    for line in (stage / "leap.pdb").read_text().splitlines(True):
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        site = sites[int(line[22:26]) - 1]
        name = line[12:16].strip()
        identity = (*site, name)
        element = line[76:78].strip().upper()
        if element != "H":
            atom = expected.get(identity)
            point = tuple(float(line[i : i + 8]) for i in (30, 38, 46))
            if not atom or atom.element != element or atom.position != point or identity in matched:
                raise ValueError(f"LEaP changed heavy identity/coordinates: {identity}")
            matched.add(identity)
        if identity in fixed:
            ids.append(fixed[identity].serial)
            continue
        i = last[site]
        parent = lines[i]
        while i + 1 < len(lines) and lines[i + 1].startswith("ANISOU"):
            i += 1
        serial += 1
        ids.append(serial)
        additions[i].append(
            parent[:6] + f"{serial:5d} " + line[12:16] + " " + parent[17:27] + line[27:]
        )
        dat.added_atoms.append(
            dict(
                chain=site[0],
                resid=site[1],
                icode=site[2],
                atom=name,
                element=element,
                resname=parent[17:20].strip(),
            )
        )
    if matched != expected.keys() or len(set(ids)) != len(ids) or serial > 99999:
        raise ValueError("incomplete or ambiguous LEaP atom correspondence")
    parm = AmberPrmtopFile(str(stage / "system.prmtop"))
    if len(ids) != parm.topology.getNumAtoms():
        raise ValueError("PRMTOP particle inventory differs from LEaP PDB")
    edges = {tuple(sorted((ids[a.index], ids[b.index]))) for a, b in parm.topology.bonds()}
    existing = set()
    for line in lines:
        if line.startswith("CONECT"):
            ns = [int(line[j : j + 5]) for j in range(6, len(line.rstrip()), 5)]
            existing.update(tuple(sorted((ns[0], n))) for n in ns[1:])
    rows = [row for i, l in enumerate(lines) for row in (l, *additions[i])]
    j = next(
        (i for i, l in enumerate(rows) if l.startswith("MASTER") or l.strip() == "END"), len(rows)
    )
    rows[j:j] = [f"CONECT{a:5d}{b:5d}\n" for a, b in sorted(edges - existing)]
    (bundle / "output.pdb").write_text(
        "".join(update_master_counts(rows, len(ids), sum(l.startswith("CONECT") for l in rows)))
    )
    dat.save(bundle / "output.dat")
    (bundle / "index-to-serial.json").write_text(json.dumps(ids))
    shutil.copyfile(stage / "system.prmtop", bundle / "system.prmtop")


def verify(raw, bundle):
    lines, atoms = _parse_source((bundle / "output.pdb").read_bytes())
    old_lines, old_atoms = _parse_source(raw)
    saved = Counter(lines[a.line_index] for a in atoms)
    original = Counter(old_lines[a.line_index] for a in old_atoms)
    lookup = {key(a): a for a in atoms}
    added = lookup.keys() - {key(a) for a in old_atoms}
    if (
        original - saved
        or len(lookup) != len(atoms)
        or added != DatRecord.load(bundle / "output.dat").added_keys()
    ):
        raise ValueError("observations or .dat differ on readback")
    ids = json.loads((bundle / "index-to-serial.json").read_text())
    pdb = PDBFile(str(bundle / "output.pdb"))
    topo = AmberPrmtopFile(str(bundle / "system.prmtop"))
    system = topo.createSystem()
    if hashlib.sha256(XmlSerializer.serialize(system).encode()).hexdigest() != SYSTEM_SHA256:
        raise ValueError("the complete force-field assignment differs from the verified 1JST model")
    pp = pdb.positions.value_in_unit(unit.angstrom)
    by_serial = {int(a.id): a for a in pdb.topology.atoms()}
    if len(ids) != len(by_serial) or set(ids) != by_serial.keys():
        raise ValueError("particle map is not a bijection onto the saved PDB")
    for particle, serial in zip(topo.topology.atoms(), ids, strict=True):
        atom = by_serial[serial]
        if (atom.name, atom.element, atom.residue.index, atom.residue.name) != (
            particle.name,
            particle.element,
            particle.residue.index,
            particle.residue.name,
        ):
            raise ValueError(f"PRMTOP particle identity differs at PDB serial {serial}")
    xyz = np.array([pp[by_serial[n].index] for n in ids])
    coords = xyz * unit.angstrom
    bonds = {frozenset((ids[a.index], ids[b.index])) for a, b in topo.topology.bonds()}
    mn_edges = set()
    peptide = set()
    for link in parse_declared_links(lines, atoms):
        ends = [
            lookup[
                (
                    r.component.chain_id,
                    r.component.sequence_number,
                    r.component.insertion_code,
                    r.name,
                )
            ]
            for r in (link.left, link.right)
        ]
        edge = frozenset(a.serial for a in ends)
        if (
            not link.reported_distance
            or abs(math.dist(*(a.position for a in ends)) - link.reported_distance) > 0.02
        ):
            raise ValueError("declared contact distance differs from observed coordinates")
        if any(a.element == "MN" for a in ends):
            mn_edges.add(edge)
        elif all(a.name in {"C", "N"} for a in ends) and any(a.residue_name == "TPO" for a in ends):
            peptide.add(edge)
        else:
            raise ValueError("unsupported declared linkage")

    def named_edge(chain, left, right):
        return frozenset(lookup[(chain, number, "", name)].serial for number, name in (left, right))

    expected_mn = {named_edge(c, ("299", "MN"), ("132", "OD1")) for c in ("A", "C")}
    expected_mn.update(
        named_edge(c, ("299", "MN"), ("300", name))
        for c, name in (("A", "O2A"), ("C", "O2G"), ("C", "O5'"))
    )
    expected_peptide = {
        named_edge(c, left, right)
        for c in ("A", "C")
        for left, right in ((("159", "C"), ("160", "N")), (("160", "C"), ("161", "N")))
    }
    if (
        mn_edges != expected_mn
        or peptide != expected_peptide
        or bonds & mn_edges
        or not peptide <= bonds
    ):
        raise ValueError("linked TPO or nonbonded Mn coordination mismatch")
    shell = set()
    for chain in ("A", "C"):
        ion = lookup[chain, "299", "", "MN"]
        shell.update(
            frozenset((ion.serial, a.serial))
            for a in atoms
            if a.element in {"O", "N", "S"} and math.dist(ion.position, a.position) < 3
        )
    if shell != expected_mn | {named_edge("A", ("299", "MN"), ("145", "OD2"))}:
        raise ValueError("observed Mn donor environment differs from the verified deposited sites")
    graph = {frozenset((int(a.id), int(b.id))) for a, b in pdb.topology.bonds()}
    if bonds - graph or not graph - bonds <= mn_edges:
        raise ValueError("PDB graph differs outside verified Mn contacts")
    assert_all_l(topo.topology, coords)
    if detect_misplaced_hydrogens(topo.topology, coords):
        raise ValueError("misplaced hydrogen on rounded readback")
    residues = [a.residue.index for a in topo.topology.atoms()]
    if any(residues[i] != residues[j] for i, j in cKDTree(xyz).query_pairs(0.70)):
        raise ValueError("inter-residue contact under 0.70 angstrom")
    ctx = Context(system, VerletIntegrator(0.001), Platform.getPlatformByName("CPU"))
    ctx.setPositions(coords)
    energy = (
        ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    )
    if not math.isfinite(energy):
        raise ValueError("nonfinite initial energy")
    return dict(
        particles=len(ids),
        observations=len(original),
        added=len(added),
        system_sha256=SYSTEM_SHA256,
        initial_energy_kJ_mol=energy,
        metal_contacts=len(mn_edges),
        peptide_links=len(peptide),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--ccd", action="append", nargs=3, required=True)
    parser.add_argument("--clean-conect", action="store_true")
    args = parser.parse_args()
    stage = args.directory
    stage.mkdir(exist_ok=False)
    report = {"profile": "1jst-deposited-atp"}
    try:
        specs = {name: pin for name, _, pin in args.ccd}
        if len(args.ccd) != 3 or specs != CCD:
            raise ValueError("expected verified ATP, TPO and MN dictionaries")
        if args.input.with_suffix(".dat").exists():
            raise ValueError("this raw-input profile does not accept existing .dat ownership")
        authorities = {
            n: load_ccd_component(Path(path), n, expected_sha256=pin) for n, path, pin in args.ccd
        }
        with args.input.open("rb") as stream:
            raw = stream.read(16 * 1024 * 1024 + 1)
        if len(raw) > 16 * 1024 * 1024:
            raise ValueError("input exceeds reconstruction limit")
        projection = prepare_source(raw)
        if projection.removed_metadata and not args.clean_conect:
            raise ValueError("use --clean-conect for dangling metadata")
        source = projection.prepared_text.encode("ascii")
        report.update(
            input_sha256=hashlib.sha256(raw).hexdigest(),
            ccd=specs,
            parameter_sha256=PINS,
            states={
                "ATP": "deposited oxygen-only tetraanion",
                "TPO": "peptide dianion",
                "MN": "nonbonded Mn(II)",
                "protein": "LEaP templates",
            },
            removed_metadata=[asdict(m) for m in projection.removed_metadata],
        )
        heavy = build(checkpoint(source, authorities, report), stage)
        bundle = stage / "candidate"
        bundle.mkdir()
        materialize(source, heavy, stage, bundle)
        report["readback"] = verify(raw, bundle)
        report["output_sha256"] = {
            p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in bundle.iterdir()
        }
        bundle.rename(stage / "accepted")
        report["status"] = "accepted"
    except Exception as exc:
        report.update(status="refused", reason=str(exc))
        raise
    finally:
        (stage / "decision.json").write_text(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
