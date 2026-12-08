"""Use a dvbfixer-parametrize sulfate prmtop in a retained ff19SB complex."""
import argparse
import math
import subprocess
import sys
import xml.etree.ElementTree as ET
from io import StringIO
from itertools import combinations
from pathlib import Path

import numpy as np
import parmed
from openmm import NonbondedForce, unit
from openmm.app import ForceField, PDBFile
from parmed.openmm import OpenMMParameterSet
from scripts.chemical_reconstruction_ligand_file import complete_isolated_bonds

from dvbfixer.chemical_reconstruction.measurement import angle_degrees
from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source
from dvbfixer.diagnose.geometry import VDW_RADII_ANGSTROM
from dvbfixer.pdb_component_reconstruction import (
    _component_ref,
    _external_links,
)


def repair_sulfate_oxygen(source, identity):
    """Complete one oxygen of an explicitly requested isolated sulfate dianion."""
    from scripts.chemical_reconstruction_backbone_file import insert_atoms

    lines, atoms = _parse_source(source)
    group = [a for a in atoms if _component_ref(a)==identity]
    points = {a.name:np.array(a.position) for a in group}
    expected = {"S":"S",**dict.fromkeys(("O1","O2","O3","O4"),"O")}
    missing = expected.keys()-points.keys()
    if (len(group)!=len(points) or any(expected.get(a.name)!=a.element for a in group)
        or (missing and (len(missing)!=1 or "S" in missing))):
        raise ValueError("parameterized sulfate needs the exact five atoms or one missing oxygen")
    if _external_links(lines,atoms,group) or any(a.alternate_location or float(lines[a.line_index][54:60])!=1 for a in group):
        raise ValueError("sulfate requires full occupancy and no covalent/coordination links")
    if not missing:
        return source,None
    oxygen, = missing
    offsets = np.array([points[n]-points["S"] for n in sorted(points) if n!="S"])
    lengths = np.linalg.norm(offsets,axis=1)
    if np.min(lengths)<1.35 or np.max(lengths)>1.60:
        raise ValueError("sulfate S-O anchors outside geometry range")
    direction = -np.sum(offsets/lengths[:,None],axis=0)
    if np.linalg.norm(direction)<.1:
        raise ValueError("degenerate sulfate tetrahedron")
    p = tuple(np.round(points["S"]+np.mean(lengths)*direction/np.linalg.norm(direction),3))
    points[oxygen] = p
    if any(abs(angle_degrees(points[a],points["S"],points[b])-109.47)>12
           for a,b in combinations(sorted(points.keys()-{"S"}),2)):
        raise ValueError("invalid sulfate tetrahedral angles")
    shell = []
    for atom in atoms:
        if atom in group:
            continue
        cutoff = 1.52 + VDW_RADII_ANGSTROM.get(atom.element, 1.7) - .9
        if math.dist(atom.position, points["S"]) <= max(lengths) + cutoff + .01:
            shell.append((atom,cutoff))
    blockers = [(a,cut) for a,cut in shell if math.dist(a.position,p) <= cut]
    if blockers:
        # Search the permitted tetrahedral angles at the observed mean S–O
        # length. Rank by geometry, never by the deleted atom's position.
        axial = direction / np.linalg.norm(direction)
        first = np.cross(axial, offsets[0])
        first /= np.linalg.norm(first)
        second = np.cross(axial, first)
        phi = np.radians(np.arange(360))
        plane = np.cos(phi)[:, None] * first + np.sin(phi)[:, None] * second
        unit_offsets = offsets / lengths[:, None]
        best = None
        for tilt in np.radians(np.arange(0.25, 25.25, 0.25)):
            candidates = np.round(
                points["S"] + lengths.mean() * (np.cos(tilt) * axial + np.sin(tilt) * plane), 3
            )
            unit = candidates - points["S"]
            unit /= np.linalg.norm(unit, axis=1)[:, None]
            deviations = np.max(
                np.abs(np.degrees(np.arccos(np.clip(unit @ unit_offsets.T, -1, 1))) - 109.47),
                axis=1,
            )
            feasible = deviations <= 12
            for a, cut in shell:
                feasible &= np.linalg.norm(candidates - a.position, axis=1) > cut
            for i in np.flatnonzero(feasible):
                rank = (deviations[i], tilt, tuple(candidates[i]))
                if best is None or rank < best:
                    best = rank
        if best is None:
            atom, cutoff = blockers[0]
            raise ValueError(
                f"rebuilt sulfate {oxygen} clashes with retained context: "
                f"{atom.chain_id}/{atom.residue_name}{atom.sequence_number}"
                f"{atom.insertion_code}/{atom.name} at {math.dist(atom.position, p):.3f} Å "
                f"(minimum {cutoff:.3f} Å)"
            )
        p = best[-1]
    result = insert_atoms(lines, atoms, group, {oxygen: p})
    rows, completed = _parse_source(result)
    ids = {a.name: a.serial for a in completed if _component_ref(a) == identity}
    result = complete_isolated_bonds(
        rows, len(completed), ids, [("S", n) for n in points if n != "S"]
    )
    return result,dict(chain=identity.chain_id,resid=identity.sequence_number,
        icode=identity.insertion_code,resname="SO4",atom=oxygen,element="O")


def parametrize_sulfate(source, directory):
    """Run the project's existing GAFF2/RESP CLI on one intact sulfate."""
    directory.mkdir()
    lines, atoms = _parse_source(source)
    groups = {}
    for atom in atoms:
        if atom.residue_name == "SO4":
            groups.setdefault((atom.chain_id, atom.sequence_number, atom.insertion_code), []).append(atom)
    for group in groups.values():
        if len(group) == 5 and all(not a.alternate_location and float(lines[a.line_index][54:60]) == 1
                                   for a in group):
            break
    else:
        raise ValueError("no complete full-occupancy reference sulfate for RESP")
    path = directory/"SO4.pdb"
    path.write_text("".join(lines[a.line_index] for a in group)+"END\n")
    prefix = directory/"SO4"
    command = [sys.executable, "-m", "dvbfixer.cli", "parametrize", str(path), "-n", "SO4",
               "--net-charge", "-2", "-c", "resp", "--qm-engine", "pyscf", "--keep-intermediate", "-o", str(prefix)]
    with (directory/"parametrize.log").open("w") as log:
        result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=False)
    prmtop = directory/"SO4_mol.prmtop"
    if result.returncode or not prmtop.is_file():
        raise ValueError(f"sulfate parameterization failed; see {directory/'parametrize.log'}")
    return prmtop


def sulfate_xml(prmtop):
    ion = parmed.load_file(str(prmtop))
    names = {atom.name: atom.atomic_number for atom in ion.atoms}
    expected = {"S": 16, **dict.fromkeys(("O1", "O2", "O3", "O4"), 8)}
    if len(ion.residues) != 1 or ion.residues[0].name != "SO4" or names != expected or len(ion.atoms) != 5:
        raise ValueError("expected an isolated five-atom SO4 template")
    edges = {frozenset((bond.atom1.name, bond.atom2.name)) for bond in ion.bonds}
    if edges != {frozenset(("S", name)) for name in expected if name != "S"}:
        raise ValueError("expected four sulfate S–O bonds")
    if abs(sum(a.charge for a in ion.atoms) + 2) > 1e-4:
        raise ValueError("expected sulfate charge -2")
    parameters = OpenMMParameterSet.from_structure(ion)
    parameters.residues["SO4"] = parmed.modeller.ResidueTemplate.from_residue(ion.residues[0])
    text = StringIO()
    parameters.write(text)
    xml = ET.fromstring(text.getvalue())
    # This star graph has no atom pair separated by three bonds. ParmEd
    # infers unit scaling without torsions; use Amber's global 1-4 scales.
    xml.find("NonbondedForce").attrib.update(coulomb14scale=str(1/1.2), lj14scale="0.5")
    return ET.tostring(xml, encoding="unicode")


def build_system(prmtop, pdb, output_xml):
    ffxml = sulfate_xml(prmtop)
    structure = PDBFile(str(pdb))
    ff = ForceField("amber19/protein.ff19SB.xml", "amber19/tip3p.xml", StringIO(ffxml))
    system = ff.createSystem(structure.topology)
    count = verify_sulfates(system, structure.topology)
    with output_xml.open("x") as stream:
        stream.write(ffxml)
    return system.getNumParticles(), count


def verify_sulfates(system, topology):
    edges = {frozenset(("S", f"O{i}")) for i in range(1, 5)}
    nb = next(f for f in system.getForces() if isinstance(f, NonbondedForce))
    residues = [r for r in topology.residues() if r.name == "SO4"]
    if not residues or system.getNumParticles() != topology.getNumAtoms():
        raise ValueError("whole-system sulfate or particle inventory mismatch")
    for r in residues:
        if {frozenset((a.name, b.name)) for a, b in r.internal_bonds()} != edges or list(r.external_bonds()):
            raise ValueError("expected isolated sulfate with intact bonds")
        charge = sum(nb.getParticleParameters(a.index)[0].value_in_unit(unit.elementary_charge) for a in r.atoms())
        if abs(charge + 2) > 1e-4:
            raise ValueError("whole-system sulfate charge mismatch")
    return len(residues)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("prmtop", "pdb", "output_xml"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    particles, ions = build_system(args.prmtop, args.pdb, args.output_xml)
    print(f"Direct system: {particles} particles, {ions} retained sulfate dianions")
