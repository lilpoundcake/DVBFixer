"""Use a dvbfixer-parametrize sulfate prmtop in a retained ff19SB complex."""
import argparse
import subprocess
import sys
import xml.etree.ElementTree as ET
from io import StringIO
from pathlib import Path

import parmed
from openmm import NonbondedForce, unit
from openmm.app import ForceField, PDBFile
from parmed.openmm import OpenMMParameterSet

from dvbfixer.chemical_reconstruction.observed_peptide import _parse_source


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
