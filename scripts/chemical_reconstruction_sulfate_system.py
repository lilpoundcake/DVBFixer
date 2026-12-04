"""Use a dvbfixer-parametrize sulfate prmtop in a retained ff19SB complex."""
import argparse
import xml.etree.ElementTree as ET
from io import StringIO
from pathlib import Path

import parmed
from openmm import NonbondedForce, unit
from openmm.app import ForceField, PDBFile
from parmed.openmm import OpenMMParameterSet


def build_system(prmtop, pdb, output_xml):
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
    ffxml = ET.tostring(xml, encoding="unicode")
    structure = PDBFile(str(pdb))
    ff = ForceField("amber19/protein.ff19SB.xml", "amber19/tip3p.xml", StringIO(ffxml))
    system = ff.createSystem(structure.topology)
    nb = next(f for f in system.getForces() if isinstance(f, NonbondedForce))
    residues = [r for r in structure.topology.residues() if r.name == "SO4"]
    if not residues or system.getNumParticles() != structure.topology.getNumAtoms():
        raise ValueError("whole-system sulfate or particle inventory mismatch")
    for r in residues:
        if {frozenset((a.name, b.name)) for a, b in r.internal_bonds()} != edges or list(r.external_bonds()):
            raise ValueError("expected isolated sulfate with intact bonds")
        charge = sum(nb.getParticleParameters(a.index)[0].value_in_unit(unit.elementary_charge) for a in r.atoms())
        if abs(charge + 2) > 1e-4:
            raise ValueError("whole-system sulfate charge mismatch")
    with output_xml.open("x") as stream:
        stream.write(ffxml)
    return system.getNumParticles(), len(residues)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("prmtop", "pdb", "output_xml"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    particles, ions = build_system(args.prmtop, args.pdb, args.output_xml)
    print(f"Direct system: {particles} particles, {ions} retained sulfate dianions")
