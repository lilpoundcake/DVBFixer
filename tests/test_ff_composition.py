"""Composition detection is separate from OpenMM's check of actual topology."""
from pathlib import Path

import pytest

from dvbfixer.ffutils import FF_ALIASES, resolve_ff


def _input(path: Path, *names: str) -> Path:
    path.write_text("".join(
        f"HETATM{i:5d}  C1  {name:>3s}{' ' if len(name) < 4 else ''}a{i:4d}"
        "       1.000   2.000   3.000  1.00  0.00           C\n"
        for i, name in enumerate(names, 1)
    ) + "END\n")
    return path


@pytest.mark.parametrize(("names", "expected"), [
    (("ALA", "NA", "HOH", "DAN"), "amber"),
    (("ALA", "DA", "DT"), "amber+nucleic"),
    (("G", "A", "C", "U"), "amber+nucleic"),
    (("DA5", "DG3"), "amber+nucleic"),
    (("POPC", "ALA"), "amber+lipid"),
    (("DOPC", "DA", "U"), "amber+lipid"),
    (("POPC", "NAG", "DA", "U", "ALA"), "amber+glycam"),
    (("0YB", "POPE", "DC"), "amber+glycam"),
    (("HSD", "POPC", "DA", "0YB"), "charmm"),
])
def test_auto_components(tmp_path, names, expected):
    source = _input(tmp_path / "input.pdb", *names)
    xml, alias, _ = resolve_ff("auto", source)
    assert alias == expected
    assert len(xml) == len(set(xml))
    xml.append("user.xml")
    assert "user.xml" not in FF_ALIASES[alias]


def test_mixed_summary_and_explicit_choice(tmp_path):
    source = _input(tmp_path / "mixed.pdb", "GLY", "DA", "A", "POPC", "NA", "LIG", "HOH")
    _, _, reason = resolve_ff("auto", source)
    for label in ("protein: GLY", "DNA: DA", "RNA: A", "lipid: POPC",
                  "ion: NA", "other/possible ligand: LIG", "water: HOH"):
        assert label in reason
    assert resolve_ff("amber19", source)[1] == "amber19"
    assert resolve_ff("charmm2024", source)[1] == "charmm2024"
    assert resolve_ff(["custom.xml"], source) == (["custom.xml"], "custom", None)


def test_mixed_template_compatibility(tmp_path):
    """Construct a bonded template control, without claiming experimental PDB coverage."""
    from openmm.app import Topology

    from dvbfixer.ffutils import load_forcefield

    source = _input(tmp_path / "mixed.pdb", "ALA", "DA", "A", "POPC", "0YB")
    xml, alias, _ = resolve_ff("auto", source)
    assert alias == "amber+glycam"
    ff = load_forcefield(*xml)
    top = Topology()
    for names in (("NALA", "CALA"), ("DA5", "DC3"), ("A5", "U3"), ("POPC",), ("0YB", "ROH")):
        chain = top.addChain()
        endpoints = []
        for name in names:
            template = ff._templates[name]
            residue = top.addResidue(name, chain)
            atoms = [top.addAtom(a.name, a.element, residue) for a in template.atoms]
            for i, j in template.bonds:
                top.addBond(atoms[i], atoms[j])
            endpoints.extend(atoms[i] for i in template.externalBonds)
        if endpoints:
            top.addBond(*endpoints)
    assert not ff.getUnmatchedResidues(top)
    assert ff.createSystem(top, ignoreExternalBonds=True).getNumParticles() == top.getNumAtoms()


def test_lipid_names_survive_openmm_and_glycam_round_trip(tmp_path):
    from openmm.app import PDBFile, Topology, element

    from dvbfixer.ffutils.pdb_output import write_pdb
    from dvbfixer.glycam import convert_to_glycam

    topology = Topology()
    for chain, name in (("d", "POPC"), ("D", "POPE")):
        residue = topology.addResidue(name, topology.addChain(chain), "82", "A")
        topology.addAtom("P", element.phosphorus, residue)
    path = tmp_path / "lipids.pdb"
    with path.open("w") as stream:
        write_pdb(topology, [(0, 0, 0), (1, 0, 0)], stream)
    converted = tmp_path / "converted.pdb"
    convert_to_glycam(str(path), str(converted))
    for pdb in (path, converted):
        assert resolve_ff("auto", pdb)[1] == "amber+lipid"
        residues = PDBFile(str(pdb)).topology.residues()
        assert [(r.name, r.chain.id, r.id, r.insertionCode) for r in residues] == [
            ("POPC", "d", "82", "A"), ("POPE", "D", "82", "A"),
        ]


def test_failed_and_excluded_residue_diagnostics(capsys):
    from openmm.app import ForceField, Topology, element

    from dvbfixer.ffutils import report_ff_exclusions
    from dvbfixer.minimize.pipeline import _report_template_failure

    top = Topology()
    residue = top.addResidue("LIG", top.addChain("d"), "82", "A")
    top.addAtom("C1", element.carbon, residue)
    _report_template_failure(ForceField(), top)
    report_ff_exclusions(top.residues())
    output = capsys.readouterr().out
    assert "d/LIG82A" in output
    assert "excluded 1 residue from minimization" in output
