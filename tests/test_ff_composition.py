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


def test_all_registered_lipids_and_nucleotides_select_available_templates(tmp_path):
    from dvbfixer.ffutils import load_forcefield
    from dvbfixer.residue_registry import DNA_RESNAMES, LIPID17_RESNAMES, RNA_RESNAMES

    for alias, names in (("amber+nucleic", DNA_RESNAMES | RNA_RESNAMES),
                         ("amber+lipid", LIPID17_RESNAMES)):
        ff = load_forcefield(*FF_ALIASES[alias])
        assert not names.difference(ff._templates)
        for name in sorted(names):
            assert resolve_ff("auto", _input(tmp_path / "input.pdb", name))[1] == alias, name
    assert resolve_ff("auto", _input(tmp_path / "ambiguous.pdb", "POP"))[1] == "amber"


@pytest.mark.slow
def test_minimize_lipid_coverage_and_restoration(tmp_path):
    import os
    import subprocess
    import sys

    from openmm.app import PDBFile

    import dvbfixer
    from tests.lipid_control import write_control

    # Keep the subprocess on the same checkout even with a relative PYTHONPATH.
    env = os.environ.copy()
    root = str(Path(dvbfixer.__file__).resolve().parents[1])
    env["PYTHONPATH"] = os.pathsep.join(filter(None, (root, env.get("PYTHONPATH"))))

    def run(*args):
        result = subprocess.run(
            [sys.executable, "-m", "dvbfixer.cli", *args], cwd=tmp_path, env=env,
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=180,
        )
        assert result.returncode == 0, result.stdout
        return result.stdout

    def lipid_positions(file):
        pdb = PDBFile(str(tmp_path / file))
        atoms = [a for a in pdb.topology.atoms() if a.residue.name == "POPC"]
        assert len(atoms) == 134 and {a.residue.chain.id for a in atoms} == {"d"}
        return {a.name: pdb.positions[a.index] for a in atoms}

    with (tmp_path / "input.pdb").open("w") as stream:
        write_control(stream)
    assert "FF: amber+lipid" in run("prepare", "input.pdb", "-o", "prepared.pdb")
    original = lipid_positions("prepared.pdb")
    for case, flags in (("auto", []), ("manual", ["--ff", "amber19"]), ("strip", ["--strip-heterogens"])):
        output = case + ".pdb"
        log = run("minimize", "prepared.pdb", "-o", output, "--no-solvent", "--max-iter", "2", *flags)
        positions = lipid_positions(output)
        assert positions.keys() == original.keys()
        if case == "auto":
            assert "FF: amber+lipid" in log
            assert "OpenMM system built for 36 residues and 716 particles" in log
            assert "WARNING: FF coverage:" not in log
        else:
            assert "excluded 1 residue from minimization (lipid: POPC)" in log
            assert "OpenMM system built for 35 residues and 582 particles" in log
            assert positions == original
            if case == "manual":
                assert "FF: amber19" in log and "strict template match: d/POPC1" in log
            else:
                assert "could not parameterize" not in log
