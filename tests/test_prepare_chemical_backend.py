import json
import os
import subprocess
from pathlib import Path

import pytest

from dvbfixer.prepare.cli import parse_args
from dvbfixer.structure_input import normalized_command_inputs

ROOT = Path(__file__).resolve().parents[1]


def test_backend_defaults_and_ccd_routing():
    assert parse_args(["protein.pdb"]).atom_naming == "gromacs"
    args = ["input.pdb", "--backend", "chemical-reconstruction", "--ccd", "ACT", "ACT.cif", "pin"]
    assert parse_args(args).atom_naming == "standard"
    with normalized_command_inputs("prepare", args) as normalized:
        assert normalized == args
    with pytest.raises(SystemExit):
        parse_args(["input.pdb", "--single-gaps"])


def test_glycam_requires_pins_and_preserves_existing_template_map(tmp_path):
    from dvbfixer.prepare.reconstruction import run

    source = tmp_path / "input.pdb"
    source.touch()
    pdb = tmp_path / "output.pdb"
    dat = pdb.with_suffix(".dat")
    flags = [str(source), "--backend", "chemical-reconstruction", "--ff", "amber+glycam"]
    with pytest.raises(SystemExit, match="pinned sugar CCDs"):
        run(parse_args(flags), source, pdb, dat)
    manifest = pdb.with_suffix(".templates.json")
    manifest.write_text("existing")
    with pytest.raises(SystemExit, match="distinct, new"):
        run(parse_args([*flags, "--ccd", "NAG", str(source), "pin"]), source, pdb, dat)
    assert manifest.read_text() == "existing"
    assert not pdb.exists() and not dat.exists()


def test_jst_requires_explicit_fixed_state_and_new_auxiliary_paths(tmp_path):
    from dvbfixer.prepare.reconstruction import run

    source = tmp_path / "input.pdb"
    source.touch()
    output = tmp_path / "out.pdb"
    flags = [str(source), "--backend", "chemical-reconstruction", "--ff", "1jst-deposited-atp"]
    with pytest.raises(SystemExit, match="fixed LEaP template states"):
        run(parse_args(flags), source, output, output.with_suffix(".dat"))
    flags.extend(["--no-propka", "--no-protassign", "--keep-water"])
    for name in ("MN", "ATP", "TPO"):
        flags.extend(["--ccd", name, str(source), "pin"])
    output.with_suffix(".prmtop").write_text("existing")
    with pytest.raises(SystemExit, match="distinct, new"):
        run(parse_args(flags), source, output, output.with_suffix(".dat"))
    assert output.with_suffix(".prmtop").read_text() == "existing"
    assert not output.exists()


@pytest.mark.slow
def test_public_reconstruction_pair_and_refusal(tmp_path):
    from openmm.app import ForceField, PDBFile

    from dvbfixer.ffutils.dat import DatRecord

    source = tmp_path / "input.pdb"
    structure = ROOT / "tests/fixtures/protein_context/ncac_followup/1PGB.pdb"
    source.write_bytes(b"".join(
        line for line in structure.read_bytes().splitlines(True)
        if not (line.startswith(b"ATOM  ") and line[17:26] == b"GLU A  15"
                and line[12:16].strip() in {b"C", b"O"})
    ))
    original = source.read_bytes()
    cmd = ["dvbfixer", "prepare", str(source), "--backend", "chemical-reconstruction"]
    env = dict(os.environ, DVBFIXER_RECONSTRUCTION_ROOT=str(ROOT), OPENMM_CPU_THREADS="1")
    # A CCD must name an actual retained component; failed admission publishes neither output.
    cif = ROOT / "tests/fixtures/chemical_reconstruction/ccd/ACT.cif"
    pin = "84496b5575ab0672cfc921426995c80ae04968435ad9581c3b47d07ea1e0839d"
    failure = subprocess.run([*cmd, "--ccd", "ACT", str(cif), pin], env=env, capture_output=True)
    assert failure.returncode and b"unused" in failure.stderr
    out = source.with_stem("input_prepared")
    assert not out.exists() and not out.with_suffix(".dat").exists()
    subprocess.run(cmd, check=True, env=env)
    assert source.read_bytes() == original
    assert {("A", "15", "", a) for a in ("C", "O")} <= DatRecord.load(out.with_suffix(".dat")).added_keys()
    pdb = PDBFile(str(out))
    system = ForceField("amber19/protein.ff19SB.xml", "amber19/tip3p.xml").createSystem(pdb.topology)
    assert system.getNumParticles() == pdb.topology.getNumAtoms()
    reports = tmp_path.glob("*.reconstruction-*/run/decision.json")
    assert sorted(json.loads(p.read_bytes())["status"] for p in reports) == ["accepted", "refused"]
