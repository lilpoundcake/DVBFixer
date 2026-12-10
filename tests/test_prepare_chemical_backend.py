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


def test_chemical_zbs_naming_and_protonation_options():
    from dvbfixer.prepare.reconstruction import _arguments
    from dvbfixer.zbs import parse_args as zbs_args

    flags = ["input.pdb", "--backend", "chemical-reconstruction"]
    assert zbs_args(flags).atom_naming == "standard"
    assert zbs_args(["input.pdb"]).atom_naming == "gromacs"
    for ff in ("amber", "amber19"):
        opts = ["--no-propka", "--no-protassign", "--his-default", "HID", "--cys-ss-pka", "88.0"]
        argv = _arguments(parse_args([*flags, "--ff", ff, *opts]))
        for flag in opts[:2]:
            assert flag in argv
        assert argv[argv.index("--his-default") + 1] == "HID"
        assert argv[argv.index("--cys-ss-pka") + 1] == "88.0"
    with pytest.raises(SystemExit):
        parse_args([*flags, "--heavy-backend", "chemical-reconstruction"])
    with pytest.raises(SystemExit):
        zbs_args(["input.pdb", "--skip-prepare", "--heavy-backend", "chemical-reconstruction"])


def test_shared_heavy_keeps_water_occupancy_and_uses_no_pdbfixer_coordinates(tmp_path, monkeypatch):
    from openmm.app import ForceField, PDBFile

    from dvbfixer.ffutils import geometry
    from dvbfixer.ffutils.dat import DatRecord
    from dvbfixer.prepare.heavy_reconstruction import water_occupancies
    from dvbfixer.prepare.pipeline import main

    def forbidden(*args, **kwargs):
        pytest.fail("shared repair called the PDBFixer builder")

    monkeypatch.setattr(geometry, "rebuild_missing_atoms_with_retry", forbidden)
    monkeypatch.setenv("DVBFIXER_RECONSTRUCTION_ROOT", str(ROOT))
    monkeypatch.setenv("OPENMM_CPU_THREADS", "1")
    original = ROOT / "tests/fixtures/protein_context/ncac_followup/1PGB.pdb"
    source = tmp_path / "input.pdb"
    source.write_bytes(b"".join(l for l in original.read_bytes().splitlines(True) if not (
        l.startswith(b"ATOM") and l[17:26] == b"THR A  11" and l[12:16].strip() in {b"OG1", b"CG2"}
    )))
    output = tmp_path / "fixed.pdb"
    args = [str(source), "-o", str(output), "--heavy-backend", "chemical-reconstruction",
            "--atom-naming", "standard", "--keep-water", "--no-infer-conect", "--cap-termini"]
    main(args)
    assert water_occupancies(source) == water_occupancies(output) != {}
    heavy = [a for a in DatRecord.load(output.with_suffix(".dat")).added_atoms if a["element"] != "H"]
    assert {a["atom"] for a in heavy if a["resname"] == "THR"} == {"OG1", "CG2"}
    assert {a["resname"] for a in heavy} == {"THR", "ACE", "NME"}
    pdb = PDBFile(str(output))
    system = ForceField("amber19/protein.ff19SB.xml", "amber19/tip3p.xml").createSystem(pdb.topology)
    assert system.getNumParticles() == pdb.topology.getNumAtoms()
    before = output.read_bytes()
    with pytest.raises(SystemExit, match="distinct, new"):
        main(args)
    assert output.read_bytes() == before


def test_shared_rejects_wrong_pinned_ion_charge_before_normalization(tmp_path):
    from dvbfixer.prepare.pipeline import main

    source = tmp_path / "ion.pdb"
    source.write_text("HETATM    1 ZN    ZN A 262      -6.788  -1.621  15.381  1.00 14.98          ZN1+\nEND\n")
    output = tmp_path / "prepared.pdb"
    with pytest.raises(SystemExit, match="divalent ion"):
        main([str(source), "-o", str(output), "--heavy-backend", "chemical-reconstruction",
              "--ccd", "ZN", str(tmp_path / "unused.cif"), "0" * 64])
    assert not output.exists()
    assert not output.with_suffix(".dat").exists()


def test_shared_complete_phenyl_pose_and_published_names(tmp_path, monkeypatch):
    import math

    from openmm.app import PDBFile

    from dvbfixer.ffutils.dat import DatRecord
    from dvbfixer.minimize.pipeline import _resolve_pdb_name_aliases
    from dvbfixer.prepare.pipeline import main

    monkeypatch.setenv("DVBFIXER_RECONSTRUCTION_ROOT", str(ROOT))
    monkeypatch.setenv("OPENMM_CPU_THREADS", "1")
    original = ROOT / "tests/fixtures/protein_context/scoring_followup/1CRN.pdb"
    names = {"CG", "CD1", "CD2", "CE1", "CE2", "CZ"}

    def ring(line):
        return line.startswith("ATOM  ") and line[17:26] == "PHE A  13" and line[12:16].strip() in names

    def positions(lines):
        return {l[12:16].strip(): tuple(float(l[i:i+8]) for i in (30, 38, 46)) for l in lines if ring(l)}

    source = tmp_path / "input.pdb"
    lines = original.read_text().splitlines(True)
    source.write_text("".join(l for l in lines if not ring(l)))
    output = tmp_path / "fixed.pdb"
    main([str(source), "-o", str(output), "--heavy-backend", "chemical-reconstruction", "--keep-water"])
    heldout, result = positions(lines), positions(output.read_text().splitlines())
    assert ([l for l in output.read_text().splitlines(True) if l.startswith("SSBOND")]
            == [l for l in lines if l.startswith("SSBOND")] != [])
    flip = {"CD1": "CD2", "CD2": "CD1", "CE1": "CE2", "CE2": "CE1"}
    assert min(math.sqrt(sum(math.dist(result[n], heldout[mapping.get(n, n)])**2
                             for n in names) / len(names)) for mapping in ({}, flip)) < 0.4
    record = DatRecord.load(output.with_suffix(".dat"))
    assert record.published_atom_names
    keys = record.added_keys()
    parsed = _resolve_pdb_name_aliases(output, PDBFile(str(output)), keys)
    assert len(parsed) == len(keys)
    assert {("A", "13", "", n) for n in names} <= parsed


def test_shared_substitution_at_insertion_code_carries_upstream_ownership(tmp_path, monkeypatch):
    from dvbfixer.ffutils.dat import DatRecord
    from dvbfixer.prepare.pipeline import main

    monkeypatch.setenv("DVBFIXER_RECONSTRUCTION_ROOT", str(ROOT))
    monkeypatch.setenv("OPENMM_CPU_THREADS", "1")
    original = ROOT / "tests/fixtures/protein_context/ncac_followup/1PGB.pdb"
    source = tmp_path / "input.pdb"
    source.write_text("".join(l[:22] + "  10A" + l[27:] if l.startswith("ATOM  ") and
                              l[21:27] == "A  11 " else l for l in original.read_text().splitlines(True)))
    upstream = dict(chain="A", resid="10", icode="", atom="CA", element="C", resname="LYS")
    DatRecord(added_atoms=[upstream]).save(source.with_suffix(".dat"))
    output = tmp_path / "fixed.pdb"
    main([str(source), "-o", str(output), "--heavy-backend", "chemical-reconstruction",
          "--mutate", "A:10A:SER", "--atom-naming", "standard", "--keep-water"])
    keys = DatRecord.load(output.with_suffix(".dat")).added_keys()
    assert {("A", "10", "", "CA"), ("A", "10", "A", "OG")} <= keys
    names = {l[17:27] for l in output.read_text().splitlines() if l.startswith("ATOM  ")}
    assert {"LYS A  10 ", "SER A  10A"} <= names


def test_shared_repair_does_not_fill_a_seqres_gap(tmp_path, monkeypatch):
    from dvbfixer.ffutils.dat import DatRecord
    from dvbfixer.prepare.pipeline import main

    monkeypatch.setenv("DVBFIXER_RECONSTRUCTION_ROOT", str(ROOT))
    monkeypatch.setenv("OPENMM_CPU_THREADS", "1")
    original = ROOT / "tests/fixtures/protein_context/ncac_followup/1PGB.pdb"
    source = tmp_path / "input.pdb"
    lines = original.read_text().splitlines(True)
    assert any(l.startswith("SEQRES") and "MET THR" in l for l in lines)
    source.write_text("".join(l for l in lines if not (l.startswith("ATOM  ") and
                              (l[21:27] == "A   1 " or
                               (l[21:27] == "A  11 " and l[12:16].strip() == "OG1")))))
    output = tmp_path / "fixed.pdb"
    main([str(source), "-o", str(output), "--heavy-backend", "chemical-reconstruction",
          "--atom-naming", "standard", "--keep-water"])
    assert not any(l.startswith("ATOM  ") and l[21:27] == "A   1 "
                   for l in output.read_text().splitlines())
    heavy = [r for r in DatRecord.load(output.with_suffix(".dat")).added_atoms if r["element"] != "H"]
    assert [(r["resid"], r["atom"]) for r in heavy] == [("11", "OG1")]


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
