"""ZBS must only select and clean up model outputs from the current run."""

from pathlib import Path

import pytest

from dvbfixer import zbs
from dvbfixer.model.pipeline import ModelOutput


def _run(source):
    final = source.parent / "result.pdb"
    assert zbs.main([
        str(source), "-o", str(final), "--num-output", "2", "--no-solvent",
        "--skip-renumber", "--skip-prepare", "--skip-minimize",
        "--no-infer-conect", "--no-align-to-input", "--no-postflight",
    ]) is None
    return final.read_bytes()


@pytest.mark.parametrize("skip", ["--skip-prepare", "--skip-minimize"])
def test_stale_sidecar_is_never_passed_to_auto_discovery(tmp_path, skip):
    source = tmp_path / "sample.pdb"
    source.write_text(
        "ATOM      1  CA  GLY A   1       1.000   2.000   3.000  1.00 20.00           C\nEND\n"
    )
    stale = tmp_path / "sample_model.dat"
    stale.write_bytes(b"previous run")
    with pytest.raises(SystemExit, match="previous sidecar"):
        zbs.main([
            str(source), "-o", str(tmp_path / "result.pdb"), "--no-solvent", skip,
            "--skip-renumber", "--no-infer-conect", "--no-align-to-input", "--no-postflight",
        ])
    assert stale.read_bytes() == b"previous run"


@pytest.mark.parametrize("with_seqres", [True, False])
def test_single_model_ignores_stale_ranked_output(tmp_path, with_seqres):
    source = tmp_path / "sample.pdb"
    source.write_text(
        ("SEQRES   1 A    1  GLY\n" if with_seqres else "")
        + "ATOM      1  CA  GLY A   1       1.000   2.000   3.000  1.00 20.00           C\nEND\n"
    )
    stale = [tmp_path / "sample_model_1.pdb", tmp_path / "sample_model_1.dat"]
    # The no-SEQRES copy does not produce a sidecar.
    if not with_seqres:
        stale.append(tmp_path / "sample_model.dat")
    for path in stale:
        path.write_bytes(b"previous run")

    assert _run(source) == source.read_bytes()
    assert all(path.read_bytes() == b"previous run" for path in stale)
    assert not (tmp_path / "sample_model.pdb").exists()
    if with_seqres:
        assert not (tmp_path / "sample_model.dat").exists()


@pytest.mark.parametrize("legacy", [False, True])
def test_ranked_model_preserves_unused_unsuffixed_files(tmp_path, monkeypatch, legacy):
    source = tmp_path / "sample.pdb"
    source.write_bytes(b"input")
    base = tmp_path / "sample_model.pdb"
    base.write_bytes(b"old structure")
    base.with_suffix(".dat").write_bytes(b"old sidecar")

    def model(argv):
        assert Path(argv[argv.index("-o") + 1]) == base
        winner = base.with_stem("sample_model_1")
        winner.write_bytes(b"winner")
        winner.with_suffix(".dat").write_bytes(b"current sidecar")
        base.with_stem("sample_model_2").write_bytes(b"runner-up")
        if not legacy:
            return ModelOutput(winner, winner.with_suffix(".dat"))

    monkeypatch.setattr("dvbfixer.model.main", model)
    assert _run(source) == b"winner"
    assert base.read_bytes() == b"old structure"
    assert base.with_suffix(".dat").read_bytes() == b"old sidecar"
    assert not (tmp_path / "sample_model_1.pdb").exists()
    assert not (tmp_path / "sample_model_1.dat").exists()
    assert (tmp_path / "sample_model_2.pdb").read_bytes() == b"runner-up"
