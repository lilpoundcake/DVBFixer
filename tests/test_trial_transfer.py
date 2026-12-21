import pytest
from scripts.chemical_reconstruction_geometry_comparison import authority
from scripts.trial_arg_constraint import extended
from scripts.trial_hg_contacts import overlap
from scripts.trial_summary import summarize
from scripts.trial_transfer import control, validate_frame


def test_trial_plane_includes_cd_and_both_nitrogens():
    arg = authority("ARG", "ARG", "A", "5", "")
    gln = authority("GLN", "GLN", "A", "5", "")
    original = type(arg).constraints
    kwargs = dict(minimum_volume=0.05, planar_tolerance_angstrom=0.05)
    result = extended(original)(arg, **kwargs)
    assert result[:-1] == original(arg, **kwargs)
    assert [a.name for a in result[-1].atoms] == ["CZ", "NE", "NH1", "NH2", "CD"]
    assert result[-1].upper == 0.05
    assert extended(original)(gln, **kwargs) == original(gln, **kwargs)


def test_refuse_shifted_or_missing_scale():
    cell = b"CRYST1   10.000   10.000   10.000  90.00  90.00  90.00 P 1\n"
    scale = b"SCALE1 .1 0 0 0\nSCALE2 0 .1 0 0\nSCALE3 0 0 .1 0\n"
    validate_frame(cell + scale)
    for bad in (cell, cell + scale[:-2] + b"1\n"):
        with pytest.raises(ValueError, match="frame"):
            validate_frame(bad)


def test_nonzero_control_with_partial_file_is_unpublished(tmp_path):
    folder = tmp_path / "legacy"
    folder.mkdir()
    (folder / "prepared.pdb").write_bytes(b"partial")
    (folder / "execution.json").write_text('{"rc":1}')
    case = dict(label="a", source_sha="b", input=str(tmp_path / "masked.pdb"))
    assert control(tmp_path, case, "legacy")["failed"] == "unpublished"


def test_internal_overlap_is_invariant_to_terminal_swap():
    pose = dict(
        CA=[-1, 1, 0],
        CB=[0, 0, 0],
        CG=[1, 1, 0],
        CD=[2, 1, 1],
        NE=[3, 2, 1],
        CZ=[4, 2, 1],
        NH1=[5, 3, 1],
        NH2=[5, 1, 1],
    )
    assert overlap(pose) == pytest.approx(overlap(dict(pose, NH1=pose["NH2"], NH2=pose["NH1"])))


def test_denominator_includes_failures():
    row = dict(method="legacy", source_sha="abc", failed="unpublished")
    with pytest.raises(ValueError, match="duplicate"):
        summarize([row, row])
    with pytest.raises(ValueError, match="incomplete"):
        summarize([row, dict(row, method="shared-heavy", source_sha="xyz")])
