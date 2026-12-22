import numpy as np
import pytest
from scripts import next_arg_oracle as oracle
from scripts.next_arg_gate import decide
from scripts.next_arg_images import mates


@pytest.mark.parametrize(
    "initial, trial, contacts, action",
    [
        (True, True, set(), "keep"),
        (True, False, {"clash"}, "keep"),
        (False, False, set(), "unresolved"),
        (False, True, {"clash"}, "unresolved"),
        (False, True, set(), "replace"),
    ],
)
def test_replacement_is_conservative(initial, trial, contacts, action):
    assert decide(initial, trial, contacts) == action


def test_crystal_mate_preserves_water_type_and_excludes_identity():
    source = (
        b"EXPDTA    X-RAY DIFFRACTION\n"
        b"CRYST1   20.000   20.000   20.000  90.00  90.00  90.00 P 1\n"
        b"SCALE1 .05 0 0 0\nSCALE2 0 .05 0 0\nSCALE3 0 0 .05 0\n"
        b"HETATM    1  O   HOH A   4      19.000   0.000   0.000  1.00 10.00           O\n"
        b"ATOM      2  CA  ALA B   1       1.000   0.000   0.000  1.00 10.00           C\n"
    )
    points = np.zeros((1, 6, 3))
    ((p, kind, _),) = mates(source, points).values()
    assert kind == 6
    np.testing.assert_allclose(p, [-1, 0, 0])
    with pytest.raises(ValueError, match="X-ray"):
        mates(source.replace(b"X-RAY DIFFRACTION", b"SOLUTION NMR"), points)


def test_oracle_uses_only_corrected_candidates_and_numeric_ties(monkeypatch):
    site = ("a", "1", "B")
    ref = {n: [i, 0, 0] for i, n in enumerate(oracle.NAMES)}
    moved = dict(ref, CG=[9, 0, 0])
    monkeypatch.setattr(oracle, "checked", lambda *args: b"parent")
    monkeypatch.setattr(oracle, "inventory", lambda data: {(*site, n): p for n, p in ref.items()})
    monkeypatch.setattr(oracle, "xyz", lambda p: p)
    entry = dict(
        case=dict(parent="parent", parent_sha="sha", targets=[dict(site=site)]),
        poses={"1": ref, "10": moved, "p2": moved},
        corrected={"10": "10", "2": "p2"},
    )
    assert oracle.nearest(entry) == "p2"
