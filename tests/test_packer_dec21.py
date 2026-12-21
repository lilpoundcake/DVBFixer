import pytest
from scripts.probe_packer_dec21 import choose, rms


def test_hint_rejects_bad_geometry_and_breaks_ties_by_grid_order():
    p = {"NZ": (0, 0, 0)}
    q = {"NZ": (1, 0, 0)}
    assert choose([(p, False), (q, True), (q, True)], p, "LYS") == (1, 1, q)
    with pytest.raises(ValueError):
        choose([(p, False)], p, "LYS")


def test_hint_symmetric_carboxylate_and_complete_mask():
    a, b = (0, 0, 0), (2, 0, 0)
    assert rms({"OE1": a, "OE2": b}, {"OE1": b, "OE2": a}, "GLU") == 0
    assert rms({"OE1": a, "NE2": b}, {"OE1": b, "NE2": a}, "GLN") == 2
    with pytest.raises(ValueError):
        rms({"NZ": a}, {}, "LYS")
