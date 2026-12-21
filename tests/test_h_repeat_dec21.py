import pytest
from scripts.probe_h_repeat_dec21 import differences, h_failures, heavy_check, sibling_lower_bound


def test_sibling_permutation_keeps_parent_identity():
    points = [(0, 0, 0), (1, 0, 0)]
    assert sibling_lower_bound({"N": points}, {"N": points[::-1]}) == (2, 0)
    with pytest.raises(ValueError, match="parents"):
        sibling_lower_bound({"N": points}, {"O": points})
    with pytest.raises(ValueError, match="count"):
        sibling_lower_bound({"N": points}, {"N": points[:1]})


def test_global_failures():
    coords = {"C": (0, 0, 0), "H1": (1, 0, 0), "H2": (-1, 0, 0)}
    elements = {"C": "C", "H1": "H", "H2": "H"}
    graph = {"H1": {"C"}, "H2": {"C"}}
    assert list(h_failures(coords, elements, graph))[0]["degrees"] == 180
    coords["H2"] = (0, 1.51, 0)
    assert list(h_failures(coords, elements, graph))[0]["reason"] == "bond"
    coords["H2"] = (0, 1, 0)
    assert not list(h_failures(coords, elements, graph))


def test_h_by_exact_name_no_permutation():
    a = {("A", "1", "", "H1"): (0, 0, 0), ("A", "1", "", "H2"): (1, 0, 0)}
    assert differences(a, a)["changed"] == 0
    swapped = dict(zip(a, reversed(list(a.values())), strict=True))
    assert differences(a, swapped)["rms"] == 1
    with pytest.raises(ValueError):
        differences(a, {("a", "1", "", "H1"): (0, 0, 0)})


def test_variant_and_heavy_checks():
    k = ("A", "6", "B", "N")
    line = b"ATOM      1  N   CYS A   6B      1.000   2.000   3.000  1.00  0.00           N  \n"
    renamed = line.replace(b"CYS", b"CYX")
    overrides = {"A:6:B": "CYX"}
    assert heavy_check({k: line}, {k: renamed}, overrides) == (True, False, True)
    assert not heavy_check({k: line}, {k: renamed}, {"A:6:": "CYX"})[2]
    for changed in (line.replace(b"1.000", b"1.001"), line.replace(b"N  \n", b"O  \n")):
        assert not heavy_check({k: line}, {k: changed}, {})[0]
    assert not heavy_check({k: line}, {}, {})[0]
