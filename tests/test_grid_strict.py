import math

import pytest
from scripts.probe_crystal_colony import staged_bytes
from scripts.probe_grid_glh import correct
from scripts.probe_grid_strict import check_pose, hydrogen_bonds, image_gap, ownership, verify_stage

from dvbfixer.ffutils.dat import DatRecord

CELL = b"EXPDTA    X-RAY DIFFRACTION\nCRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P -1          2\n"
SITE = ("A", "35", "B")
ATOM = b"ATOM      1  CD  GLU A  35B      0.100   0.000   0.000  1.00  0.00           C  \n"


def test_generated_atom_near_own_symmetry_copy():
    assert image_gap(CELL, ATOM, {(*SITE, "CD")}) == pytest.approx(-2.3)
    assert image_gap(CELL.replace(b"P -1", b"P 1 "), ATOM, {(*SITE, "CD")}) > 0


def test_staged_observations_and_order():
    case = {"targets": [{"site": SITE}]}
    pose = {"OE1": (1.0, 0.0, 0.0), "OE2": (0.0, 1.0, 0.0)}
    staged = staged_bytes(case, ATOM, dict(reversed(pose.items())))
    verify_stage(case, ATOM, pose, staged)
    with pytest.raises(ValueError, match="staged pose mismatch"):
        verify_stage(case, ATOM, pose, staged.replace(b"0.100", b"9.999"))


def test_pose_and_ownership_are_exact():
    assert check_pose(ATOM, SITE, {"CD": (0.1, 0, 0)})
    assert not check_pose(ATOM, SITE, {"CD": (0.101, 0, 0)})
    assert not check_pose(ATOM, ("A", "35", ""), {"CD": (0.1, 0, 0)})
    atom = dict(chain="A", resid="35", icode="B", resname="GLU", atom="CD", element="C")
    assert ownership(ATOM, DatRecord(added_atoms=[atom]))
    for bad in (dict(atom, element="Fe"), dict(atom, resname="XXX"), dict(atom, icode="")):
        assert not ownership(ATOM, DatRecord(added_atoms=[bad]))
        assert not ownership(ATOM, DatRecord(added_atoms=[atom, bad]))
    assert not ownership(ATOM, DatRecord(added_atoms=[atom, atom]))
    with pytest.raises(ValueError):
        ownership(ATOM + ATOM, DatRecord())


def test_hydrogen_displacement_and_duplicate_bonds_rejected():
    elements = {"H": "H", "N": "N", "O": "O"}
    coords = {"H": (1, 0, 0), "N": (0, 0, 0), "O": (0, 0, 1)}
    assert hydrogen_bonds(coords, elements, {"H": {"N"}})
    assert not hydrogen_bonds(coords, elements, {"H": {"N", "O"}})
    assert not hydrogen_bonds(dict(coords, H=(100, 100, 100)), elements, {"H": {"N"}})
    graph = {"H": {"N"}, "H2": {"N"}}
    for point, expected in [((1, 0, 0), False), ((-1, 0, 0), False), ((0, 1, 0), True)]:
        assert hydrogen_bonds(dict(coords, H2=point), dict(elements, H2="H"), graph) is expected


def test_glh_only_extends_generated_acid_oxygen():
    points = {"CD": (0, 0, 0), "OE1": (-1.22, 0, 0), "OE2": (0, 1.22, 0)}
    result = correct(points, SITE, {(*SITE, "OE2")})
    assert math.dist(result["CD"], result["OE2"]) == pytest.approx(1.343)
    assert result["OE1"] == points["OE1"]
    with pytest.raises(ValueError, match="not generated"):
        correct(points, SITE, {("A", "35", "", "OE2")})
    with pytest.raises(ValueError, match="short-bond"):
        correct(result, SITE, {(*SITE, "OE2")})
