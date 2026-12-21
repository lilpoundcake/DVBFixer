import numpy as np
from scripts.probe_crystal_colony import choose, crystal_images, support

CELL = b"EXPDTA    X-RAY DIFFRACTION\nCRYST1   10.000   10.000   10.000  90.00  90.00  90.00 P 1           1\n"
ATOM = b"ATOM      1  CB  LYS A   4       0.000   0.000   0.000  1.00  0.00           C  \n"


def test_translation_bounds_exclude_identity():
    images = list(crystal_images(CELL + ATOM, np.zeros(3), 10.1))
    assert len(images) == 6
    for positions, radii in images:
        np.testing.assert_allclose(np.linalg.norm(positions, axis=1), [10])
        assert radii.tolist() == [1.7]


def test_crystal_mate_uses_screw_translation():
    source = CELL.replace(b"P 1 ", b"P 21 21 21 ") + ATOM
    images = list(crystal_images(source, np.array([5, 0, 5]), 0.1))
    assert len(images) == 1
    np.testing.assert_allclose(images[0][0], [[5, 0, 5]], atol=1e-10)


def test_symmetric_arg_support():
    points = np.array([[[1, 0, 0], [0, 0, 0]], [[0, 0, 0], [1, 0, 0]]])
    assert support(points, ["NH1", "NH2"], "ARG")[0, 1] == 1
    assert support(points, ["NE2", "OE1"], "GLN")[0, 1] < 1


def test_crystal_veto_excludes_clashing_neighbors():
    target = dict(site=["A", "4", ""], names=["NZ"], res="LYS")
    poses = [{"NZ": [x, 0, 0]} for x in (9, 9.1, 4)]
    assert choose(CELL + ATOM, target, poses) == (0, 2, 1)
    assert choose(CELL + ATOM, target, poses[:2]) == (0, None, 0)
    nmr = CELL.replace(b"X-RAY DIFFRACTION", b"SOLUTION NMR")
    assert choose(nmr + ATOM, target, poses) == (0, None, None)
    assert choose(CELL.replace(b"10.000", b" 1.000") + ATOM, target, poses) == (0, None, None)
