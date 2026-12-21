import numpy as np
import pytest
from scripts.probe_arg_coverage import NAMES, clear_indices, errors, random_hit, shortlists
from scripts.probe_grid_strict import inventory


def test_uniform_grid_index_control():
    assert random_hit(10, 1, 9) == pytest.approx(0.9)
    assert random_hit(10, 2, 9) == 1
    assert random_hit(0, 0, 0) == 0


def test_terminal_nitrogen_equivalence_only():
    ref = np.arange(18).reshape((6, 3))
    result = errors(np.array([ref, ref[[0, 1, 2, 3, 5, 4]], ref[[1, 0, 2, 3, 4, 5]]]), ref)
    assert result[:2].tolist() == [0, 0]
    assert result[2] == pytest.approx(3)


def test_marginal_gain_spreads_redundant_support():
    weights = np.array([[1, 0.99, 0], [0.99, 1, 0], [0, 0, 1]])
    assert shortlists(weights, 2) == ([0, 1], [0, 2])
    assert shortlists(np.ones((2, 2))) == ([0, 1], [0, 1])


def test_clear_indices_excludes_fixed_and_generated_images():
    cell = b"EXPDTA    X-RAY DIFFRACTION\nCRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P -1          2\n"
    cb = b"ATOM      1  CB  ARG A   4       4.000   0.000   0.000  1.00  0.00           C  \n"
    site = ("A", "4", "")
    base = inventory(cb)
    for n in NAMES:
        base[*site, n] = cb[:12] + f" {n:<3}".encode() + cb[16:77] + n[0].encode() + cb[78:]
    # Isolate image checks: self inversion, inverted CB, then a clear pose.
    points = np.array([[[x, 0.0, 0.0]] * 6 for x in (0.1, -4.0, 8.0)])
    assert list(clear_indices(cell + cb, points, base, site)) == [2]
