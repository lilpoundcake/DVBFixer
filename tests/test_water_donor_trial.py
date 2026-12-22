import numpy as np
from scipy.spatial.transform import Rotation
from scripts import water_donor_trial as trial

P = np.array([[0, 0, 0], [0.957, 0, 0], [-0.24, 0.927, 0]])
O = np.array([[2.66, 0, 0]])


def rotated(degrees):
    return Rotation.from_euler("z", degrees, degrees=True).apply(P).round(3)


def test_only_nonshortening_original_strong_pair():
    q = rotated(12)
    assert trial.allowed(P, P, O, [1.82], [0])
    assert trial.allowed(P, q, O, [1.82], [0])
    assert not trial.allowed(q, P, O, [1.82], [0])
    assert not trial.allowed(P, q, O, [1.82], [])
    assert not trial.allowed(P, q[[0, 2, 1]], O, [1.82], [0])
    assert not trial.allowed(P, rotated(25), O, [1.82], [0])
    assert not trial.allowed(P, rotated(60), O, [1.82], [0])


def test_other_image_and_unrelated_pair_remain_strict():
    q = rotated(12)
    # Second image becomes strong, but cannot inherit the first exemption.
    points = np.vstack([O, [2.41, 1.12, 0]])
    assert trial.donors(P, points, [0, 1]) == {(0, 0)}
    assert trial.donors(q, points, [0, 1]) == {(0, 0), (0, 1)}
    assert not trial.allowed(P, q, points, [1.82, 1.82], [0, 1])
    points[1] = q[2] + [0, 0, 1.919]
    assert not trial.allowed(P, q, points, [1.82, 1.82], [0])
    points[1, 2] = 1.921
    assert trial.allowed(P, q, points, [1.82, 1.82], [0])


def test_grid_matches_previous_search_without_exception():
    assert trial.grid(P).shape == (9216, 2, 3)
    expected = trial.w.choose(P, O, [1.82])
    assert expected is not None
    np.testing.assert_array_equal(trial.choose(P, O, [1.82], []), expected)
    q = trial.choose(P, O, [1.82], [0])
    assert trial.allowed(P, q, O, [1.82], [0])
    assert np.linalg.norm(q[1] - O[0]) < 1.82
    assert trial.choose(P, np.vstack([O, P[0]]), [1.82, 1.82], [0]) is None
