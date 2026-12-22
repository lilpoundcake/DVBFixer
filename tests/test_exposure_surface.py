import numpy as np
import pytest
from scripts.exposure_surface import SIDE, area, directions


def test_surface_samples_and_fully_exposed_spheres():
    sphere = directions(512)
    np.testing.assert_allclose(np.linalg.norm(sphere, axis=1), 1)
    side = np.zeros((len(SIDE), 3))
    side[:, 0] = 10 * np.arange(len(side))
    empty = area(side, np.empty((0, 3)), np.empty(0), sphere)
    assert empty == pytest.approx((4 * np.pi * SIDE**2).sum())
    covered = area(side, np.array([[0.1, 0, 0]]), np.array([4.0]), sphere)
    assert empty - covered == pytest.approx(4 * np.pi * SIDE[0] ** 2)


def test_surface_translation_invariance():
    sphere = directions(1024)
    points = np.arange(21, dtype=float).reshape(7, 3) * 0.4
    env = np.array([[2, 1, 0], [3, 5, 6]])
    radii = np.array([3.1, 2.92])
    assert area(points, env, radii, sphere) == pytest.approx(
        area(points + 21, env + 21, radii, sphere)
    )
