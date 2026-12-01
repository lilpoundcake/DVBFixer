import math

import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from scripts import chemical_reconstruction_placement_synthetic as controls


@pytest.mark.parametrize("w", [[0., 0., 0.], [1e-10, -1e-11, 0.], [1., -2., 3.]])
def test_synthetic_proper_exponential(w):
    rotation = controls.exp_rotation(w)
    np.testing.assert_allclose(rotation, Rotation.from_rotvec(w).as_matrix(), atol=1e-14)
    np.testing.assert_allclose(rotation.T @ rotation, np.eye(3), atol=1e-14)
    assert abs(np.linalg.det(rotation)-1) < 1e-14


def test_full_opaque_context_and_unchanged_generated_seed():
    body = tuple((math.cos(i*math.pi/3), math.sin(i*math.pi/3)) for i in range(6))
    clear = controls.Placement(body, -1, 2, "clear")
    blocked = controls.Placement(body, -1, 2, "blocked")
    assert not clear.fixed.flags.writeable and not blocked.fixed.flags.writeable
    np.testing.assert_array_equal(clear.start, blocked.start)
    np.testing.assert_array_equal(clear.fixed[:3], blocked.fixed[:3])
    np.testing.assert_allclose(blocked.fixed[10-7], np.mean(blocked.fixed[:2], axis=0), atol=1e-15)
    assert all((n, 10) in controls.PAIRS for n in range(7))
    # Even granting both bonds their upper tolerance leaves no feasible gap.
    half_length = np.linalg.norm(blocked.fixed[1]-blocked.fixed[0])/2
    assert math.sqrt(1.5**2-half_length**2) < .7
    assert clear.dirichlet_error <= 1e-10
    blocked.calls["objective"] = 100000
    with pytest.raises(ArithmeticError, match="callback-budget"):
        blocked.evaluate(None, "inequality")


def test_synthetic_parent_pin_checked_before_reservation(tmp_path):
    (tmp_path/"manifest.json").write_text("{}")
    with pytest.raises(ValueError, match="wrong parent manifest"):
        controls.run(tmp_path/"out", tmp_path)
    assert not (tmp_path/"out").exists()
