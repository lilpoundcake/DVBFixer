import numpy as np
import pytest
from scripts.pilot_arg_plane import offset, planarize


def test_plane_rotation_only_changes_terminal_pair():
    pose = dict(
        NE=[0, 0, 0], CZ=[1, 0, 0], CD=[-1, 1, 0], CG=[-2, 1, 1], NH1=[2, 0, 1], NH2=[2, 0, -1]
    )
    assert offset(pose) == pytest.approx(1)
    revised = planarize(pose)
    assert offset(revised) < 1e-6
    for n in ("CD", "CG", "NE", "CZ"):
        assert revised[n] == pose[n]
    for n in ("NH1", "NH2"):
        assert np.linalg.norm(np.subtract(revised[n], pose["CZ"])) == pytest.approx(2**0.5)
    assert planarize(revised) == revised
    with pytest.raises(ValueError):
        planarize(dict(pose, NE=pose["CZ"]))
