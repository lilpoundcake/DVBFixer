"""Synthetic controls only; no installed rotamer library required."""

import pytest
from scripts.probe_arg_followup import select


def row(index, chi4, support=1):
    return dict(index=index, chi=[60, -60, 180, chi4], support=support)


def test_periodic_fourth_axis_and_crystal_support():
    modes = [(1, [60, -60, 180, 179], [10] * 4)]
    assert select([row(500, -179), row(2, 160)], modes) == 500
    assert select([row(500, -179), row(2, 160, 3)], modes) == 2
    assert select([row(500, -179), row(2, -179)], modes) == 2


def test_mixture_uses_joint_mass():
    modes = [(p, [60, -60, 180, angle], [8] * 4) for p, angle in [(0.3, 60), (0.3, 62), (0.4, -60)]]
    assert select([row(34, 61), row(0, -60)], modes) == 34
    with pytest.raises(ValueError, match="invalid joint score"):
        select([row(0, 60)], [])
