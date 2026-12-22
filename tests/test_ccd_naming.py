import pytest
from scripts.ccd_naming import cis_view, flip, score


def test_cis_view_changes_only_exact_scoring():
    pose = dict(
        CG=(-1, 1, 0), CD=(0, 1, 0), NE=(0, 0, 0), CZ=(1, 0, 0), NH1=(2, -1, 0.1), NH2=(2, 1, 0.1)
    )
    view, exchanged = cis_view(pose)
    assert exchanged and view == flip(pose)
    assert cis_view(view) == (view, False)
    assert score(pose, view)[0] > 0
    assert score(pose, view)[1] == score(view, view)[1] == 0
    with pytest.raises(ValueError):
        cis_view(pose | {"NH1": (2, 1, -0.1)})
