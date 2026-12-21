import numpy as np
import pytest
from scripts.pilot_joint_h import check_edits, orientations, pairs, rewrite

O = b"HETATM 3181  O   HOH A 336      15.900  45.403 -65.850  1.00  0.00           O  \n"
H = b"HETATM 3182  H1  HOH A 336      14.958  45.379 -66.016  1.00  0.00           H  \n"
oxygen, first, second = [("A", "336", "", name) for name in ("O", "H1", "H2")]


def test_only_owned_h_coordinate_columns():
    raw = O + H + b"END\n"
    for atom, owned in [(oxygen, {oxygen}), (first, {("A", "336", "B", "H1")})]:
        with pytest.raises(ValueError):
            rewrite(raw, {atom: [0, 0, 0]}, owned)
    assert rewrite(raw, {first: [1, 2, 3]}, {first}) == (
        O + H[:30] + b"   1.000   2.000   3.000" + H[54:] + b"END\n"
    )
    with pytest.raises(ValueError):
        check_edits(raw, raw.replace(b"15.900", b"16.900"), {first}, [])
    with pytest.raises(ValueError):
        check_edits(raw, raw + b"END\n", {first}, [])


def test_water_requires_complete_ownership_and_rigid_motion():
    args = (
        {oxygen: (0, 0, 0), first: (1, 0, 0), second: (0, 1, 0)},
        {oxygen: "O", first: "H", second: "H"},
        {oxygen: {first, second}},
        {oxygen: O},
    )
    with pytest.raises(ValueError, match="sibling"):
        orientations(oxygen, {first}, *args)
    hs, points = orientations(oxygen, {first, second}, *args)
    assert hs == [first, second]
    np.testing.assert_allclose(
        np.linalg.norm(points[:, 0] - points[:, 1], axis=1), np.sqrt(2), atol=0.002
    )


def test_joint_pair_counted_once_beyond_three_bonds():
    pos = {k: (k * 0.3, 0, 0) for k in range(5)}
    graph = {k: {k - 1, k + 1} & pos.keys() for k in pos}
    contacts = pairs([4, 0], pos, dict.fromkeys(pos, "H"), graph, 4)
    assert [(a, b) for a, b, _ in contacts] == [(0, 4)]
