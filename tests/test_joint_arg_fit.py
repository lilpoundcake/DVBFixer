import numpy as np
import pytest
from scripts import joint_arg_fit as joint


def test_joint_zero_and_bounded_group_rotations():
    p = {
        "CA": [0, 0, 0],
        "CB": [1, 0, 0],
        "CG": [1, 1, 0],
        "CD": [1, 1, 1],
        "NE": [2, 1, 1],
        "CZ": [2, 2, 1],
        "NH1": [3, 3, 1],
        "NH2": [1, 3, 1],
    }
    frame = joint.local.rotate(p, [5, -2, 3, -6])
    zero = joint.points(frame, np.zeros(16))
    expected = frame | joint.local.place(frame, "ARG")
    np.testing.assert_allclose(zero, [expected[n] for n in joint.local.MOVING])
    moved = joint.points(frame, np.r_[np.zeros(4), np.rad2deg(joint.hf.LIMIT)])
    np.testing.assert_array_equal(moved[:6], zero[:6])
    shifts = np.linalg.norm(moved[6:] - zero[6:], axis=1)
    assert len(shifts) == 11 and 0 < min(shifts) <= max(shifts) < 0.11
    for center, names in joint.local.PARENTS.items():
        ids = [joint.local.MOVING.index(h) for h in names]
        for i in ids:
            assert np.linalg.norm(moved[i] - frame[center]) == pytest.approx(
                np.linalg.norm(zero[i] - frame[center])
            )


def test_joint_internal_and_fixed_external_pairs():
    site = ("a", "82", "A")
    keys = [(*site, n) for n in joint.local.MOVING + ["CA", "CB"]]
    ext = ("A", "82", "A")
    keys.extend([(*ext, "H"), (*ext, "N"), (*ext, "O")])
    coords = dict.fromkeys(keys, (0, 0, 0))
    elements = {k: k[-1][0] for k in keys}
    graph = {k: set() for k in keys}

    def bond(a, b):
        graph[a].add(b)
        graph[b].add(a)

    for a, b in zip(
        ("CA", "CB", "CG", "CD", "NE", "CZ", "CZ"),
        ("CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"),
        strict=True,
    ):
        bond((*site, a), (*site, b))
    for center, names in joint.local.PARENTS.items():
        for name in names:
            bond((*site, center), (*site, name))
    bond((*ext, "H"), (*ext, "N"))
    context = joint.contacts(site, coords, elements, graph)
    order, cuts, _ = context
    hb = order.index((*site, "HB2"))
    hd = order.index((*site, "HD2"))
    assert cuts[hb, order.index((*site, "HG2"))] == 0
    assert cuts[hb, hd] == 2.4 and cuts[hd, hb] == 0
    assert cuts[hb, order.index((*ext, "H"))] == 2.2
    assert cuts[order.index((*site, "HE")), order.index((*ext, "O"))] == 1.85
    log = {}
    value = joint.terms(np.zeros((17, 3)), np.zeros(16), context, log)
    assert min(log["internal"], log["external"]) > 0
    assert value == pytest.approx(log["internal"] + log["external"])
    graph[*site, "HB2"].clear()
    with pytest.raises(ValueError, match="attachment"):
        joint.contacts(site, coords, elements, graph)
