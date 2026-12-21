import numpy as np
from scripts.pilot_contacts import features, related


def test_contact_screen():
    seq = "ACDEFGHIKLMNPQRSTVWY" * 3
    assert related(seq, seq)
    assert related(seq, "".join("A" if i % 5 == 4 else c for i, c in enumerate(seq)))
    assert not related(seq, "Y" * 60)


def test_contacts_exclude_self_keep_case_and_insertion_and_pool_nh():
    site = ("a", "1", "")
    env = {
        (*site, "O"): ((0, 0, 0), 2, b"ARG"),
        ("A", "1", "", "O"): ((0, 0, 3), 2, b"GLY"),
        ("a", "1", "A", "OD1"): ((0, 0, 4), 3, b"ASP"),
    }
    points = np.zeros((2, 6, 3))
    points[0, 4, 2] = points[1, 5, 2] = 15
    a, b = features(points, env, site)
    np.testing.assert_array_equal(a, b)
    assert a.sum() == 10
    assert a[2, 2, 1] == a[2, 3, 3] == 2
