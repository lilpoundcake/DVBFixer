import numpy as np
import pytest
from scripts.probe_arg_cluster_panel import cluster, distances


def test_head_exchange_and_fixed_frame():
    head = np.arange(12).reshape(4, 3)
    moved = head.copy()
    moved[0, 0] += 2
    d = distances(np.array([head, head[[0, 1, 3, 2]], head + [0, 3, 4], moved]))
    np.testing.assert_allclose(d, d.T)
    np.testing.assert_allclose(d[0], [0, 0, 5, 1])


def test_fixed_zero_and_medoid_update():
    x = np.array([0, 1, 2, 8, 9, 10])
    centers, labels, seeds, iterations = cluster(abs(x[:, None] - x), 0, 2)
    assert seeds == [0, 5]
    assert centers == [0, 4]
    assert iterations == 2
    assert labels.tolist() == [0, 0, 0, 1, 1, 1]


def test_ties_and_budget():
    x = np.arange(17)
    d = abs(x[:, None] - x)
    centers, labels, seeds, _ = cluster(d, 8)
    assert seeds[:3] == [8, 0, 16]
    assert len(set(centers)) == 9
    assert centers[0] == 8
    assert labels[7] == 0
    with pytest.raises(ValueError, match="insufficient"):
        cluster(np.zeros((10, 10)), 0)
