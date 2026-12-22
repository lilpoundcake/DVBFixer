import numpy as np
import pytest
from scripts.exposure_rank import EDGES, OUTER, centered, exposure_scores, metrics


def test_centering_removes_null_mean_per_group():
    w = np.arange(147, dtype=float).reshape(3, 7, 7)
    w[..., -1] = 0
    before = w.copy()
    result = centered(w)
    mass = OUTER[..., None] * np.diff(np.array(EDGES[:-1]) ** 3)
    np.testing.assert_allclose((result[..., :-1] * mass).sum((1, 2)) / mass.sum((1, 2)),
                               0, atol=1e-12)
    assert not result[..., -1].any()
    np.testing.assert_array_equal(w, before)


def test_scores_use_masked_environment_and_cutoff():
    source = b"ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 20.00           C  \n"
    w = np.zeros((3, 7, 7))
    w[0, 0, 1] = 1
    points = np.zeros((3, 6, 3))
    points[..., 0] = 8
    points[:, 0, 0] = [3, 5, 4]
    scores = exposure_scores(points, source, ("a", "1", ""), w)
    assert scores.shape == (3,)
    assert scores[0] > scores[1] == 0 > scores[2]
    points[0, 1, 0] = np.nan
    with pytest.raises(ValueError, match="finite"):
        exposure_scores(points, source, ("a", "1", ""), w)


def test_stable_ranks_and_no_hit():
    m = metrics([1, 1, 0], [3, 3, 3], np.array([2, 1, 0.6]))
    assert (m["rmsd"], m["hit_rank"], m["best_rank"]) == (2, 2, 3)
    assert m["rho_contacts"] is None
    assert metrics([1, 2], [1, 2], np.array([2, 3]))["hit_rank"] is None
