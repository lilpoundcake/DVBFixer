"""Compare incremental GROMOS counts with full recounts after every removal."""

import numpy as np
import pytest

from dvbfixer.cluster import compute_distance_matrix, gromos_cluster


def _recount(distances, cutoff, limit):
    remaining = np.arange(len(distances))
    ids = np.full(len(distances), -1, dtype=np.int32)
    centers, populations = [], []
    while remaining.size and len(centers) < limit:
        pairs = distances[np.ix_(remaining, remaining)] <= cutoff
        best = np.argmax(pairs.sum(axis=1))
        members = pairs[best]
        ids[remaining[members]] = len(centers)
        centers.append(int(remaining[best]))
        populations.append(int(members.sum()))
        remaining = remaining[~members]
    return ids, centers, populations


@pytest.mark.parametrize("limit", [0, 1, 4, 100])
@pytest.mark.parametrize("cutoff", [0.0, 30.0, np.float64(60), 180.0])
def test_gromos_matches_recount(limit, cutoff):
    rng = np.random.default_rng(42)
    directed = rng.choice([0.0, 30.0, 90.0, np.nan], (17, 17))
    np.fill_diagonal(directed, 0)
    for matrix in (
        np.empty((0, 0)),
        compute_distance_matrix(rng.normal(0, 45, (71, 6))),
        directed.T,
        np.full((2, 2), np.nan),
    ):
        before = matrix.copy()
        expected = _recount(matrix, cutoff, limit)
        ids, centers, populations = gromos_cluster(matrix, cutoff, limit)
        np.testing.assert_array_equal(matrix, before)
        np.testing.assert_array_equal(ids, expected[0], strict=True)
        assert (centers, populations) == expected[1:]


def test_gromos_inclusive_ties_and_limit(capsys):
    values = np.array([0, 90, 30, 120, 180], dtype=np.float32)
    distances = np.abs(values[:, None] - values)
    ids, centers, populations = gromos_cluster(distances, 30, 2, verbose=True)
    assert ids.tolist() == [0, 1, 0, 1, -1]
    assert centers == [0, 1]
    assert populations == [2, 2]
    assert capsys.readouterr().out == (
        "  Cluster 0: center=0, members=2, remaining=3\n"
        "  Cluster 1: center=1, members=2, remaining=1\n"
    )
