"""Check tiled distances against the original per-frame NumPy calculation."""

import numpy as np
import pytest

from dvbfixer.cluster import compute_distance_matrix, gromos_cluster


def _rows(data):
    a = np.radians(data)
    result = np.zeros((len(a), len(a)), dtype=np.float32)
    for i in range(len(a) - 1):
        diff = a[i] - a[i + 1:]
        wrapped = np.arctan2(np.sin(diff), np.cos(diff))
        distances = np.degrees(np.sqrt(np.mean(wrapped ** 2, axis=1)))
        result[i, i + 1:] = result[i + 1:, i] = distances
    return result


@pytest.mark.parametrize("width", [1, 2, 6, 7, 8, 24])
@pytest.mark.parametrize("dtype", [np.float32, np.float64])
def test_distance_matrix_layout_and_partial_tiles(width, dtype):
    rng = np.random.default_rng(42)
    data = rng.uniform(-720, 720, (129, width * 2)).astype(dtype)
    for angles in (data[:, ::2], data[:, list(range(width))]):
        before = angles.copy()
        actual = compute_distance_matrix(angles)
        expected = _rows(angles)
        assert actual.dtype == np.float32
        assert actual.tobytes() == expected.tobytes()
        np.testing.assert_array_equal(angles, before)


def test_wraparound_cutoffs_and_duplicates():
    cutoff = np.float32(30)
    values = np.array([
        0, np.nextafter(cutoff, np.float32(0)), cutoff, np.nextafter(cutoff, np.float32(31)),
        -180, 180, 540, -179, 179, 360, -360, 0,
    ], dtype=np.float64)
    data = np.repeat(np.resize(values, 131)[:, None], 6, axis=1)
    actual = compute_distance_matrix(data)
    expected = _rows(data)
    assert actual.tobytes() == expected.tobytes()
    assert (actual[0, 1:4] <= cutoff).tolist() == [True, True, False]
    assert actual[7, 8] == 2
    assert actual[4, 5] > 0  # preserve sin(2π) roundoff even at cutoff zero
    for threshold in (0, *values[1:4], 180):
        ids, centers, populations = gromos_cluster(actual, threshold)
        ref = gromos_cluster(expected, threshold)
        np.testing.assert_array_equal(ids, ref[0])
        assert (centers, populations) == ref[1:]


@pytest.mark.parametrize("n", [0, 1, 64, 65])
def test_distance_matrix_missing_values(n):
    data = np.zeros((n, 3))
    data[::5, 1] = np.nan
    actual = compute_distance_matrix(data)
    np.testing.assert_array_equal(actual, _rows(data), strict=True)
    assert not actual.diagonal().any()


def test_distance_progress(capsys):
    compute_distance_matrix(np.zeros((2001, 1)), verbose=True)
    assert capsys.readouterr().out == (
        "Computing 2001x2001 distance matrix...\n  2000/2001 rows...\n"
    )
