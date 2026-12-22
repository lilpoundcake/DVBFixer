import numpy as np
import pytest
from scripts import arg_distal_bounds as trial


def test_local_distal_limits_only():
    original = trial.ten_combined.search.__globals__["fast"]
    before = original.search.__globals__["light"].optimize.__globals__
    local = trial.widened().__globals__["fast"]
    after = local.search.__globals__["light"].optimize.__globals__
    assert local.light is original.light
    assert after["objective"] is trial.ten_combined.ten_kernel.objective
    assert before.keys() == after.keys()
    assert {k for k in before if before[k] is not after[k]} == {"LIMIT"}
    np.testing.assert_array_equal(before["LIMIT"], np.deg2rad([25] * 4 + [3] * 3 + [6] * 3))
    np.testing.assert_array_equal(after["LIMIT"], np.deg2rad([25, 25, 40, 40] + [3] * 3 + [6] * 3))


def test_passing_only_and_stable_tie():
    first = dict(issues="", winner="1", score="2", sym=1, exact=2, outside="0")
    second = dict(first, winner="0", outside="1", exact=1)
    refused = dict(second, issues="plane", score="", exact="", sym="")
    result = trial.summarize([first, second, refused])
    assert result["sym_hit"] == result["exact_available"] == 1
    assert result["exact_hit"] == result["winner_outside"] == 0
    assert result["outside"] == 2 and result["passing_outside"] == 1
    assert trial.summarize([refused])["sym_available"] == 0
    with pytest.raises(ValueError, match="winner"):
        trial.summarize([second, first])
