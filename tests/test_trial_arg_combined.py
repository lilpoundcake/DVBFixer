import numpy as np
import pytest
from scripts.trial_arg_combined import PARENTS, combine, repulsion


def test_equal_rank_and_ties():
    scores = combine(np.array([1, 2, 2]), np.array([0, 100, 100]))
    np.testing.assert_allclose(scores, [2 / 3, 2 / 3, 2 / 3])
    assert scores.argmin() == 0
    with pytest.raises(ValueError, match="nonfinite"):
        combine(np.array([np.nan]), np.array([1]))


def test_donor_allows_linear_oxygen_contact_only():
    hydrogen = {n: [20, 0, 0] for group in PARENTS.values() for n in group}
    hydrogen["HE"] = [0, 0, 0]
    oxygen = np.array(["O"])
    coords = np.array([[1.89, 0, 0]])
    assert repulsion(hydrogen, coords, oxygen) == pytest.approx(0)
    assert repulsion(hydrogen, coords, np.array(["C"])) > 0
    assert repulsion(hydrogen, coords / 2, oxygen) > 0
    hydrogen["HB2"] = [0, 0, 0]
    assert repulsion(hydrogen, coords, oxygen) == pytest.approx(4 * (2.72 - 1.89) ** 2)
