"""Protocol and finite-difference direction controls, without licensed runtimes."""
import pytest
from scripts.one_non_junction_worker import checked_protocol, directional_slope


def test_followup_budget_is_declared_and_cannot_silently_expand():
    base = {"mode": "remove-junction", "parent": "retained", "passes": 3,
            "iteration_cap": 3000, "tolerance": 1e-6, "fd_steps_A": [1e-4, 5e-5]}
    assert checked_protocol(base) == 3
    assert checked_protocol({**base, "mode": "energy-only", "passes": 0}) == 0
    assert checked_protocol({**base, "mode": "matched-modeller", "passes": 6}) == 6
    assert checked_protocol({**base, "mode": "matched-rfd3", "passes": 6}) == 6
    for change in ({"passes": 4}, {"tolerance": 1e-8}, {"extra_restraint": True},
                   {"mode": "energy-only"}, {"parent": ""}, {"fd_steps_A": [1e-3]}):
        with pytest.raises(ValueError, match="undeclared"):
            checked_protocol({**base, **change})


def test_symmetric_bond_extension_derivative_has_correct_sign_and_scale():
    # E = (distance - 1.33)^2, at distance 1.5, dE/dd = 0.34.
    gradient = [[-.34, 0., 0.], [.34, 0., 0.]]
    assert directional_slope(gradient, [0., 0., 0.], [1.5, 0., 0.]) == pytest.approx(.34)
    assert directional_slope([[0., -.34, 0.], [0., .34, 0.]], [1., 2., 3.], [1., 3.5, 3.]) == pytest.approx(.34)
    with pytest.raises(ValueError, match="degenerate"):
        directional_slope(gradient, [0., 0., 0.], [0., 0., 0.])
