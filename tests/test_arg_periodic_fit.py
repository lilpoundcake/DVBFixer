import numpy as np
from scripts import arg_periodic_fit as trial


def test_gradient_and_phase():
    assert trial.gradient_error() < 1e-8
    x = np.full(10, np.pi / 6)
    value, grad = trial.penalty(x)
    np.testing.assert_allclose(value, 1)
    np.testing.assert_allclose(grad, [0.75] * 4 + [0] * 6)
    np.testing.assert_allclose(trial.penalty(x + 2 * np.pi / 3)[1], grad)


def test_only_solver_changes():
    original = trial.ten_combined.search
    variant = trial.ten_combined.build(trial.periodic)
    assert original is trial.ten_combined.search and variant is not original
    assert (
        original.__globals__["fast"].search.__globals__["light"].optimize.__globals__["objective"]
        is trial.ten_kernel.objective
    )


def test_empty_and_stable_tie():
    group = [dict(issues="solver", winner="0")] * 10
    assert trial.summarize(group)["sym_hit"] == 0
    group[0] = dict(issues="", winner="1", score="1", index="5", sym=1, exact=2)
    group[1] = dict(group[0], winner="0", index="4", exact=1)
    result = trial.summarize(group)
    assert result["sym_hit"] == result["exact_available"] == 1
    assert result["exact_hit"] == 0
