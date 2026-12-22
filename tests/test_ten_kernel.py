import numpy as np
import pytest
from scripts import light_arg as light
from scripts import ten_kernel as kernel


def test_objective_bits_and_scratch_reuse():
    rng = np.random.default_rng(108)
    frame = {n: rng.normal(size=3) for n in sorted(light.HEAVY)}
    fixed = rng.normal(size=(129, 3))
    n = len(light.MOVING)
    cuts = np.triu(rng.uniform(0, 4, (n, n + len(fixed))), 1)
    base = light.objective(frame, cuts, fixed)
    fast = kernel.objective(frame, cuts, fixed)
    for x in (np.zeros(10), light.LIMIT, -light.LIMIT, rng.uniform(-light.LIMIT, light.LIMIT)):
        p = base[0](x)[0]
        for i, args in enumerate(((x,), (p, x), (x,))):
            expected = base[i](*args)
            actual = fast[i](*args)
            for a, b in zip(expected, actual, strict=True):
                assert np.asarray(a).tobytes() == np.asarray(b).tobytes()
    p[0] = fixed[0]
    cuts[0, n] = 1
    with pytest.raises(ValueError, match="coincident"):
        fast[1](p, x)


def test_failed_attempt_and_decision_are_independent():
    fit = dict(index="9", output_sha="a", issues=["plane", "images"])
    result = ([fit], None, None)
    attempts = [("1", "9", "a", "plane;images", "")]
    decision = ("1", "", "")
    assert kernel._check(result, attempts, decision) == ([], False)
    assert kernel._check(result, attempts, ("1", "9", "a")) == ([], True)
    fit["output_sha"] = "b"
    assert kernel._check(result, attempts, decision) == ([1], False)


def test_only_solver_is_rebound():
    local_batch = kernel._ten.__globals__["batch"]
    local_search = local_batch.__globals__["ccd_fast"].search
    local_light = local_search.__globals__["light"]
    assert local_light.optimize.__globals__["objective"] is kernel.objective
    assert local_light.objective is light.objective
    assert light.optimize.__globals__["objective"] is light.objective
    assert kernel._ten.__globals__["old"].pool is kernel.live.old.pool
