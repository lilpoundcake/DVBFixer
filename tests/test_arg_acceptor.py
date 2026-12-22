import numpy as np
import pytest
from scripts import arg_acceptor as trial


def test_angle_bounds_and_independent_weights():
    oh = np.array([2, 0, 0])
    assert trial.direction(oh, None) == (1, 1)
    assert trial.direction(oh, [1, 0, 0]) == (0, 0)
    assert trial.direction(oh, [1, 1, 0]) == pytest.approx((0, np.cos(np.radians(75))))
    assert trial.direction(oh, [0, 2, 0]) == pytest.approx((1, np.sqrt(3) / 2))
    assert trial.direction(oh, [-1, np.sqrt(3), 0]) == pytest.approx((1, 1))


def test_global_assignment():
    assert trial.optimum(np.array([[1, 0.8], [0.9, 0]])) == pytest.approx(1.7)
    assert trial.optimum(np.empty((5, 0))) == 0


@pytest.mark.parametrize(
    ("res", "o", "c"),
    [
        (b"ALA", "O", "C"),
        (b"ASN", "OD1", "CG"),
        (b"ASP", "OD2", "CG"),
        (b"GLU", "OE2", "CD"),
        (b"GLN", "OE1", "CD"),
    ],
)
def test_carbon_identity(res, o, c):
    site = ("a", 9, "A")
    env = {
        (*site, o): ([1, 0, 0], 2, res),
        (*site, "OXT"): ([2, 0, 0], 4, res),
        ("a", 9, "", c): ([0, 0, 0], 0, res),
        ("A", 9, "A", c): ([0, 0, 0], 0, res),
    }
    assert not list(trial.targets(env, site))
    for carbon in (None, ([1, 0, 0], 0, res), ([0, 0, 0], 1, res), ([0, 0, 0], 0, b"ARG")):
        if carbon:
            env[*site, c] = carbon
        (target,) = trial.targets(env, ("a", 10, ""))
        assert target[2] is None
    env[*site, c] = ([0, 0, 0], 0, res)
    (target,) = trial.targets(env, ("a", 10, ""))
    np.testing.assert_equal(target[2], [-1, 0, 0])


def test_bad_seal_prevents_readback(tmp_path, monkeypatch):
    monkeypatch.setattr(trial.trial, "read", lambda _: pytest.fail("early read"))
    (tmp_path / "plan.json").write_text("{}")
    (tmp_path / "choices.csv").write_text("")
    with pytest.raises(ValueError, match="seal"):
        trial.report(tmp_path, "wrong")
