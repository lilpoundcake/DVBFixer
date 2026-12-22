import numpy as np
import pytest
from scripts import arg_split_fit as trial


@pytest.mark.parametrize(("arm", "indices"), [("distal", [2, 3]), ("proximal", [0, 1])])
def test_optimizer_only(monkeypatch, arm, indices):
    x = np.arange(1, 11) / 10
    gradient = 2 * x
    transform = object()

    def score(y):
        return y @ y

    def objective():
        return transform, score, lambda y: (score(y), gradient)

    monkeypatch.setattr(trial.ten_kernel, "objective", objective)
    monkeypatch.setattr(trial.ten_combined, "build", lambda fn: fn())
    assert trial.build(trial.ARMS["control"]) is trial.ten_combined.search
    trans, after, optimize = trial.build(trial.ARMS[arm])
    assert trans is transform and after is score
    value, g = optimize(x)
    expected = 2 * x
    expected[indices] -= 2.25 * x[indices]
    np.testing.assert_allclose(g, expected)
    np.testing.assert_array_equal(gradient, 2 * x)
    assert value == pytest.approx(after(x) - 1.125 * sum(x[indices] ** 2))


def test_pairs():
    def rows(bits):
        return {i: {"hit": bit} for i, bit in enumerate(bits)}

    assert trial.paired(rows("0101"), rows("1001"), "hit") == {
        "gain": [0],
        "loss": [1],
        "neither": [2],
        "both": [3],
    }


def test_seal_before_readback(tmp_path, monkeypatch):
    (tmp_path / "plan.json").write_text("{}")
    choices = tmp_path / "choices.csv"
    choices.write_text("before")
    pin = trial.archive.seal(tmp_path)
    choices.write_text("after")
    monkeypatch.setattr(trial.baseline.old, "masks", lambda: pytest.fail("early join"))
    with pytest.raises(ValueError, match="seal"):
        trial.report(tmp_path, pin)
