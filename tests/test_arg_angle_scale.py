import pytest
from scripts import arg_angle_scale as run


def test_normalization_and_stable_tie():
    group = [
        dict(binary=1, weighted=w, base=0, control=2, pick_control=int(i == 0))
        for i, w in enumerate((0.25, 0.75))
    ]
    other = dict(binary=1, weighted=1, base=0, control=2, pick_control=1)
    pooled = run.factor(group + [other])
    run.score(group, pooled)
    run.score([other], pooled)
    assert [r["mask"] for r in group] == [1, 3]
    assert [r["pick_mask"] for r in group] == [0, 1]
    assert sum(r["global"] for r in group + [other]) == 6
    assert other["mask"] == 2


def test_zero_weight_falls_back_to_binary():
    row = dict(binary=1, weighted=0, base=-1, control=1, pick_control=1)
    run.score([row], run.factor([row]))
    assert row["mask"] == row["global"] == 1


def test_reject_drift_before_readback(tmp_path, monkeypatch):
    root = tmp_path / "run"
    run.freeze(root)
    seal = run.archive.seal(root)
    (root / "choices.csv").write_text("changed")
    monkeypatch.setattr(run, "load", lambda name: pytest.fail(name))
    with pytest.raises(ValueError, match="seal"):
        run.evaluate(root, seal)
