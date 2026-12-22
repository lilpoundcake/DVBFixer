import pytest
from scripts import arg_image_budgets as study


def test_original_positions_and_stable_ties():
    group = [
        dict(position=str(p), control=c, augmented=a)
        for p, c, a in [(4, 1, 1), (6, 2, 2), (10, 2, 3), (11, 4, 4)]
    ]
    assert [r["position"] for _, _, r in study.picks(group)] == ["4", "4", "6", "10", "11", "11"]


@pytest.mark.parametrize(
    "key",
    ["before", "after", "control", "augmented", "pick_control", "pick_augmented", "staged_sha"],
)
def test_overlap_allows_larger_shell_but_requires_identical_matching(key):
    row = dict(
        source_sha="s",
        index="2",
        staged_sha="h",
        position="5",
        images=9,
        before=1,
        after=2,
        control=1.5,
        augmented=3.5,
        control_budgets=[5],
        augmented_budgets=[5, 10],
    )
    ref = {k: str(v) for k, v in row.items()}
    ref.update(images="8", pick_control="0", pick_augmented="1")
    study.check_overlap([row], {study.identity(ref): ref})
    ref[key] = "different"
    with pytest.raises((ValueError, KeyError)):
        study.check_overlap([row], {study.identity(ref): ref})


def test_refuse_readback_before_seal(tmp_path, monkeypatch):
    (tmp_path / "plan.json").write_text("{}")
    (tmp_path / "choices.csv").write_text("")
    monkeypatch.setattr(study.trial, "read", lambda _: pytest.fail("early read"))
    with pytest.raises(ValueError, match="seal"):
        study.report(tmp_path, "bad")
