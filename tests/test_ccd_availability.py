import pytest
from scripts import ccd_availability as ccd


def test_exchange_only_no_alignment():
    pose = {n: (float(i), 0, 0) for i, n in enumerate(ccd.light.NAMES)}
    parent = pose | {"NH1": pose["NH2"], "NH2": pose["NH1"]}
    exact, sym = ccd.distances(pose, parent)
    assert exact > 0 and sym == 0
    shifted = {n: (x, 1, 0) for n, (x, _, _) in pose.items()}
    assert ccd.distances(pose, shifted) == (1, 1)


@pytest.mark.parametrize(
    "fail,loss",
    [("images", "images"), ("severe-clash;images", "geometry"), ("worse", "solver/H")],
)
def test_distinct_gates(fail, loss):
    row = dict(
        panel="toy",
        case="toy",
        initial=1,
        final="",
        old=False,
        raw=1,
        raw_exact=2,
        raw_fail="",
        fit=1,
        fit_exact=2,
        fit_fail=fail,
    )
    result = ccd.summarize([row])
    assert result["loss"] == loss
    assert result["raw_all"] == 1 and result["raw_exact_hits"] == 0
    assert not result["fit_all"]


def test_selection_and_shortlist_differ():
    winner = dict(
        panel="toy",
        case="toy",
        initial=1,
        final=2,
        old=True,
        raw=2,
        raw_exact=2,
        raw_fail="",
        fit=2,
        fit_exact=2,
        fit_fail="",
    )
    later = dict(winner, initial=6, final=1, old=False, fit=0.8)
    summary = ccd.summarize([winner, later])
    assert summary["loss"] == "shortlist" and summary["all_winner_hit"]
    assert ccd.summarize([winner, dict(later, initial=5, final=3)])["loss"] == "selection"
