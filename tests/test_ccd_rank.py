import pytest
from scripts.ccd_rank import ARMS, rank, select


def grid():
    return [
        dict(index=str(i), initial=0.25 * i, radial=10.0 if i == 6 else 0.0, clear=i != 0)
        for i in range(7)
    ]


def test_factorial_screen_and_radial_are_independent():
    rows = grid()
    lists = {arm: rank(rows, arm) for arm in ARMS}
    assert lists["steric"] == list("01234")
    assert lists["screen"] == lists["final"] == list("12345")
    assert lists["radial"] == list("60123")
    assert lists["both"] == lists["shortlist"] == list("61234")
    attempts = {
        row["index"]: dict(radial=row["radial"], after=row["initial"], issues=[]) for row in rows
    }
    assert select(lists["shortlist"], attempts, "shortlist") == "1"
    assert select(lists["both"], attempts, "both") == "6"
    attempts["6"]["issues"] = ["images"]
    assert select(lists["both"], attempts, "both") == "1"
    for i in "1234":
        attempts[i]["issues"] = ["severe-clash"]
    assert select(lists["both"], attempts, "both") == ""


def test_numeric_ties_and_no_screen_fallback():
    rows = [dict(index=i, initial=0.0, radial=0.0, clear=False) for i in ("11", "2")]
    assert rank(rows, "steric") == ["2", "11"]
    assert not rank(rows, "screen")
    rows[0]["clear"] = True
    assert rank(rows, "both") == ["11"]
    attempts = {r["index"]: dict(radial=1, after=1, issues=[]) for r in rows}
    assert select(["11", "2"], attempts, "final") == "11"
    assert select(["2", "11"], attempts, "final") == "2"
    rows[0]["radial"] = float("nan")
    with pytest.raises(ValueError, match="ranking"):
        rank(rows, "radial")
