import pytest
from scripts.arg_chi_audit import metrics, summarize, winners


def test_wrap_boundary_and_prefix():
    row = metrics([179, -160, 41, 0], [-179, 160, 0, 0])
    assert row["error1_deg"] == 2
    assert row["error2_deg"] == 40
    assert [row[f"through{i}"] for i in range(1, 5)] == [1, 1, 0, 0]
    assert row["first_error"] == "chi3"


def test_first_failure_counts():
    rows = [dict(metrics([x, 0, 0, 180], [0, 0, 0, -180]), delta_A=0) for x in (40, 40.01)]
    summary = summarize("10", rows)
    assert summary["first_none"] == summary["first_chi1"] == summary["through4"] == 1


def test_invalid_angle():
    with pytest.raises(ValueError, match="torsion"):
        metrics([float("nan")] * 4, [0] * 4)


def test_reject_wrong_winner():
    grid = [{"fit": {"index": "1", "candidate": {}}}]
    with pytest.raises(ValueError, match="winner"):
        list(winners({}, b"", grid, [{"index": "0"}]))
