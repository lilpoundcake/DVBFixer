import pytest
from scripts import arg_branch as trial


def test_distinct_branches_and_fallback_order():
    order = [0, 1, 9, 18, 27, 40, 41, 42, 43, 44, 2, 5, 6, 10, 11]
    assert list(trial.plan(order, None)) == order[:10]
    third = trial.plan(order, 2)
    assert list(third) == order[:5] + [5, 6, 40, 41, 42]
    assert third[5] == "0" and third[6] == "1"
    fourth = trial.plan(order, 3)
    assert list(fourth) == order[:5] + [2, 10, 40, 41, 42]
    assert fourth[2] == "0" and fourth[10] == "9"


@pytest.mark.parametrize("order", [list(range(14)), list(range(15)) + [0]])
def test_invalid_order(order):
    with pytest.raises(ValueError, match="coverage"):
        trial.plan(order, 2)


def test_no_retry_and_stable_tie():
    order = list(trial.plan(list(range(20)), None))
    rows = [dict(index=i, issues="", score="1") for i in range(20)]
    rows[0].update(issues="failed", score="")
    rows[10]["score"] = "100"
    assert trial.choose([rows[i] for i in order]) == (9, rows[1])


def test_missing_archive_is_not_a_quality_pass():
    good = dict(pdb_sha="p", after_failed="", after_site="1", after_wide="0")
    assert trial.full(1, good) == 1
    assert trial.full(1, dict(good, after_wide="1")) == 0
    assert trial.full(1, None) == ""
    assert trial.full(1.01, None) == 0
    assert trial.attainable([0, ""]) == ""
    assert trial.attainable(["", 1]) == 1


def test_seal_detects_mutation(tmp_path, monkeypatch):
    monkeypatch.setattr(trial, "OUT", tmp_path)
    data = tmp_path / "lists.csv"
    data.write_bytes(b"frozen")
    trial.seal("search.csv", ["lists.csv"])
    pin = trial.sha((tmp_path / "search.csv").read_bytes())
    trial.verify("search.csv", pin)
    data.write_bytes(b"changed")
    with pytest.raises(ValueError, match="SHA mismatch"):
        trial.verify("search.csv", pin)
