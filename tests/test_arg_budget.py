import pytest
from scripts import arg_budget as trial


@pytest.mark.parametrize("tail", [1, 2, 3, 4])
def test_padding_does_not_replace_scores(monkeypatch, tail):
    fits = {i: dict(issues=i == 2, output_sha=str(i)) for i in range(5 + tail)}
    calls = []

    def evaluate(data, *_):
        ids = data["lists"]["final"]
        assert len(set(ids)) == len(ids) == 5
        calls.append(ids)
        return [
            dict(index=i, staged_sha=str(i), refined_bonus=len(calls))
            for i in ids
            if not fits[i]["issues"]
        ]

    monkeypatch.setattr(trial.contact_rank, "evaluate", evaluate)
    scores = trial.score(fits, None, None, None)
    assert scores == {i: 1 + i // 5 for i in fits if i != 2}


def test_stable_and_no_replacement():
    rows = [
        dict(source_sha="s", index=str(i), staged_sha=str(i), score=value)
        for i, value in enumerate([""] * 8 + [-1, -1, 4])
    ]
    assert trial.select(rows, "10")["index"] == "8"
    assert trial.select(rows, "40") == dict(
        source_sha="s", budget="40", starts=11, valid=3, index="10", staged_sha="10"
    )
    assert trial.select(rows[:8], "all")["index"] == ""
