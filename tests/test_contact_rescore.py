import pytest
from scripts import contact_rescore as trial


def test_refusals_do_not_return_a_pose():
    attempts = [dict(index=str(i), issues=["images"]) for i in range(5)]
    result = attempts, None, None
    assert trial.rescore(b"", (), result) == (result, [], "")
    with pytest.raises(ValueError, match="inconsistent"):
        trial.rescore(b"", (), (attempts, None, b"unexpected"))
    with pytest.raises(ValueError, match="distinct"):
        trial.rescore(b"", (), (attempts[:4], None, None))


def test_updated_winner_replaces_output_without_mutating_attempts(monkeypatch):
    source = b"source"
    ids = ["7", "2", "9", "1", "0"]
    attempts = [dict(index=i, issues=[], candidate=i.encode(), score=0) for i in ids]

    def evaluate(*args):
        return [
            dict(
                index=i,
                staged_sha=trial.panel.sha(i.encode()),
                initial=0,
                refined_bonus=int(i in ("2", "9")),
                count=0,
                r1=1,
            )
            for i in ids
        ]

    monkeypatch.setattr(trial.rank, "evaluate", evaluate)
    monkeypatch.setattr(trial, "staged_bytes", lambda case, source, pose: pose)
    before = (attempts, attempts[0], b"7")
    (_, winner, data), _, gap = trial.rescore(source, ("A", "1", ""), before)
    assert data == b"2" and winner["index"] == "2" and gap == 0
    assert all(a["score"] == 0 and "r1" not in a for a in attempts)
