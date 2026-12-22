from collections import Counter

import pytest
from scripts import rotamer_frequency as rf


def test_periodic_bins_and_first_tie():
    assert rf.nearest([-179, 300, 0, 120]) == (180, -60, -60, 60)
    assert [rf.nearest(g) for g in rf.GRID] == list(rf.GRID)
    with pytest.raises(ValueError):
        rf.nearest([60, 60, 60, float("nan")])


def test_screen_joint_frequency_and_steric_penalty():
    rows = [
        dict(index=str(i), chi=rf.GRID[i], clear=i != 0, initial=0.2 if i >= 5 else 0)
        for i in reversed(range(7))
    ]
    votes = Counter({rf.GRID[0]: 100, rf.GRID[5]: 1, rf.GRID[6]: 2})
    # ln(2) < 4 * 0.2 < ln(3); unseen tuples tie in numerical grid order.
    assert rf.shortlist(rows, votes) == ["6", "1", "2", "3", "4"]


def test_refuse_without_replacement():
    ids = list("12345")
    attempts = {i: {"issues": ["images"]} for i in ids}
    attempts["6"] = {"issues": []}
    assert rf.choose(ids, attempts, None, None, None) == ([], {})


def test_final_score_only_stable_tie(monkeypatch):
    rows = [
        dict(index=str(i), refined_bonus=s, initial_bonus=i)
        for i, s in enumerate([1, 2, 2, 0, 0])
    ]
    monkeypatch.setattr(rf.contact, "evaluate", lambda *args: rows)
    ids = list("01234")
    _, winner = rf.choose(ids, {i: {"issues": []} for i in ids}, None, None, None)
    assert winner["index"] == "1"


def test_freeze_detects_changed_lists(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(rf, "ROOT", tmp_path)
    path = tmp_path / "lists.json"
    path.write_text("{}")
    rf.seal("freeze.json", [path.name])
    pin = capsys.readouterr().out.strip()
    rf.verify("freeze.json", pin)
    path.write_text("[]")
    with pytest.raises(ValueError, match="changed input"):
        rf.verify("freeze.json", pin)
