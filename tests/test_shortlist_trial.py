import numpy as np
import pytest
from scripts.shortlist_trial import distance, plans


def test_diversity_accounts_for_terminal_symmetry():
    a = np.arange(18, dtype=float).reshape(6, 3)
    b = a[[0, 1, 2, 3, 5, 4]]
    assert distance(a, b) == 0
    assert distance(a, b + [3, 4, 0]) == pytest.approx(5)
    with pytest.raises(ValueError):
        distance(a[:5], b)


def test_screening_rescue_and_maximin_budgets():
    rows = [
        dict(
            index=str(i),
            clear=i != 0,
            initial=i,
            radial=100 if i in (0, 16) else 0,
            points=[[i, 0, 0]] * 6,
        )
        for i in reversed(range(17))
    ]
    result = plans(rows)
    assert result["five"] == list("12345")
    assert result["rescue"] == ["1", "2", "3", "16", "4"]
    assert result["spread"] == ["1", "2", "3", "15", "9"]
    assert result["fifteen"] == [str(i) for i in range(1, 16)]


def test_steric_ties_follow_numeric_order():
    rows = [
        dict(index=str(i), clear=True, initial=0, radial=0, points=[[0, 0, 0]] * 6)
        for i in reversed(range(15))
    ]
    result = plans(rows)
    for arm in ("five", "spread", "rescue"):
        assert result[arm] == list("01234")
    with pytest.raises(ValueError):
        plans(rows[1:])


def test_five_fresh_search_against_published_control(monkeypatch):
    from pathlib import Path

    from openmm.app import ForceField, Modeller
    from scripts.shortlist_live import old, search

    if not Path("tmp/light-seed-01").exists():
        pytest.skip("requires retained historical inputs")
    masks = list(old.masks())
    case, source, site = masks[28]
    d = case["source_sha"]
    table = old.read(Path("docs/research/contact-winners-2026-12-22.csv"))
    (expected,) = [r for r in table if r["source_sha"] == d and r["arm"] == "refined_bonus"]

    def forbidden(*args, **kwargs):
        pytest.fail("unexpected whole-system operation")

    monkeypatch.setattr(ForceField, "createSystem", forbidden)
    monkeypatch.setattr(Modeller, "addHydrogens", forbidden)
    fits, best, data = search(source, site, "five")
    assert len(fits) == 5 and best["index"] == expected["index"]
    assert old.panel.sha(data) == expected["staged_sha"]
