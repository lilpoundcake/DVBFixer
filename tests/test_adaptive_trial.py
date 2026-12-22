import csv
import itertools
from collections import Counter

import pytest
from scripts.adaptive_trial import DOC, choose, decide, distribution, evaluate, summarize


@pytest.mark.parametrize(
    "scores,n",
    [
        ([], 15),
        ([5], 15),
        ([100, -20], 15),
        ([2, 0, -1], 5),
        ([0, 5, 3.00001], 15),
        ([0, 0, 0], 15),
    ],
)
def test_trigger(scores, n):
    assert decide(scores)[0] == n


def test_invalid_score():
    with pytest.raises(ValueError):
        decide([1, 2, float("nan")])


def test_subset_distribution():
    values = [-1, 0, 1, 1, 0, -1]
    for k in range(len(values) + 1):
        assert distribution(values, k) == Counter(map(sum, itertools.combinations(values, k)))


def check(name, rows):
    with (DOC / f"adaptive-{name}-2026-12-22.csv").open() as f:
        assert list(csv.DictReader(f)) == [
            {k: "" if v is None else str(v) for k, v in r.items()} for r in rows
        ]


def test_published_decisions():
    choices = list(choose())
    check("choices", choices)
    rows = list(evaluate(choices))
    check("results", rows)
    check("summary", summarize(rows))


def test_fixed_budget_boundary():
    from scripts.adaptive_fixed import compare, equal_budget, fixed

    rows = list(compare(fixed()))
    check("fixed", rows)
    assert equal_budget(rows) == {12: 1391975640}


def test_paired_search_and_water_evidence():
    import json

    from scripts.adaptive_pair import verify

    with (DOC / "adaptive-pair-2026-12-22.csv").open() as f:
        verify(list(csv.DictReader(f)), [])
    details = json.loads((DOC / "adaptive-contacts-2026-12-22.json").read_text())
    with (DOC / "adaptive-water-2026-12-22.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 86
    assert len({v["before"] for v in details.values()}) == 3
    for r in rows:
        if r["status"] != "turned":
            continue
        evidence = details.pop(r["arm"] + ":" + r["case"])
        assert r["severe_new"] == r["buffer_new"] == "0"
        for pair in evidence["contacts"]:
            if pair["1"]["gap"] <= 0.1:
                assert pair["0"]["strong"] and pair["1"]["strong"]
                assert pair["0"]["distance"] <= pair["1"]["distance"]
    assert not details
