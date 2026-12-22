import csv
import json
from pathlib import Path

from scripts import arg_budget, arg_terms
from scripts.ten_bench import sha

DOC = Path("docs/research")


def data(name, ext="csv"):
    return (DOC / f"arg-{name}-2026-12-22.{ext}").read_bytes()


def table(name):
    return list(csv.DictReader(data(name).decode().splitlines()))


def test_score_terms_and_downstream_readback():
    plan = data("terms-plan", "json")
    assert sha(plan + data("terms-choices")) == (
        "5e70cd8f40eabee51b7b8559b02c3a1eaa468cbc7624845ccc3ce4fd11a28c10"
    )
    assert sha(Path(arg_terms.__file__).read_bytes()) == json.loads(plan)["script"]
    expected = {r["staged_sha"]: r["score"] for r in table("medoid-choices")}
    rows = table("terms-choices")
    for r in rows:
        assert r["control"] == expected.pop(r["staged_sha"])
        terms = arg_terms.terms(
            dict(
                r1=float(r["radial"]), after=-float(r["steric"]) / 4, count=int(r["matching"]) // 2
            )
        )
        assert all(float(r[k]) == v for k, v in terms.items())
    assert not expected
    results = list(arg_terms.results(rows))
    assert [{k: str(v) for k, v in r.items()} for r in results] == table("terms-results")
    assert [sum(r["full"] for r in results if r["arm"] == a) for a in arg_terms.ARMS] == [
        12,
        11,
        11,
        9,
    ]


def test_archived_budget_choices():
    assert sha(data("budget-freeze")) == (
        "931dd3023a7cb096ccceb9055c81f100efc30610a443c9cb8da7f75a79f6ef80"
    )
    pins = {r["name"]: r["sha"] for r in table("budget-freeze")}
    assert pins["arg_budget.py"] == sha(Path(arg_budget.__file__).read_bytes())
    for name in ("choices", "attempts"):
        assert pins[name + ".csv"] == sha(data("budget-" + name))
    attempts = table("budget-attempts")
    choices = table("budget-choices")
    results = table("budget-results")
    assert len(attempts) == 2266 and len(choices) == 136
    for r, result in zip(choices, results, strict=True):
        subset = [a for a in attempts if a["source_sha"] == r["source_sha"]]
        for a in subset:
            if a["score"]:
                a["score"] = float(a["score"])
        choice = arg_budget.select(subset, r["budget"])
        assert {k: str(v) for k, v in choice.items()} == r
        assert all(result[k] == v for k, v in r.items())
    for row in table("budget-summary"):
        group = [r for r in results if r["budget"] == row["budget"]]
        for k, field in (("hits", "hit"), ("available", "available")):
            assert sum(int(r[f"{row['metric']}_{field}"]) for r in group) == int(row[k])
