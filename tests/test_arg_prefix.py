import csv
import json
from pathlib import Path

import pytest
from scripts import arg_pool_audit, arg_pool_report, arg_prefix

DOC = Path("docs/research")


def data(name, ext="csv"):
    return (DOC / f"arg-prefix-{name}-2026-12-22.{ext}").read_bytes()


def rows(name):
    return list(csv.DictReader(data(name).decode().splitlines()))


def test_distinct_and_bounded_use_original_order():
    clear = list(range(30))
    assert arg_prefix.select(clear, "distinct") == list(range(0, 30, 3))
    assert arg_prefix.select(clear, "bounded") == [0, 1, 2, 3, 4, 5, 6, 7, 9, 12]
    assert arg_prefix.select(clear[:15], "distinct") == arg_prefix.select(clear, "bounded")
    for bad in (clear[:14], clear + [0], clear + [81]):
        with pytest.raises(ValueError):
            arg_prefix.select(bad, "ten")


def test_frozen_live_attempts():
    plan = data("plan", "json")
    assert json.loads(plan)["script"] == arg_prefix.sha(Path(arg_prefix.__file__).read_bytes())
    assert (
        arg_prefix.sha(plan + data("lists"))
        == "7cba289dc3baf9dfc6575237f952e1ab43f853b2ba0b1e6c25c3eae4da092877"
    )
    assert (
        arg_prefix.sha(plan + data("lists") + data("attempts"))
        == "94b27e2fa5e93931352c789dd8a702c4b23ca7324f3f874306a92faec3ef25b7"
    )
    attempts = rows("attempts")
    assert len(attempts) == 1020
    with (DOC / "arg-budget-attempts-2026-12-22.csv").open() as stream:
        refs = list(csv.DictReader(stream))
    lookup = {(r["source_sha"], r["index"]): r for r in refs}
    for planned, r in zip(rows("lists"), attempts, strict=True):
        assert planned.items() <= r.items()
        ref = lookup[r["source_sha"], r["index"]]
        assert all(r[k] == ref[k] for k in ("issues", "score", "staged_sha"))
    results = rows("results")
    assert len({(r["source_sha"], r["arm"]) for r in results}) == 102
    for r in results:
        d, arm = r["source_sha"], r["arm"]
        group = [x for x in attempts if x["source_sha"] == d and x["arm"] == arm]
        clear = [int(x["index"]) for x in refs if x["source_sha"] == d]
        assert [int(x["index"]) for x in group] == arg_prefix.select(clear, arm)
        valid = [x for x in group if not x["issues"]]
        assert int(r["passed"]) == len(valid)
        best = max(valid, key=lambda x: float(x["score"]))
        assert [x for x in group if x["winner"] == "1"] == [best]
        assert best["staged_sha"] == r["staged_sha"]


def test_unseen_requires_same_source_and_index():
    a = dict(source_sha="s", index="1", staged_sha="h", issues="")
    assert list(arg_pool_audit.unseen([a, a], [a])) == []
    assert len(list(arg_pool_audit.unseen([a, a], []))) == 1
    assert not list(arg_pool_audit.unseen([dict(a, issues="images")], []))
    with pytest.raises(ValueError):
        list(arg_pool_audit.unseen([dict(a, index="2")], [a]))


def test_supplementary_readbacks(tmp_path):
    for arm, source, n in (("prefix", "prefix-attempts", 22), ("branch", "branch-extra", 31)):
        plan = json.loads((DOC / f"arg-pool-{arm}-plan-2026-12-22.json").read_bytes())
        assert plan["code"] == arg_prefix.sha(Path(arg_pool_audit.__file__).read_bytes())
        assert plan["source"] == arg_prefix.sha((DOC / f"arg-{source}-2026-12-22.csv").read_bytes())
        tasks = list(
            arg_pool_audit.unseen(
                arg_pool_report.read(source), arg_prefix.archive.read("shortlist-all")
            )
        )
        assert len(tasks) == n
        path = tmp_path / arm
        arg_prefix.archive.write(path, tasks)
        assert arg_prefix.sha(path.read_bytes()) == plan["tasks"]
        actual = arg_pool_report.read(f"pool-{arm}")
        assert list(map(arg_pool_report.key, actual)) == list(map(arg_pool_report.key, tasks))
    results = list(arg_pool_report.reconcile())
    for name, records in (
        ("results", results),
        ("summary", list(arg_pool_report.summarize(results))),
    ):
        assert [{k: str(v) for k, v in r.items()} for r in records] == arg_pool_report.read(
            f"pool-{name}"
        )
