import json
from pathlib import Path

import pytest
from scripts import arg_split_fit as fit
from scripts import arg_split_readback as audit
from scripts import arg_split_replay as replay
from scripts import arg_split_report as report
from scripts.arg_loss import load


def stored(name, ext="csv"):
    return Path(f"docs/research/arg-split-{name}-2026-12-22.{ext}").read_bytes()


def test_frozen_inputs():
    plan = stored("fit-plan", "json")
    assert json.loads(plan) == fit.plan()
    assert (
        fit.sha(plan + stored("fit-choices")) == json.loads(stored("fit-summary", "json"))["seal"]
    )
    downstream = json.loads(stored("audit-plan", "json"))
    assert downstream["script"] == fit.sha(Path(audit.__file__).read_bytes())
    assert downstream["table"] == replay.PIN == fit.sha(stored("fit-choices"))
    assert (
        fit.sha(stored("readbacks"))
        == "26c1054a280274dc0adab09de04d3d85ebfb6ee75fb6e600720d4549480e876d"
    )
    assert (
        fit.sha(stored("replay-plan", "json") + stored("replay-choices"))
        == "7d2b6106d3346cf3f63a76ce0ee095f4889df589988d3cd294b25a111aa36d26"
    )
    assert json.loads(stored("replay-plan", "json"))["script"] == fit.sha(
        Path(replay.__file__).read_bytes()
    )


def test_same_start():
    rows = load("arg-split-fit-choices")
    original = list(audit.select(rows, "control"))
    proximal = {(r["source_sha"], r["index"]): r for r in rows if r["arm"] == "proximal"}
    for b, x in zip(original, load("arg-split-replay-choices"), strict=True):
        p = proximal[b["source_sha"], b["index"]]
        attempt = dict(start_sha=x["start_sha"], output_sha=x["extra_sha"], issues=[])
        assert not x["rejected"]
        assert audit.key(replay.decide(b, p, attempt)) == audit.key(x)
        refused = dict(p, issues="images")
        assert replay.decide(b, refused, dict(attempt, issues=["images"])) is b
        with pytest.raises(ValueError, match="unmatched"):
            replay.decide(b, dict(p, index="other"), attempt)


def test_reconcile():
    rows = list(report.results())
    for name, records in [("results", rows), ("summary", list(report.summary(rows)))]:
        assert [{k: str(v) for k, v in r.items()} for r in records] == load("arg-split-" + name)
    heavy = {(r["source_sha"], r["arm"]): r for r in load("arg-split-fit-results")}
    for r in rows:
        if r["arm"] in fit.ARMS:
            w = heavy.pop((r["source_sha"], r["arm"]))
            assert audit.key(w) == audit.key(r)
            for k in ("sym", "exact"):
                assert float(w[k]) == pytest.approx(float(r[k]), abs=1e-8)
    assert not heavy


def test_crossed_contacts():
    winners = {(r["arm"], r["source_sha"]): r for r in load("arg-split-results")}
    for name in ("proximal", "distal", "fixed"):
        rows = load(f"arg-split-cross-{name}")
        assert len(rows) == len({r["source_sha"] for r in rows}) == 34
        for r in rows:
            assert r["variant"] == name
            assert r["control"] == winners["control", r["source_sha"]]["wide"]
            assert r["original"] == winners[name, r["source_sha"]]["wide"]
