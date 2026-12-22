import csv
import json
from pathlib import Path

import numpy as np
import pytest
from scripts import arg_curvature as curve
from scripts import arg_periodic as periodic
from scripts import arg_soft_readback as soft


def data(name, ext="csv"):
    return Path(f"docs/research/arg-{name}-2026-12-22.{ext}").read_bytes()


def read(name):
    return list(csv.DictReader(data(name).decode().splitlines()))


def test_threefold_penalty():
    assert periodic.penalty([-60, 60, 180, -180]) == pytest.approx(0)
    assert periodic.penalty([0, 120, 240, -120]) == pytest.approx(8)
    for bad in ([1, 2], [1, 2, 3, np.nan]):
        with pytest.raises(ValueError):
            periodic.penalty(bad)


def test_replay_periodic(tmp_path):
    (tmp_path / "plan.json").write_bytes(data("periodic-plan", "json"))
    (tmp_path / "choices.csv").write_bytes(data("periodic-choices"))
    periodic.report(tmp_path, "65baff06c8e01fb542d66b18966e1ddf278b8b2212e9ea105dfa59db68ce5113")
    assert (tmp_path / "results.csv").read_bytes() == data("periodic-results")
    rows = read("periodic-choices")
    for d in {r["source_sha"] for r in rows}:
        group = [r for r in rows if r["source_sha"] == d]
        before = [r.copy() for r in group]
        periodic.score(group)
        for r, b in zip(group, before, strict=True):
            assert float(b["alone"]) == pytest.approx(r["alone"], abs=1e-12)
            for arm in periodic.ARMS:
                assert r["pick_" + arm] == int(b["pick_" + arm])
    by_index = {(r["source_sha"], r["index"]): r for r in rows}
    blocked = [r for r in read("dominance") if r["arm"] == "control" and r["blocker"]]
    assert len(blocked) == 3
    for r in blocked:
        d = r["source_sha"]
        assert float(by_index[d, r["blocker"]]["alone"]) > float(by_index[d, r["index"]]["alone"])


def test_quadratic_gradient_and_original_score(monkeypatch):
    def objective(*args):
        return "transform", "score", lambda x: (0.0, np.zeros_like(x))

    monkeypatch.setattr(curve.ten_kernel, "objective", objective)
    monkeypatch.setattr(curve.ten_combined, "build", lambda fn: fn())
    x = np.linspace(-0.2, 0.2, 10)
    for k in curve.ARMS.values():
        transform, score, fun = curve.build(k)
        assert (transform, score) == ("transform", "score")
        val, g = fun(x)
        assert val == pytest.approx(k * sum(x[:4] ** 2))
        numeric = [(fun(x + h)[0] - fun(x - h)[0]) / 2e-6 for h in np.eye(10) * 1e-6]
        np.testing.assert_allclose(g, numeric, atol=1e-9)
        assert not g[4:].any()


def test_live_archive_seals():
    assert curve.sha(data("curvature-plan", "json") + data("curvature-choices")) == soft.PIN
    assert curve.plan() == json.loads(data("curvature-plan", "json"))
    payload = b"".join(
        data("periodic-fit-" + n, e)
        for n, e in (
            ("protocol", "json"),
            ("checks", "json"),
            ("attempts", "csv"),
            ("choices", "csv"),
        )
    )
    assert curve.sha(payload) == json.loads(data("periodic-fit-seal", "json"))
    ref = {
        (r["source_sha"], r["position"]): r
        for r in read("periodic-fit-attempts")
        if r["arm"] == "control"
    }
    assert len(ref) == 340
    trials = read("curvature-choices")
    assert len(trials) == 1020
    for r in trials:
        other = ref[r["source_sha"], r["position"]]
        assert all(r[k] == other[k] for k in ("index", "start_sha"))
        if r["arm"] == "control":
            assert all(r[k] == other[k] for k in ("staged_sha", "issues", "score", "winner"))
    for r in read("curvature-results"):
        group = [a for a in trials if a["source_sha"] == r["source_sha"] and a["arm"] == r["arm"]]
        valid = [a for a in group if not a["issues"]]
        assert int(r["passing"]) == len(valid)
        assert max(valid, key=lambda a: float(a["score"]))["staged_sha"] == r["staged_sha"]


def test_soft_readback():
    from scripts.ccd_pairs import broad, hit, quality

    rows = read("curvature-soft-readback")
    winners = {r["source_sha"]: r for r in read("curvature-results") if r["arm"] == "soft"}
    assert len(rows) == len(winners) == 34
    for r in rows:
        winner = winners.pop(r["source_sha"])
        assert all(winner[k] == r[k] for k in ("case", "index", "staged_sha"))
        assert all(r[k] == "True" for k in ("observed", "observed_edges", "full_edges"))
        for k in ("sym", "exact"):
            assert float(r[k + "_rmsd"]) == pytest.approx(float(winner[k]), abs=1e-8)
    assert [sum(map(fn, rows)) for fn in (broad, quality, hit)] == [34, 32, 14]
