"""Reproduce shortlist comparisons using only published tables."""

import csv

import pytest
from scripts.ccd_pairs import DOC
from scripts.shortlist_report import ARMS, reconcile, summarize


def rows(table):
    with (DOC / f"shortlist-{table}-2026-12-22.csv").open() as stream:
        return list(csv.DictReader(stream))


def test_shortlist_totals_from_staged_digests():
    arms = (*ARMS, "prior")
    attempts = rows("attempts") + rows("prior-attempts")
    winners = rows("winners") + rows("prior-winners")
    paired = list(reconcile(attempts, winners, rows("all"), arms))
    expected = rows("summary")
    assert [{k: str(v) for k, v in row.items()} for row in summarize(paired, arms)] == expected
    heavy = {(r["source_sha"], r["arm"]): r for r in rows("heavy")}
    for r in paired:
        if r["arm"] == "prior":
            continue
        ref = heavy[r["source_sha"], r["arm"]]
        assert r["index"] == ref["index"]
        assert abs(float(r["sym_rmsd"]) - float(ref["sym"])) < 1e-8
        assert r["any_near"] == (ref["available"] == "True")


def test_cpu_rotation_does_not_change_heavy_hit_definition():
    for name in ("water", "protected", "stress-turn"):
        for r in rows(name):
            if r["status"] != "turned":
                assert all(
                    r[k + "0"] == r[k + "1"] for k in ("broad", "quality", "sym_hit", "exact_hit")
                )
            else:
                assert float(r["gap0"]) <= 0 and float(r["gap1"]) > 0.1
                assert r["water"]
            if r["quality0"] == r["quality1"]:
                assert r["sym_hit0"] == r["sym_hit1"]
                assert r["exact_hit0"] == r["exact_hit1"]


def test_reject_corrupt_readback_or_score():
    attempts = rows("attempts")
    winners = rows("winners")
    audit = rows("all")
    with pytest.raises(ValueError, match="unmatched readback"):
        list(reconcile(attempts, winners, audit[:-1]))
    next(a for a in attempts if not a["issues"])["score"] = "nan"
    with pytest.raises(ValueError, match="invalid score"):
        list(reconcile(attempts, winners, audit))


def test_cost_uses_identical_mask_schedule_and_frozen_winners():
    winners = {(r["arm"], r["source_sha"]): r for r in rows("winners")}
    timings = rows("cost")
    schedule = {}
    for method in ("five", "fifteen", "pdbfixer"):
        runs = [r for r in timings if r["method"] == method]
        assert len(runs) == 13 and all(r["match"] == "True" for r in runs)
        schedule[method] = [(r["round"], r["source_sha"]) for r in runs]
        for r in runs:
            if method != "pdbfixer":
                w = winners[method, r["source_sha"]]
                assert (r["winner"], r["output_sha"]) == (w["index"], w["staged_sha"])
    assert schedule["five"] == schedule["fifteen"] == schedule["pdbfixer"]
