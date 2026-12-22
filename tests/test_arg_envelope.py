import csv
from fractions import Fraction as F
from pathlib import Path

import pytest
from scripts import arg_angle_scale, arg_crystal_weight, arg_dominance
from scripts import arg_envelope as env

DOC = Path("docs/research")


def test_isolated_winner_and_coincident_lines():
    lines = [(F(0), F(0)), (F(-2), F(1)), (F(2), F(-1)), (F(0), F(0))]
    assert env.span(lines, 0) == (F(1, 2), F(1, 2), 1, 1)
    assert env.span(lines, 3) is None
    for x in (0, F(1, 3), F(1, 2), F(2, 3), 1):
        winners = [i for i in range(4) if env.contains(env.span(lines, i), x)]
        assert winners == [max(range(4), key=lambda i: lines[i][0] * x + lines[i][1])]


@pytest.mark.parametrize(
    "name,pin",
    [
        ("envelope", "111900ad13397e55f49105fa4bbec27b41957e5c21be4a662716511d29b3f0e8"),
        ("crystal-weight", "c48225568218fe1edd8c30056f31b69cd2cf77fa92900b33bc525330a406c5ae"),
        ("angle-scale", "560d91dfe123c945e094b6df6e74d315e96543bcfb673cdfed6842fccb00aed6"),
    ],
)
def test_replay(name, pin, tmp_path):
    def data(stem, suffix="csv"):
        return (DOC / f"arg-{name}-{stem}-2026-12-22.{suffix}").read_bytes()

    (tmp_path / "plan.json").write_bytes(data("plan", "json"))
    if name == "angle-scale":
        (tmp_path / "choices.csv").write_bytes(data("choices"))
        arg_angle_scale.evaluate(tmp_path, pin)
        assert (tmp_path / "summary.json").read_bytes() == data("summary", "json")
    else:
        generate, evaluate = (
            (env.ranges, env.evaluate)
            if name == "envelope"
            else (arg_crystal_weight.partition, arg_crystal_weight.report)
        )
        env.archive.write(tmp_path / "choices.csv", list(generate()))
        assert env.archive.seal(tmp_path) == pin
        rows = csv.DictReader(data("choices").decode().splitlines())
        env.archive.write(tmp_path / "results.csv", list(evaluate(rows)))
    assert (tmp_path / "results.csv").read_bytes() == data("results")


def test_upper_bound(tmp_path):
    rows = list(arg_dominance.certificates())
    env.archive.write(tmp_path / "proof.csv", rows)
    assert (tmp_path / "proof.csv").read_bytes() == (
        DOC / "arg-dominance-2026-12-22.csv"
    ).read_bytes()
    base = [r for r in rows if r["arm"] == "control"]
    available = {r["source_sha"] for r in base}
    possible = {r["source_sha"] for r in base if not r["blocker"]}
    selected = {r["source_sha"] for r in base if r["selected"]}
    assert len(available) == 15 and len(selected) == 12
    assert possible == selected
    assert all(
        r["contact_gap"] == "0" and float(r["radial_gap"]) > 0 and float(r["steric_gap"]) > 0
        for r in base
        if r["blocker"]
    )
