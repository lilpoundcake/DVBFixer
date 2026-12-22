import csv
import json
from pathlib import Path

import numpy as np
import pytest
from scripts import arg_medoid as trial
from scripts import arg_medoid_eval as report

DOC = Path("docs/research")
SEAL = "d376e2309fd9d255bd9aaa54bb830f5b0d98218984701d419f15044aa92d1e22"


def table(name):
    with (DOC / f"arg-medoid-{name}-2026-12-22.csv").open() as stream:
        return list(csv.DictReader(stream))


def test_symmetric_medoid_preserves_rank_on_ties():
    a = np.arange(18).reshape(6, 3)
    swapped = a[[0, 1, 2, 3, 5, 4]]
    np.testing.assert_equal(trial.choose([a, swapped], 3), (0, [0, 0]))
    assert trial.choose([a, a + 8, swapped + 2], 3)[0] == 2
    assert trial.choose([a], 5) == (0, [0])
    with pytest.raises(ValueError):
        trial.choose([], 3)
    with pytest.raises(ValueError):
        trial.choose([a, a * np.nan], 3)


def test_frozen_selection_and_replay():
    plan = (DOC / "arg-medoid-plan-2026-12-22.json").read_bytes()
    choices = (DOC / "arg-medoid-choices-2026-12-22.csv").read_bytes()
    assert trial.sha(plan + choices) == SEAL
    assert json.loads(plan)["code"] == trial.sha(Path(trial.__file__).read_bytes())
    results = list(report.evaluate(table("choices")))
    for rows, name in ((results, "results"), (report.summarize(results), "summary")):
        assert [{k: str(v) for k, v in r.items()} for r in rows] == table(name)
    with (DOC / "adaptive-fixed-2026-12-22.csv").open() as stream:
        controls = {r["source_sha"]: r for r in csv.DictReader(stream) if r["starts"] == "10"}
    for r in results:
        if r["k"] == 1:
            ref = controls.pop(r["source_sha"])
            assert all(str(r[k]) == ref[k] for k in ("index", "staged_sha", "full", "quality"))
    assert not controls


@pytest.mark.parametrize("key,value", [("rank", "2"), ("pick3", "1"), ("staged_sha", "")])
def test_reject_inconsistent_selection(key, value):
    rows = table("choices")
    rows[0][key] = value
    with pytest.raises((ValueError, KeyError)):
        list(report.evaluate(rows))
