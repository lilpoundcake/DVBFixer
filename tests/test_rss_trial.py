import csv
import json
from pathlib import Path

import pytest
from scripts import rss_build, rss_trial


def test_extract_keeps_decorators_and_omits_driver():
    text = "import sys\n@cache\ndef cost(x):\n    return x\n\nrun()\n"
    assert rss_build.extract(text, ["cost"]) == "@cache\ndef cost(x):\n    return x\n"
    with pytest.raises(ValueError):
        rss_build.extract(text, ["absent"])
    with pytest.raises(ValueError):
        rss_build.extract(text + text, ["cost"])


def test_source_and_package_checks(tmp_path):
    generated = rss_build.build(tmp_path)
    reference = json.loads(Path("docs/research/rss-plan-2026-12-22.json").read_bytes())
    assert generated == reference["generated"]
    plan = {"generated": generated}
    rss_trial.check(tmp_path, plan)
    for path in (tmp_path / "rss_local").glob("*.py"):
        compile(path.read_text(), str(path), "exec")
    (tmp_path / "rss_local" / "light.py").write_text("changed")
    with pytest.raises(ValueError, match="package drift"):
        rss_trial.check(tmp_path, plan)


def read(name):
    with Path(f"docs/research/{name}-2026-12-22.csv").open() as stream:
        return list(csv.DictReader(stream))


def test_ten_batch_evidence():
    control = {r["source_sha"]: r for r in read("ten-runs") if r["arm"] == "combined"}
    for r in read("rss-batch"):
        ref = control.pop(r["source_sha"])
        assert r["points_exact"] == "81" and r["fits_exact"] == "10"
        assert (r["winner"], r["output_sha"]) == (ref["index"], ref["staged_sha"])
    assert not control


def test_narrow_trials_match_all_archived_fits():
    ref = [r for r in read("ten-runs") if r["arm"] == "combined" and r["rep"] == "1"]
    runs = read("rss-runs")
    stages = read("rss-trial")
    assert len(stages) == 4 and len({r["pid"] for r in stages}) == 4
    assert len(ref) == 35 and len(runs) == 140
    for stage in stages:
        if stage["arm"] == "narrow":
            assert stage["stats"] == stage["pdbfixer"] == "0"
        subset = [r for r in runs if (r["rep"], r["arm"]) == (stage["rep"], stage["arm"])]
        expected = ref if stage["rep"] == "1" else ref[:1] + ref[:0:-1]
        for i, (r, original) in enumerate(zip(subset, expected, strict=True)):
            assert int(r["position"]) == i
            assert all(r[k] == original[k] for k in ("source_sha", "trace", "index", "staged_sha"))


@pytest.mark.parametrize("name,n", [("rss-repeat", 136), ("rss-combined", 210)])
def test_search_repeats(name, n):
    refs = {r["source_sha"]: r for r in read("ten-runs")}
    rows = read(name)
    assert len(rows) == n
    for r in rows:
        assert all(r[k] == refs[r["source_sha"]][k] for k in ("trace", "index", "staged_sha"))
        if r["arm"] == "clear":
            assert r["entries"] == "0"
