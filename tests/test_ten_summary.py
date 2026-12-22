import csv

import pytest
from scripts.ten_summary import DOC, summarize


def read(name):
    with (DOC / f"ten-{name}-2026-12-22.csv").open() as stream:
        return list(csv.DictReader(stream))


def test_grid_trace_and_tamper():
    rows = read("grid")
    assert len(list(summarize(rows))) == 4
    rows[-1]["trace"] = "changed"
    with pytest.raises(ValueError, match="drift"):
        list(summarize(rows))


def test_matching_pdbfixer_sources():
    rows = read("pdbfixer")
    assert len(rows) == 69
    assert rows[0]["round"] == "0"
    grid = {r["source_sha"] for r in read("grid")}
    repeats = [
        {r["source_sha"]: r["output_sha"] for r in rows if r["round"] == n} for n in ("1", "2")
    ]
    assert repeats[0] == repeats[1] and repeats[0].keys() == grid
    assert all(r["status"] == "pass" and r["extra"] == "0" for r in rows)
    assert sum(int(r["exhausted"]) for r in rows[1:]) == 2


def test_final_rounds_and_preliminary_trace_agree():
    rows = read("runs")
    assert len(rows) == 280
    traces = {r["source_sha"]: r["trace"] for r in rows}
    assert all(traces[r["source_sha"]] == r["trace"] for r in read("preliminary"))
    assert [{k: str(v) for k, v in r.items()} for r in summarize(rows)] == read("summary")
