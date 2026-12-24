from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from dvbfixer import timings
from dvbfixer.batch import extract_batch_options


def test_timing_options_do_not_consume_command_profiles() -> None:
    options, rest = extract_batch_options(
        ["--profile", "standard", "--timings-json=a.json", "--timings", "--", "--timings"]
    )
    assert options.timings and options.timings_json == "a.json"
    assert rest == ["--profile", "standard", "--", "--timings"]


def test_nested_timing_counts_on_failure(tmp_path, monkeypatch, capsys):
    ticks = iter(range(8))
    monkeypatch.setattr(timings, "perf_counter_ns", lambda: next(ticks) * 10**9)
    target = tmp_path / "report.json"
    with pytest.raises(SystemExit) as exc, timings.measure("model", True, str(target)):
        with timings.stage("build"):
            for _ in range(2):
                with timings.stage("loop"):
                    pass
            raise SystemExit(7)
    assert exc.value.code == 7
    data = json.loads(target.read_text())
    assert data["total_seconds"] == 7
    rows = {row["name"]: row for row in data["stages"]}
    assert rows["build"]["inclusive_seconds"] == 5
    assert rows["build"]["self_seconds"] == 3
    assert rows["loop"]["calls"] == 2
    assert sum(row["self_seconds"] for row in rows.values()) == 7
    captured = capsys.readouterr()
    assert not captured.out and "Timings: model" in captured.err
    with timings.stage("inactive"):
        pass  # no clock read after reset
    with pytest.raises(SystemExit, match="new file"), timings.measure("other", False, str(target)):
        pytest.fail("must reject existing report before calling the command")
    assert json.loads(target.read_text()) == data


def test_cli_timing_pipe_and_json_keep_stdout_clean(tmp_path: Path) -> None:
    source = tmp_path / "private-name.pdb"
    source.write_text("END\n")
    report = tmp_path / "timings.json"
    read_fd, write_fd = os.pipe()
    try:
        with os.fdopen(write_fd, "wb") as writer:
            result = subprocess.run(
                [sys.executable, "-m", "dvbfixer.cli", "rename", str(source),
                 "--timings-json", str(report), "--timings"],
                cwd=tmp_path, capture_output=True, text=True, check=True,
                pass_fds=(writer.fileno(),),
                env={**os.environ, "PYTHONPATH": str(Path(__file__).resolve().parents[1] / "src"),
                     "DVBFIXER_JOB_PROGRESS_FD": str(write_fd), "DVBFIXER_JOB_TIMINGS": "1"},
            )
        frame = json.loads(os.read(read_fd, 1024))
    finally:
        os.close(read_fd)
    assert "Timings: rename" in result.stderr and "Timings:" not in result.stdout
    assert source.name not in report.read_text()
    data = json.loads(report.read_text())
    assert frame["timings"]["total"] == data["total_seconds"]
    assert {row["name"] for row in frame["timings"]["stages"]} == {"command", "import", "execute"}
