"""Invocation-local, monotonic stage timings. Never record arguments or paths."""

from __future__ import annotations

import json
import os
import sys
from collections.abc import Iterator
from contextlib import contextmanager
from contextvars import ContextVar
from dataclasses import dataclass, field
from pathlib import Path
from time import perf_counter_ns


@dataclass
class _Stage:
    calls: int = 0
    inclusive_ns: int = 0
    self_ns: int = 0


@dataclass
class _Recorder:
    stages: dict[str, _Stage] = field(default_factory=dict)
    children: list[int] = field(default_factory=list)


_active: ContextVar[_Recorder | None] = ContextVar("timings", default=None)


@contextmanager
def stage(name: str) -> Iterator[None]:
    """Measure synchronous work, subtracting nested stages from self time."""
    recorder = _active.get()
    if recorder is None:
        yield
        return
    row = recorder.stages.setdefault(name, _Stage())
    recorder.children.append(0)
    start = perf_counter_ns()
    try:
        yield
    finally:
        elapsed = perf_counter_ns() - start
        row.calls += 1
        row.inclusive_ns += elapsed
        row.self_ns += elapsed - recorder.children.pop()
        if recorder.children:
            recorder.children[-1] += elapsed


def _monitor(total: float, rows: list[dict[str, object]]) -> None:
    from dvbfixer.job_progress import job_progress_descriptor

    fd = job_progress_descriptor()
    if fd is None:
        return
    top = [{"name": r["name"], "seconds": r["self_seconds"], "calls": r["calls"]}
           for r in rows[:8]]
    frame = {"version": 1, "timings": {"total": total, "stages": top}}
    data = (json.dumps(frame, separators=(",", ":")) + "\n").encode("ascii")
    if len(data) <= 1024:
        try:
            os.set_blocking(fd, False)
            os.write(fd, data)
        except (OSError, ValueError, OverflowError):
            pass


@contextmanager
def measure(command: str, display: bool, output: str | None) -> Iterator[None]:
    monitor = os.environ.get("DVBFIXER_JOB_TIMINGS") == "1"
    if not (display or output or monitor):
        yield
        return
    path = Path(output).absolute() if output is not None else None
    if path and (path.exists() or not path.parent.is_dir()):
        raise SystemExit("--timings-json requires a new file in an existing directory")
    recorder = _Recorder()
    token = _active.set(recorder)
    try:
        with stage("command"):
            yield
    finally:
        _active.reset(token)
        total = recorder.stages["command"].inclusive_ns / 1e9
        rows: list[dict[str, object]] = [
            {"name": name, "calls": row.calls, "self_seconds": row.self_ns / 1e9,
             "inclusive_seconds": row.inclusive_ns / 1e9}
            for name, row in sorted(recorder.stages.items(), key=lambda item: -item[1].self_ns)
        ]
        if display:
            print(f"\nTimings: {command} · {total:.3f} s total", file=sys.stderr)
            print(f"{'Stage':36} {'Calls':>6} {'Self (s)':>11} {'Incl. (s)':>11}", file=sys.stderr)
            for row in rows:
                print(f"{row['name']:36} {row['calls']:6} {row['self_seconds']:11.4f} "
                      f"{row['inclusive_seconds']:11.4f}", file=sys.stderr)
        if monitor:
            _monitor(total, rows)
        if path:
            report = {"version": 1, "command": command, "total_seconds": total, "stages": rows}
            try:
                with path.open("x", encoding="utf-8") as stream:
                    json.dump(report, stream, indent=2)
                    stream.write("\n")
            except OSError as exc:
                print(f"WARNING: could not write timing report: {exc}", file=sys.stderr)
