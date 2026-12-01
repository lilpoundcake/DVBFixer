"""Private FT1 evidence and bounded, durable unit-run writes."""
from __future__ import annotations

import hashlib
import json
import math
import os
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import BinaryIO

from .cycle_ft1_contract import FT1AuditRecords, FT1PlacedPoint, FT1RadiusTrace
from .cycle_ft1_seed import FT1Limit
from .cycle_s1_intrinsic import IntrinsicTracker
from .cycle_s1_intrinsic_contract import IntrinsicBranch, IntrinsicProblem
from .cycle_s1_shape import Point2
from .cycle_solve_plan import record_bytes
from .measurement import angle_degrees

KIND = "private-FT1-synthetic-intrinsic-unit-v1"
CONTACT_KIND = "private-FT1-synthetic-intrinsic-contact-v2"
SOURCE_KIND = "private-FT1-source-intrinsic-contact-v2"
SOURCE_PROFILE_SHA256 = "542b2baf4e9c75e9de933d004b7ac5f34c61d0d383942b137761fa87ad0aa766"
CONTACT_PROFILE_SHA256 = "c71e8b54c1bc7329a7f5b45bf8803e510f63c63fae20de14b0015242878f03a8"
MAX_RUN = 256 * 1024**2
MAX_SIDECAR = 3 * 1024**2
MAX_LINE = 4096


@dataclass(frozen=True)
class FT1BranchEvidence:
    records: FT1AuditRecords
    local_faces: tuple[tuple[Point2, ...], ...]
    pregauge: tuple[FT1PlacedPoint, ...]
    gauged: tuple[Point2, ...]
    solver: IntrinsicBranch
    radius_calls: int
    checkpoints: int
    radius_diagnostics: tuple[tuple[int, float, float, int], ...]
    # Each junction row: endpoint, other shared endpoint, other two neighbours,
    # then A/B/E measured angles and their corresponding target angles (degrees).
    seed_junctions: tuple[tuple[float, ...], ...]
    final_junctions: tuple[tuple[float, ...], ...]


def radius_diagnostics(traces: tuple[FT1RadiusTrace, ...]) -> tuple[tuple[int, float, float, int], ...]:
    """Signed closure residual, final bracket width and stagnant rounds per solved face."""
    rows = []
    for trace in traces:
        if not trace.midpoints:
            continue
        lo, hi = trace.lower.radius, trace.upper.radius
        stagnant = 0
        for mid in trace.midpoints:
            stagnant += int(mid.radius in (lo, hi))
            if mid.total > math.tau:
                lo = mid.radius
            else:
                hi = mid.radius
        rows.append((trace.face, trace.midpoints[-1].total - math.tau, hi-lo, stagnant))
    return tuple(rows)


def junctions(problem: IntrinsicProblem, points: tuple[Point2, ...],
              shared: tuple[tuple[int, int], ...]) -> tuple[tuple[float, ...], ...]:
    if not points:
        return ()
    coords = {n: (x, y, 0.) for n, (x, y) in zip(problem.block.nodes, points, strict=True)}
    targets = {m.atoms: m.target for m in problem.metrics if m.kind == "angle"}
    rows = []
    for a, b in shared:
        for centre, other in ((a, b), (b, a)):
            neighbours = sorted(n for edge in problem.block.edges if centre in edge
                                for n in edge if n not in (centre, other))
            for i, first in enumerate(neighbours):
                for second in neighbours[i+1:]:
                    triples = [(min(x, y), centre, max(x, y)) for x, y in
                               ((first, other), (second, other), (first, second))]
                    angles = [angle_degrees(*(coords[n] for n in t)) for t in triples]
                    rows.append((float(centre), float(other), float(first), float(second),
                                 *angles, *(targets[t] for t in triples)))
    return tuple(rows)


def line_bytes(value: object) -> bytes:
    return (json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n").encode()


class OwnedRun:
    def __init__(self, path: Path) -> None:
        path.mkdir(exist_ok=False)
        self.path = path
        self.size = 0
        self.members: dict[str, str] = {}

    def reserve(self, size: int) -> None:
        if self.size + size > MAX_RUN:
            raise FT1Limit("ft1-owned-run-byte-budget")
        self.size += size

    def write(self, name: str, value: object) -> None:
        from .research_decode import parse_research_json
        data = record_bytes(value)
        parse_research_json(data)
        self.reserve(len(data))
        stage = self.path / (".stage-" + name)
        with stage.open("xb") as stream:
            stream.write(data)
            stream.flush()
            os.fsync(stream.fileno())
        os.link(stage, self.path / name)
        stage.unlink()
        fd = os.open(self.path, os.O_RDONLY)
        try:
            os.fsync(fd)
        finally:
            os.close(fd)
        self.members[name] = hashlib.sha256(data).hexdigest()


class MajorIterations:
    def __init__(self, run: OwnedRun, stream: BinaryIO, tracker: IntrinsicTracker) -> None:
        self.run, self.stream, self.tracker = run, stream, tracker
        self.calls = self.size = 0
        self.digest = hashlib.sha256()

    def callback(self, xk: Sequence[float]) -> None:
        self.calls += 1
        if self.calls > 600:
            raise FT1Limit("ft1-major-iteration-blocked-601")
        if len(xk) != 2 * len(self.tracker.problem.block.nodes) - 3 or not all(math.isfinite(x) for x in xk):
            raise ValueError("ft1-invalid-major-iterate")
        data = line_bytes(dict(index=self.calls - 1, x=[float(x) for x in xk],
                               objective_calls=self.tracker.objective_calls,
                               inequality_calls=self.tracker.inequality_calls,
                               last_finite_kind=self.tracker.last_kind))
        if len(data) > MAX_LINE or self.size + len(data) > MAX_SIDECAR:
            raise FT1Limit("ft1-major-iteration-byte-budget")
        self.run.reserve(len(data))
        self.stream.write(data)
        self.stream.flush()
        os.fsync(self.stream.fileno())
        self.size += len(data)
        self.digest.update(data)
