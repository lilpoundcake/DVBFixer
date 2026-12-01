"""FT1 synthetic intrinsic initializer. The journal always owns the completed prefix."""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Literal

from .cycle_ft1_audit import audit_child_transport, audit_local_face_points, audit_radius_trace
from .cycle_ft1_contract import (
    FT1AuditRecords,
    FT1Face,
    FT1FamilyPlan,
    FT1PlacedPoint,
    FT1RadiusEvaluation,
    FT1RadiusTrace,
    FT1Transport,
)
from .cycle_s1_intrinsic_contract import IntrinsicProblem
from .cycle_s1_shape import Point2


class FT1Limit(RuntimeError):
    """Blocked work is counted but never evaluated or published as complete."""


@dataclass
class RadiusBudget:
    plan: int = 0
    label: int = 0
    face: int = 0

    def charge(self) -> None:
        self.plan += 1
        self.label += 1
        self.face += 1
        if self.face > 66 or self.label > 924 or self.plan > 29568:
            raise FT1Limit("ft1-radius-evaluation-budget")


@dataclass
class SeedJournal:
    radii: list[FT1RadiusTrace] = field(default_factory=list)
    pending: list[FT1RadiusEvaluation] = field(default_factory=list)
    local_faces: list[tuple[Point2, ...]] = field(default_factory=list)
    transports: list[FT1Transport] = field(default_factory=list)
    placed: dict[int, Point2] = field(default_factory=dict)
    gauged: tuple[Point2, ...] = ()

    def records(self, plan: FT1FamilyPlan, candidate: int, sign: Literal[1, -1]) -> FT1AuditRecords:
        return FT1AuditRecords(plan.digest, candidate, sign, tuple(self.radii), tuple(self.transports))


def _radius(face: FT1Face, journal: SeedJournal, budget: RadiusBudget) -> FT1RadiusEvaluation:
    def evaluate(radius: float) -> FT1RadiusEvaluation:
        budget.charge()
        arguments = tuple(length / (2 * radius) for length in face.lengths)
        if not all(0 < value <= 1 for value in arguments):
            raise ValueError("ft1-invalid-asin-argument")
        theta = tuple(2 * math.asin(value) for value in arguments)
        result = FT1RadiusEvaluation(radius, theta, math.fsum(theta))
        journal.pending.append(result)
        return result

    budget.face = 0
    lo, hi = face.lower_radius_bound, face.upper_radius_bound
    lower, upper = evaluate(lo), evaluate(hi)
    if lower.total > math.tau > upper.total:
        for _ in range(64):
            mid = evaluate(lo + (hi - lo) / 2)
            if mid.total > math.tau:
                lo = mid.radius
            else:
                hi = mid.radius
    trace = FT1RadiusTrace(face.index, lower, upper, tuple(journal.pending[2:]))
    journal.radii.append(trace)
    journal.pending.clear()
    if audit_radius_trace(face, trace) == "bracket-refused-no-points":
        raise ValueError("minor-arc-face-family-unsupported" if lower.total <= math.tau else "ft1-upper-bracket")
    return trace.midpoints[-1]


def _transport(face: FT1Face, points: tuple[Point2, ...], placed: dict[int, Point2]) -> FT1Transport:
    local = dict(zip(face.walk, points, strict=True))
    u, v = face.shared_dart
    dx, dy = local[v][0] - local[u][0], local[v][1] - local[u][1]
    px, py = placed[v][0] - placed[u][0], placed[v][1] - placed[u][1]
    length, placed_length = math.hypot(dx, dy), math.hypot(px, py)
    if not (0 < length < math.inf and 0 < placed_length < math.inf):
        raise ValueError("ft1-degenerate-shared-edge")
    dx, dy, px, py = dx / length, dy / length, px / placed_length, py / placed_length
    cosine, sine = dx * px + dy * py, dx * py - dy * px
    scale = placed_length / length
    result = {u: placed[u], v: placed[v]}
    for node in face.new_nodes:
        x, y = local[node][0] - local[u][0], local[node][1] - local[u][1]
        result[node] = (placed[u][0] + scale * (cosine*x - sine*y),
                        placed[u][1] + scale * (sine*x + cosine*y))
    return FT1Transport(face.index, tuple(FT1PlacedPoint(k, placed[k]) for k in sorted(placed)),
                        points, tuple(result[n] for n in face.walk), (cosine, -sine, sine, cosine), scale)


def initialize(problem: IntrinsicProblem, plan: FT1FamilyPlan, candidate: int, sign: Literal[1, -1],
               journal: SeedJournal, budget: RadiusBudget) -> None:
    """Called after checked runtime, authenticated plan and label admission."""
    if (problem.origin_kind != "synthetic-geometric-scalars" or plan.scalar_input_digest != problem.digest
            or type(candidate) is not int or not 0 <= candidate < len(plan.trees)
            or type(sign) is not int or sign not in (1, -1) or plan.trees[candidate].status != "tree-metadata-only"):
        raise ValueError("ft1-synthetic-unit-seed-admission")
    _initialize_tree(problem, plan, candidate, sign, journal, budget)


def _initialize_tree(problem: IntrinsicProblem, plan: FT1FamilyPlan, candidate: int, sign: Literal[1, -1],
                     journal: SeedJournal, budget: RadiusBudget) -> None:
    for face in plan.trees[candidate].faces:
        last = _radius(face, journal, budget)
        angles = (sign * math.fsum(last.theta[:i]) for i in range(len(face.walk)))
        points = tuple((last.radius * math.cos(angle), last.radius * math.sin(angle)) for angle in angles)
        journal.local_faces.append(points)
        audit_local_face_points(face, last, sign, points)
        if face.parent is None:
            journal.placed.update(zip(face.walk, points, strict=True))
        else:
            transform = _transport(face, points, journal.placed)
            journal.transports.append(transform)
            audit_child_transport(problem, plan, candidate, sign, transform)
            for node, point in zip(face.walk, transform.transformed_points, strict=True):
                if node in face.new_nodes:
                    journal.placed[node] = point

    placed = journal.placed
    for metric in problem.metrics:
        if metric.kind == "bond":
            u, v = metric.atoms
            if abs(math.dist(placed[u], placed[v]) - metric.target) > 1e-8 * max(1., metric.target):
                raise ValueError("ft1-assembled-edge-quality")
    embedding = problem.embeddings[candidate]
    a, b = embedding.faces[embedding.outer_face][:2]
    ax, ay = placed[a]
    dx, dy = placed[b][0] - ax, placed[b][1] - ay
    length = math.hypot(dx, dy)
    ux, uy = dx / length, dy / length
    gauged = {node: ((x-ax)*ux + (y-ay)*uy, (y-ay)*ux - (x-ax)*uy)
              for node, (x, y) in placed.items()}
    gauged[a], gauged[b] = (0., 0.), (length, 0.)
    journal.gauged = tuple(gauged[node] for node in problem.block.nodes)
