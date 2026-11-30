"""Private scalar intrinsic problems/traces; synthetic geometry is not chemistry."""
from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations
from typing import Literal

from dvbfixer.domain.structure_identity import ExactAtomRef

from .contracts import Constraint, _identity, _number, _sha, _text, _tuple, digest_record
from .cycle_s1_contract import LEDGER_SHA256, PROFILE_SHA256, S1IntrinsicView, _constraints
from .cycle_s1_shape import Point2
from .cycle_topology_graph import (
    GraphBlock,
    PlaneEmbedding,
    enumerate_plane_embeddings,
    inventory_graph,
    verify_embedding,
)


class IntrinsicNumericalError(ValueError):
    """Declared numerical failure, not infeasible chemistry or a restart request."""


@dataclass(frozen=True)
class IntrinsicMetric:
    kind: Literal["bond", "angle"]
    atoms: tuple[int, ...]
    target: float

    def __post_init__(self) -> None:
        if (self.kind not in {"bond", "angle"} or type(self.atoms) is not tuple
                or len(self.atoms) != (2 if self.kind == "bond" else 3)
                or len(set(self.atoms)) != len(self.atoms) or any(type(i) is not int or not 0 <= i < 64 for i in self.atoms)
                or not _number(self.target) or (self.kind == "bond" and self.target <= .1)
                or (self.kind == "angle" and not 0 <= self.target <= 180)):
            raise ValueError("s1-intrinsic-indexed-metric")


@dataclass(frozen=True)
class IntrinsicProblem:
    origin_kind: Literal["synthetic-geometric-scalars", "source-bound-scalars"]
    origin_digest: str
    block: GraphBlock
    metrics: tuple[IntrinsicMetric, ...]
    identities: tuple[ExactAtomRef, ...]
    constraints: tuple[Constraint, ...]
    embeddings: tuple[PlaneEmbedding, ...]
    profile_sha256: str = PROFILE_SHA256
    ledger_sha256: str = LEDGER_SHA256

    def __post_init__(self) -> None:
        _sha(self.origin_digest)
        if (self.origin_kind not in {"synthetic-geometric-scalars", "source-bound-scalars"}
                or type(self.block) is not GraphBlock or not self.block.cyclic or len(self.block.nodes) > 16
                or self.profile_sha256 != PROFILE_SHA256 or self.ledger_sha256 != LEDGER_SHA256):
            raise ValueError("s1-intrinsic-kind-or-profile")
        _tuple(self.metrics, IntrinsicMetric, "S1 indexed metrics", maximum=512)
        _tuple(self.identities, ExactAtomRef, "S1 optional source identities", maximum=16)
        _tuple(self.embeddings, PlaneEmbedding, "S1 intrinsic candidates", maximum=16)
        _constraints(self.constraints)
        expected: list[tuple[str, tuple[int, ...]]] = [("bond", e) for e in self.block.edges]
        for c in self.block.nodes:
            adjacent = sorted(b if a == c else a for a, b in self.block.edges if c in {a, b})
            expected.extend(("angle", (a, c, b)) for a, b in combinations(adjacent, 2))
        if tuple((m.kind, m.atoms) for m in self.metrics) != tuple(expected) or not self.embeddings:
            raise ValueError("s1-intrinsic-complete-metrics-or-faces")
        if self.origin_kind == "synthetic-geometric-scalars":
            if self.identities or self.constraints or self.origin_digest != digest_record((self.block,self.metrics)):
                raise ValueError("s1-synthetic-geometric-input-is-not-source-chemistry")
        elif len(self.identities) != len(self.block.nodes) or self.identities != tuple(sorted(set(self.identities))):
            raise ValueError("s1-intrinsic-exact-source-identity-order")
        for a in self.identities:
            _identity(a)
        for q in self.constraints:
            if not set(q.atoms) <= set(self.identities) or q.minimum_volume is not None:
                raise ValueError("s1-intrinsic-internal-constraint-or-stereo")
        for e in self.embeddings:
            verify_embedding(self.block, e)

    @property
    def digest(self) -> str:
        return digest_record(self)


def geometric_intrinsic_problem(block: GraphBlock, metrics: tuple[IntrinsicMetric, ...]) -> IntrinsicProblem:
    """Explicit standalone scalar geometry authority; never a chemical source adapter."""
    if type(block) is not GraphBlock or inventory_graph(max(block.nodes)+1, block.edges).blocks != (block,):
        raise ValueError("s1-geometric-input-needs-one-biconnected-block")
    enumeration = enumerate_plane_embeddings(block)
    if enumeration.status != "plane-proof-only" or enumeration.candidate_count > 16:
        raise ValueError("s1-geometric-plane-proof-or-candidate-budget:"+enumeration.status)
    return IntrinsicProblem("synthetic-geometric-scalars", digest_record((block, metrics)),
                            block, metrics, (), (), enumeration.embeddings)


def source_intrinsic_problem(view: S1IntrinsicView) -> IntrinsicProblem:
    """External caller must audit the source admission first. No source observations."""
    if type(view) is not S1IntrinsicView:
        raise ValueError("s1-typed-source-scalar-view-required")
    view.__post_init__()
    ids = tuple(a.identity for a in view.atoms)
    indices = dict(zip(ids, view.block.nodes, strict=True))
    metrics = tuple(IntrinsicMetric(m.kind, tuple(indices[a] for a in m.atoms), m.target) for m in view.metrics)
    return IntrinsicProblem("source-bound-scalars", digest_record(view), view.block, metrics, ids, view.constraints, view.embeddings)


def _points(points: tuple[Point2, ...]) -> None:
    if (type(points) is not tuple or len(points) > 16 or any(type(p) is not tuple or len(p) != 2
            or any(type(v) is not float or not _number(v) for v in p) for p in points)):
        raise ValueError("s1-intrinsic-finite-float-points")


@dataclass(frozen=True)
class IntrinsicSeed:
    boundary: tuple[Point2, ...]
    interior: tuple[Point2, ...]
    points: tuple[Point2, ...]
    linear_residual: float | None

    def __post_init__(self) -> None:
        for row in (self.boundary, self.interior, self.points):
            _points(row)
        if self.linear_residual is not None and (not _number(self.linear_residual) or self.linear_residual < 0):
            raise ValueError("s1-intrinsic-linear-residual")


@dataclass(frozen=True)
class IntrinsicAudit:
    findings: tuple[str, ...]
    residuals: tuple[float, ...]
    objective: float | None

    def __post_init__(self) -> None:
        _tuple(self.findings, str, "S1 intrinsic findings", maximum=1024)
        _tuple(self.residuals, float, "S1 intrinsic audited residuals", maximum=65536)
        if (self.findings != tuple(sorted(set(self.findings))) or any(not _number(v) for v in self.residuals)
                or self.objective is not None and (not _number(self.objective) or self.objective < 0)):
            raise ValueError("s1-intrinsic-audit-shape")

    @property
    def passed(self) -> bool:
        return not self.findings


@dataclass(frozen=True)
class IntrinsicBranch:
    candidate: int
    orientation: Literal[1, -1]
    status: Literal["unsupported-face", "unavailable", "seed-refused", "numerical-failed", "coordinates-returned", "aborted"]
    reason: str
    seed: IntrinsicSeed | None
    solver_calls: int
    success: bool | None
    solver_status: int | None
    solver_message: str
    nfev: int | None
    njev: int | None
    nit: int | None
    returned_x: tuple[float, ...] | None
    raw: tuple[Point2, ...]
    rounded: tuple[Point2, ...]
    initial_audit: IntrinsicAudit | None
    raw_audit: IntrinsicAudit | None
    rounded_audit: IntrinsicAudit | None
    final_inequalities: tuple[float, ...] | None
    objective_calls: int
    inequality_calls: int
    external_audits: int
    last_kind: Literal["objective", "inequality"] | None
    last_x: tuple[float, ...] | None
    last_values: tuple[float, ...] | None

    def __post_init__(self) -> None:
        if (type(self.candidate) is not int or not 0 <= self.candidate < 16
                or type(self.orientation) is not int or self.orientation not in {1, -1}
                or self.status not in {"unsupported-face", "unavailable", "seed-refused", "numerical-failed", "coordinates-returned", "aborted"}
                or type(self.solver_calls) is not int or self.solver_calls not in {0, 1}
                or any(type(i) is not int or i < 0 for i in (self.objective_calls, self.inequality_calls, self.external_audits))
                or self.objective_calls+self.inequality_calls > 100001 or self.external_audits > 3
                or self.success is not None and type(self.success) is not bool
                or any(i is not None and (type(i) is not int or i < 0) for i in (self.solver_status, self.nfev, self.njev, self.nit))):
            raise ValueError("s1-intrinsic-branch-status-or-counters")
        _text(self.reason, "intrinsic branch reason")
        _text(self.solver_message, "intrinsic solver message", empty=True)
        _points(self.raw)
        _points(self.rounded)
        for values, maximum in ((self.returned_x, 29), (self.last_x, 29), (self.last_values, 65536), (self.final_inequalities, 65536)):
            if values is not None:
                _tuple(values, float, "S1 intrinsic float vector", maximum=maximum)
                if any(not _number(v) for v in values):
                    raise ValueError("s1-intrinsic-nonfinite-vector")
        if (self.last_x is None) != (self.last_values is None) or (self.last_x is None) != (self.last_kind is None):
            raise ValueError("s1-intrinsic-last-finite-binding")
        if self.success is not None and (self.solver_status is None or self.success != (self.solver_status == 0)):
            raise ValueError("s1-intrinsic-SLSQP-success-status-binding")

    @property
    def intrinsic_passed(self) -> bool:
        return (self.status == "coordinates-returned" and self.success is True and self.raw_audit is not None
                and self.raw_audit.passed and self.rounded_audit is not None and self.rounded_audit.passed)


@dataclass(frozen=True)
class IntrinsicResult:
    problem: IntrinsicProblem
    environment: tuple[tuple[str, str], ...]
    branches: tuple[IntrinsicBranch, ...]
    aborted_reason: str | None = None
    revision: Literal["cycle-s1-intrinsic-v1-private"] = "cycle-s1-intrinsic-v1-private"

    def __post_init__(self) -> None:
        if type(self.problem) is not IntrinsicProblem or self.revision != "cycle-s1-intrinsic-v1-private":
            raise ValueError("s1-intrinsic-result-problem-or-revision")
        _tuple(self.environment, tuple, "S1 intrinsic runtime", maximum=16)
        _tuple(self.branches, IntrinsicBranch, "S1 intrinsic branches", maximum=32)
        expected = tuple((i, s) for i in range(len(self.problem.embeddings)) for s in (1, -1))
        actual = tuple((b.candidate, b.orientation) for b in self.branches)
        if (actual != expected[:len(actual)] or self.aborted_reason is None
                and (actual != expected or any(b.status == "aborted" for b in self.branches))):
            raise ValueError("s1-intrinsic-complete-prefix-denominator")
        from .cycle_solve_plan import record_bytes
        from .research_decode import parse_research_json
        parse_research_json(record_bytes(self))

    @property
    def geometry_approved(self) -> Literal[False]:
        return False

    @property
    def H_parent_approved(self) -> Literal[False]:
        return False

    @property
    def production_enabled(self) -> Literal[False]:
        return False

    @property
    def md_ready(self) -> Literal[False]:
        return False
