"""Private S1 scalar/coverage contracts. No starts, transforms or solver inputs yet."""
from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations
from typing import Literal

from dvbfixer.domain.structure_identity import ComponentInstanceRef, ExactAtomRef

from .contracts import (
    Connection,
    Constraint,
    ConstraintKind,
    Observation,
    Unit,
    _identity,
    _sha,
    _tuple,
    digest_record,
)
from .cycle_contract import CycleMetric
from .cycle_topology_graph import GraphBlock, PlaneEmbedding, graph_edges, verify_embedding
from .cycle_topology_plan import TopologyAtom, TopologyBond

PROFILE_SHA256 = "9a879a171cd489e1a1ed1fcda78c1f4c2aac5f4cd41e4f6256a08e0ffd81e834"
LEDGER_SHA256 = "52d5040306af35b82bad789cd5c073eb7d2d0f548ff96953f6c99c6920b56375"
MAX_SCALARS = 65536


def _indices(values: tuple[int, ...], maximum: int) -> None:
    if (type(values) is not tuple or any(type(i) is not int or not 0 <= i < maximum for i in values)
            or values != tuple(sorted(set(values)))):
        raise ValueError("s1-exact-canonical-indices")


def constraint_sizes(q: Constraint) -> tuple[int, int]:
    """Residual/inequality scalar counts, not metric evaluation."""
    if q.kind == ConstraintKind.PLANARITY:
        return len(q.atoms)-3, 2*(len(q.atoms)-3)
    return 1, 1 if q.kind in {ConstraintKind.STEREO_FRAME, ConstraintKind.STEREO_LIGANDS} else 2


def _constraints(values: tuple[Constraint, ...]) -> None:
    _tuple(values, Constraint, "S1 scalar constraints", maximum=512)
    for q in values:
        if q.unit == Unit.NANOMETER or q.kind == ConstraintKind.TORSION:
            raise ValueError("s1-normalized-nonperiodic-constraints-required")
        if q.kind == ConstraintKind.PLANARITY:
            if q.lower not in {None, 0.} or q.upper is None or q.upper <= 0:
                raise ValueError("s1-unsupported-plane-bounds")
        elif q.kind not in {ConstraintKind.STEREO_FRAME, ConstraintKind.STEREO_LIGANDS}:
            if (q.lower is None or q.upper is None or q.upper <= q.lower
                    or q.kind != ConstraintKind.ANGLE and q.lower <= 0):
                raise ValueError("s1-positive-width-positive-bounds-required")


@dataclass(frozen=True)
class S1Binding:
    problem_digest: str
    topology_digest: str
    source_digest: str
    source_sha256: str
    observations_digest: str
    authority_digest: str
    constraints_digest: str
    context_digest: str
    profile_sha256: str = PROFILE_SHA256
    ledger_sha256: str = LEDGER_SHA256

    def __post_init__(self) -> None:
        for v in (self.problem_digest, self.topology_digest, self.source_digest, self.source_sha256,
                  self.observations_digest, self.authority_digest, self.constraints_digest, self.context_digest):
            _sha(v)
        if self.profile_sha256 != PROFILE_SHA256 or self.ledger_sha256 != LEDGER_SHA256:
            raise ValueError("s1-frozen-profile-binding")


@dataclass(frozen=True)
class S1IntrinsicView:
    binding: S1Binding
    block: GraphBlock
    atoms: tuple[TopologyAtom, ...]
    bonds: tuple[TopologyBond, ...]
    metrics: tuple[CycleMetric, ...]
    constraints: tuple[Constraint, ...]
    metric_indices: tuple[int, ...]
    constraint_indices: tuple[int, ...]
    embeddings: tuple[PlaneEmbedding, ...]

    def __post_init__(self) -> None:
        if type(self.binding) is not S1Binding or type(self.block) is not GraphBlock:
            raise ValueError("s1-typed-intrinsic-view")
        _tuple(self.atoms, TopologyAtom, "S1 ring atoms", maximum=16)
        _tuple(self.bonds, TopologyBond, "S1 ring bonds", maximum=128)
        _tuple(self.metrics, CycleMetric, "S1 ring metrics", maximum=512)
        _tuple(self.embeddings, PlaneEmbedding, "S1 face alternatives", maximum=16)
        _constraints(self.constraints)
        _indices(self.metric_indices, 512)
        _indices(self.constraint_indices, 512)
        identities = tuple(a.identity for a in self.atoms)
        if (len(self.atoms) != len(self.block.nodes) or not self.block.cyclic
                or identities != tuple(sorted(set(identities))) or not all(a.generated for a in self.atoms)
                or tuple(b.atoms for b in self.bonds) != self.block.edges
                or len(self.metric_indices) != len(self.metrics) or len(self.constraint_indices) != len(self.constraints)
                or not self.embeddings):
            raise ValueError("s1-intrinsic-graph-mask-or-coverage")
        known = set(identities)
        index = dict(zip(self.block.nodes, identities, strict=True))
        expected_metrics: list[tuple[str, tuple[ExactAtomRef, ...]]] = [("bond", (index[a], index[b])) for a, b in self.block.edges]
        for centre in self.block.nodes:
            neighbours = sorted(b if a == centre else a for a, b in self.block.edges if centre in {a, b})
            expected_metrics.extend(("angle", (index[a], index[centre], index[b])) for a, b in combinations(neighbours, 2))
        if tuple((m.kind, m.atoms) for m in self.metrics) != tuple(expected_metrics):
            raise ValueError("s1-complete-internal-bond-angle-coverage")
        for m in self.metrics:
            if not set(m.atoms) <= known or m.tolerance != (0.1 if m.kind == "bond" else 12.):
                raise ValueError("s1-internal-metric-identity-or-tolerance")
            if m.kind == "bond" and m.target <= .1:
                raise ValueError("s1-positive-intrinsic-gauge-bound")
        for q in self.constraints:
            if not set(q.atoms) <= known or q.kind in {ConstraintKind.STEREO_FRAME, ConstraintKind.STEREO_LIGANDS}:
                raise ValueError("s1-internal-stereo-or-foreign-constraint")
        for embedding in self.embeddings:
            verify_embedding(self.block, embedding)


@dataclass(frozen=True)
class S1CoverageTerm:
    kind: Literal["metric", "constraint", "separation"]
    index: int
    intrinsic: bool
    placement: Literal["fixed-only", "rigid-constant", "source-dependent"]
    residual_count: int
    inequality_count: int

    def __post_init__(self) -> None:
        if (self.kind not in {"metric", "constraint", "separation"}
                or type(self.index) is not int or not 0 <= self.index < MAX_SCALARS
                or type(self.intrinsic) is not bool
                or self.placement not in {"fixed-only", "rigid-constant", "source-dependent"}
                or any(type(i) is not int or not 1 <= i <= 122 for i in (self.residual_count, self.inequality_count))):
            raise ValueError("s1-scalar-coverage-term")


@dataclass(frozen=True)
class S1SourceContext:
    """Known observations only. NOT SourcePlacementView: no accepted intrinsic body."""

    binding: S1Binding
    atoms: tuple[TopologyAtom, ...]
    bonds: tuple[TopologyBond, ...]
    observations: tuple[Observation, ...]
    generated: tuple[ExactAtomRef, ...]
    anchors: tuple[ExactAtomRef, ExactAtomRef, ExactAtomRef]
    metrics: tuple[CycleMetric, ...]
    constraints: tuple[Constraint, ...]
    connections: tuple[Connection, ...]
    unassessed_context: tuple[ComponentInstanceRef, ...]
    point_order: tuple[ExactAtomRef, ...]
    separation_pairs: tuple[tuple[int, int], ...]
    coverage: tuple[S1CoverageTerm, ...]

    def __post_init__(self) -> None:
        if type(self.binding) is not S1Binding:
            raise ValueError("s1-typed-source-binding")
        _tuple(self.atoms, TopologyAtom, "S1 target atoms", maximum=64)
        _tuple(self.bonds, TopologyBond, "S1 target bonds", maximum=128)
        _tuple(self.observations, Observation, "S1 known context")
        _tuple(self.generated, ExactAtomRef, "S1 generated identities", maximum=16)
        _tuple(self.anchors, ExactAtomRef, "S1 frame anchors", maximum=3)
        _tuple(self.metrics, CycleMetric, "S1 source metrics", maximum=512)
        _tuple(self.connections, Connection, "S1 declared source links")
        _tuple(self.unassessed_context, ComponentInstanceRef, "S1 unassessed context", maximum=4096)
        _tuple(self.point_order, ExactAtomRef, "S1 canonical point order", maximum=100000)
        _tuple(self.separation_pairs, tuple, "S1 full context pairs", maximum=MAX_SCALARS)
        _tuple(self.coverage, S1CoverageTerm, "S1 scalar coverage", maximum=MAX_SCALARS)
        _constraints(self.constraints)
        for a in (*self.generated, *self.anchors, *self.point_order):
            _identity(a)
        observed = tuple(o.identity for o in self.observations)
        target = tuple(a.identity for a in self.atoms)
        graph_edges(len(target), tuple(b.atoms for b in self.bonds))
        if (len(set(observed)) != len(observed) or set(observed) & set(self.generated)
                or not self.generated or self.generated != tuple(sorted(set(self.generated)))
                or target != tuple(sorted(set(target))) or not set(self.generated) <= set(target)
                or {a.identity for a in self.atoms if a.generated} != set(self.generated)
                or digest_record(self.observations) != self.binding.observations_digest
                or self.point_order != tuple(sorted(set(observed) | set(self.generated)))
                or len(self.anchors) != 3 or len(set(self.anchors)) != 3 or not set(self.anchors) <= set(observed)):
            raise ValueError("s1-observation-mask-frame-binding")
        pairs = self.separation_pairs
        if (pairs != tuple(sorted(set(pairs))) or any(len(p) != 2 or any(type(i) is not int for i in p)
                or not 0 <= p[0] < p[1] < len(self.point_order)
                or not {self.point_order[p[0]], self.point_order[p[1]]} & set(self.generated) for p in pairs)):
            raise ValueError("s1-canonical-context-pairs")
        expected = tuple((kind, i) for kind, size in (("metric", len(self.metrics)),
            ("constraint", len(self.constraints)), ("separation", len(pairs))) for i in range(size))
        if tuple((t.kind, t.index) for t in self.coverage) != expected:
            raise ValueError("s1-complete-ordered-scalar-coverage")
        if (sum(t.residual_count for t in self.coverage) > MAX_SCALARS
                or sum(t.inequality_count for t in self.coverage if t.placement == "source-dependent")+6*len(self.generated) > MAX_SCALARS):
            raise ValueError("s1-scalar-vector-budget")


@dataclass(frozen=True)
class S1Label:
    candidate_index: int
    orientation: Literal[1, -1]
    status: Literal["metadata-only", "unsupported-face"]
    intrinsic_residual_count: int
    intrinsic_inequality_count: int

    def __post_init__(self) -> None:
        if (type(self.candidate_index) is not int or not 0 <= self.candidate_index < 16
                or type(self.orientation) is not int or self.orientation not in {1, -1}
                or self.status not in {"metadata-only", "unsupported-face"}
                or any(type(v) is not int or not 0 <= v <= MAX_SCALARS
                       for v in (self.intrinsic_residual_count, self.intrinsic_inequality_count))):
            raise ValueError("s1-exact-label-or-vector-budget")


@dataclass(frozen=True)
class S1Admission:
    binding: S1Binding
    status: Literal["metadata-admitted", "unsupported-profile", "work-refused"]
    reasons: tuple[str, ...]
    candidate_count: int
    intrinsic: S1IntrinsicView | None = None
    context: S1SourceContext | None = None
    labels: tuple[S1Label, ...] = ()
    revision: Literal["cycle-s1-admission-v1-no-starts"] = "cycle-s1-admission-v1-no-starts"

    def __post_init__(self) -> None:
        if type(self.binding) is not S1Binding:
            raise ValueError("s1-typed-admission-binding")
        _tuple(self.reasons, str, "S1 admission reasons", maximum=32)
        _tuple(self.labels, S1Label, "S1 intrinsic labels", maximum=32)
        if (self.revision != "cycle-s1-admission-v1-no-starts"
                or self.status not in {"metadata-admitted", "unsupported-profile", "work-refused"}
                or type(self.candidate_count) is not int or self.candidate_count < 0
                or not self.reasons or self.reasons != tuple(sorted(set(self.reasons)))):
            raise ValueError("s1-admission-status-reason-count")
        if self.status == "metadata-admitted":
            if (type(self.intrinsic) is not S1IntrinsicView or type(self.context) is not S1SourceContext
                    or self.intrinsic.binding != self.binding or self.context.binding != self.binding
                    or self.candidate_count != len(self.intrinsic.embeddings)
                    or tuple((b.candidate_index, b.orientation) for b in self.labels)
                    != tuple((i, s) for i in range(self.candidate_count) for s in (1, -1))):
                raise ValueError("s1-admitted-view-label-binding")
        elif self.intrinsic is not None or self.context is not None or self.labels:
            raise ValueError("s1-refusal-has-usable-views")

    @property
    def digest(self) -> str:
        return digest_record(self)

    @property
    def placement_labels(self) -> tuple[tuple[int, int], ...]:
        return tuple((s, k) for s in (1, -1) for k in range(4))

    @property
    def coordinates_produced(self) -> Literal[False]:
        return False

    @property
    def constructor_approved(self) -> Literal[False]:
        return False

    @property
    def geometry_approved(self) -> Literal[False]:
        return False

    @property
    def md_ready(self) -> Literal[False]:
        return False

    @property
    def production_enabled(self) -> Literal[False]:
        return False

    @property
    def H_parent_approved(self) -> Literal[False]:
        return False

    @property
    def source_coverage_verified(self) -> Literal[False]:
        return False

    @property
    def numerical_execution_ready(self) -> Literal[False]:
        return False
