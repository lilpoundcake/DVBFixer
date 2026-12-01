"""FT1 metadata and PROVIDED audit records only; no initializer or root solver."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

from .contracts import _number, _sha, _tuple, digest_record
from .cycle_s1_shape import Point2
from .cycle_topology_graph import Edge

PROFILE_SHA256 = "3b9eb94f203b9e5fa7ed9ebcdb25ffb285a66c1ff868494bbb746124f8b5de67"
LEDGER_SHA256 = "d7049ce35d2dec3d132bf60c9bd1239855e464585f9cd38d9d0969d6f686b195"
TreeStatus = Literal["tree-metadata-only", "unsupported-face", "unsupported-dual", "unsupported-alias",
                     "target-polygon-refused", "work-refused"]


def _index(value: int, maximum: int = 64) -> None:
    if type(value) is not int or not 0 <= value < maximum:
        raise ValueError("ft1-exact-bounded-index")


def _real(value: float, *, positive: bool = False) -> None:
    if not _number(value) or positive and value <= 0:
        raise ValueError("ft1-finite-scalar-required")


def _point(value: Point2) -> None:
    if type(value) is not tuple or len(value) != 2 or any(type(v) is not float or not _number(v) for v in value):
        raise ValueError("ft1-provided-finite-float-point")


@dataclass(frozen=True)
class FT1DualEdge:
    faces: tuple[int, int]
    edge: Edge

    def __post_init__(self) -> None:
        for pair, maximum in ((self.faces, 129), (self.edge, 64)):
            if type(pair) is not tuple or len(pair) != 2:
                raise ValueError("ft1-dual-edge-pair")
            for i in pair:
                _index(i, maximum)
            if pair[0] >= pair[1]:
                raise ValueError("ft1-normalized-dual-edge")


@dataclass(frozen=True)
class FT1Face:
    index: int
    walk: tuple[int, ...]
    lengths: tuple[float, ...]
    parent: int | None
    shared_dart: tuple[int, ...]
    new_nodes: tuple[int, ...]
    maximum_edge_index: int
    perimeter: float
    lower_radius_bound: float
    upper_radius_bound: float
    target_polygon: bool

    def __post_init__(self) -> None:
        _index(self.index, 129)
        _tuple(self.walk, int, "FT1 facial walk", maximum=16)
        _tuple(self.lengths, float, "FT1 directed edge targets", maximum=16)
        _tuple(self.shared_dart, int, "FT1 shared dart", maximum=2)
        _tuple(self.new_nodes, int, "FT1 newly owned nodes", maximum=16)
        if (len(self.walk) < 3 or len(set(self.walk)) != len(self.walk) or len(self.lengths) != len(self.walk)
                or self.new_nodes != tuple(sorted(set(self.new_nodes))) or not set(self.new_nodes) <= set(self.walk)
                or type(self.target_polygon) is not bool):
            raise ValueError("ft1-face-coverage-shape")
        for i in (*self.walk, *self.new_nodes, *self.shared_dart):
            _index(i)
        _index(self.maximum_edge_index, len(self.walk))
        if self.parent is not None:
            _index(self.parent, 129)
        if (self.parent is None and self.shared_dart) or (self.parent is not None and len(self.shared_dart) != 2):
            raise ValueError("ft1-parent-shared-dart-binding")
        for value in (*self.lengths, self.perimeter, self.lower_radius_bound, self.upper_radius_bound):
            _real(value, positive=True)
        if any(v <= .1 for v in self.lengths):
            raise ValueError("ft1-positive-edge-targets")


@dataclass(frozen=True)
class FT1Tree:
    candidate: int
    status: TreeStatus
    reason: str
    dual: tuple[FT1DualEdge, ...]
    root: int | None
    faces: tuple[FT1Face, ...]

    def __post_init__(self) -> None:
        _index(self.candidate, 16)
        _tuple(self.dual, FT1DualEdge, "FT1 dual edges", maximum=128)
        _tuple(self.faces, FT1Face, "FT1 BFS faces", maximum=14)
        if (self.status not in {"tree-metadata-only", "unsupported-face", "unsupported-dual",
                               "unsupported-alias", "target-polygon-refused", "work-refused"}
                or type(self.reason) is not str or not self.reason or len(self.reason) > 4096):
            raise ValueError("ft1-tree-status-or-reason")
        if self.root is not None:
            _index(self.root, 129)
        if self.status in {"tree-metadata-only", "target-polygon-refused"}:
            if not self.faces or self.root != self.faces[0].index:
                raise ValueError("ft1-tree-root-order")
        elif self.root is not None or self.faces:
            raise ValueError("ft1-refusal-has-usable-tree")


@dataclass(frozen=True)
class FT1Label:
    candidate: int
    orientation: Literal[1, -1]
    status: TreeStatus

    def __post_init__(self) -> None:
        _index(self.candidate, 16)
        if (type(self.orientation) is not int or self.orientation not in {1, -1}
                or self.status not in {"tree-metadata-only", "unsupported-face", "unsupported-dual",
                                       "unsupported-alias", "target-polygon-refused", "work-refused"}):
            raise ValueError("ft1-exact-orientation-token")


@dataclass(frozen=True)
class FT1FamilyPlan:
    scalar_input_digest: str
    scalar_origin_kind: Literal["synthetic-geometric-scalars", "source-bound-scalars"]
    trees: tuple[FT1Tree, ...]
    labels: tuple[FT1Label, ...]
    profile_sha256: str = PROFILE_SHA256
    ledger_sha256: str = LEDGER_SHA256
    numeric_profile: Literal["cycle-s1-intrinsic-face-tree-v1"] = "cycle-s1-intrinsic-face-tree-v1"
    revision: Literal["ft1-family-contract-v1-no-starts"] = "ft1-family-contract-v1-no-starts"

    def __post_init__(self) -> None:
        _sha(self.scalar_input_digest)
        _tuple(self.trees, FT1Tree, "FT1 candidates", maximum=16)
        _tuple(self.labels, FT1Label, "FT1 orientation labels", maximum=32)
        if (self.profile_sha256 != PROFILE_SHA256 or self.ledger_sha256 != LEDGER_SHA256
                or self.numeric_profile != "cycle-s1-intrinsic-face-tree-v1"
                or self.revision != "ft1-family-contract-v1-no-starts"
                or self.scalar_origin_kind not in {"synthetic-geometric-scalars", "source-bound-scalars"}
                or not self.trees or tuple(t.candidate for t in self.trees) != tuple(range(len(self.trees)))
                or tuple((b.candidate, b.orientation, b.status) for b in self.labels)
                != tuple((t.candidate, s, t.status) for t in self.trees for s in (1, -1))):
            raise ValueError("ft1-profile-or-complete-label-binding")
        from .cycle_solve_plan import record_bytes
        from .research_decode import parse_research_json
        parse_research_json(record_bytes(self))

    @property
    def digest(self) -> str:
        return digest_record(self)

    @property
    def coordinates_produced(self) -> Literal[False]:
        return False

    @property
    def numerical_execution_ready(self) -> Literal[False]:
        return False

    @property
    def geometry_approved(self) -> Literal[False]:
        return False

    @property
    def H_parent_approved(self) -> Literal[False]:
        return False

    @property
    def production_enabled(self) -> Literal[False]:
        return False


@dataclass(frozen=True)
class FT1RadiusEvaluation:
    """A supplied scalar evaluation, never a request to choose a radius."""
    radius: float
    theta: tuple[float, ...]
    total: float

    def __post_init__(self) -> None:
        _real(self.radius, positive=True)
        _tuple(self.theta, float, "FT1 provided central angles", maximum=16)
        for v in (*self.theta, self.total):
            _real(v, positive=True)
        if len(self.theta) < 3:
            raise ValueError("ft1-radius-evaluation-arity")


@dataclass(frozen=True)
class FT1RadiusTrace:
    face: int
    lower: FT1RadiusEvaluation
    upper: FT1RadiusEvaluation
    midpoints: tuple[FT1RadiusEvaluation, ...]

    def __post_init__(self) -> None:
        _index(self.face, 129)
        if type(self.lower) is not FT1RadiusEvaluation or type(self.upper) is not FT1RadiusEvaluation:
            raise ValueError("ft1-typed-radius-endpoints")
        _tuple(self.midpoints, FT1RadiusEvaluation, "FT1 PROVIDED midpoint records", maximum=64)


@dataclass(frozen=True)
class FT1PlacedPoint:
    node: int
    point: Point2

    def __post_init__(self) -> None:
        _index(self.node)
        _point(self.point)


@dataclass(frozen=True)
class FT1Transport:
    """Provided local/transformed points, not a generated face or accepted body."""
    face: int
    prefix: tuple[FT1PlacedPoint, ...]
    local_points: tuple[Point2, ...]
    transformed_points: tuple[Point2, ...]
    rotation: tuple[float, float, float, float]
    scale: float

    def __post_init__(self) -> None:
        _index(self.face, 129)
        _tuple(self.prefix, FT1PlacedPoint, "FT1 supplied assembly prefix", maximum=16)
        for row in (self.local_points, self.transformed_points):
            _tuple(row, tuple, "FT1 supplied transport points", maximum=16)
            for point in row:
                _point(point)
        if type(self.rotation) is not tuple or len(self.rotation) != 4:
            raise ValueError("ft1-proper-rotation-matrix-shape")
        for v in self.rotation:
            _real(v)
        _real(self.scale, positive=True)
        if tuple(p.node for p in self.prefix) != tuple(sorted({p.node for p in self.prefix})):
            raise ValueError("ft1-exact-prefix-node-aliases")


@dataclass(frozen=True)
class FT1AuditRecords:
    """Partial PROVIDED check inputs. Successful checks never imply a full FT1 seed."""
    plan_digest: str
    candidate: int
    orientation: Literal[1, -1]
    radii: tuple[FT1RadiusTrace, ...] = ()
    transports: tuple[FT1Transport, ...] = ()
    revision: Literal["ft1-provided-audit-inputs-v1-not-a-seed"] = "ft1-provided-audit-inputs-v1-not-a-seed"

    def __post_init__(self) -> None:
        _sha(self.plan_digest)
        _index(self.candidate, 16)
        if (type(self.orientation) is not int or self.orientation not in {1, -1}
                or self.revision != "ft1-provided-audit-inputs-v1-not-a-seed"):
            raise ValueError("ft1-provided-records-kind-or-orientation")
        _tuple(self.radii, FT1RadiusTrace, "FT1 supplied radius traces", maximum=14)
        _tuple(self.transports, FT1Transport, "FT1 supplied transports", maximum=13)
        if len({r.face for r in self.radii}) != len(self.radii) or len({t.face for t in self.transports}) != len(self.transports):
            raise ValueError("ft1-duplicate-provided-face-records")

    @property
    def geometry_approved(self) -> Literal[False]:
        return False

    @property
    def numerical_execution_ready(self) -> Literal[False]:
        return False
