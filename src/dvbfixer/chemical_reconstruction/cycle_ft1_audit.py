"""Independent FT1 saved metadata/scalar/transport checks. Never chooses a radius."""
from __future__ import annotations

import math
from statistics import median
from typing import Literal

from .contracts import digest_record
from .cycle_ft1_contract import (
    FT1AuditRecords,
    FT1DualEdge,
    FT1Face,
    FT1FamilyPlan,
    FT1RadiusEvaluation,
    FT1RadiusTrace,
    FT1Transport,
    FT1Tree,
)
from .cycle_ft1_plan import authenticate_scalar_input
from .cycle_s1_intrinsic_contract import IntrinsicProblem
from .cycle_s1_shape import Point2, audit_face_geometry


def _refusal(tree: FT1Tree, status: str, reason: str, dual: tuple[FT1DualEdge, ...] = ()) -> None:
    if (tree.status, tree.reason, tree.dual, tree.root, tree.faces) != (status, reason, dual, None, ()):
        raise ValueError("ft1-saved-refusal-binding")


def _audit_tree(problem: IntrinsicProblem, tree: FT1Tree) -> None:
    e = problem.embeddings[tree.candidate]
    if not e.bounded_faces_edge_fused:
        _refusal(tree, "unsupported-face", "ft1-bounded-face-family")
        return
    walks = {i: f for i, f in enumerate(e.faces) if i != e.outer_face}
    if len(walks) > 14:
        _refusal(tree, "work-refused", "ft1-face-budget")
        return
    # Independent edge-to-face incidence, rather than producer's pairwise scan.
    incidence: dict[tuple[int, int], list[tuple[int, tuple[int, int]]]] = {}
    for i, walk in walks.items():
        for j, a in enumerate(walk):
            b = walk[(j+1) % len(walk)]
            incidence.setdefault((min(a, b), max(a, b)), []).append((i, (a, b)))
    dual_list = []
    for edge, owners in incidence.items():
        if len(owners) == 2:
            (i, first), (j, second) = owners
            if first != (second[1], second[0]):
                raise ValueError("ft1-saved-opposite-dart-proof")
            dual_list.append(FT1DualEdge((min(i, j), max(i, j)), edge))
        elif len(owners) != 1:
            raise ValueError("ft1-saved-edge-face-incidence")
    dual = tuple(sorted(dual_list, key=lambda x: (x.faces, x.edge)))
    root = min(walks, key=lambda i: walks[i])
    near = {i: {d.faces[1] if d.faces[0] == i else d.faces[0] for d in dual if i in d.faces} for i in walks}
    reached = {root}
    for _ in walks:
        reached |= {b for a in tuple(reached) for b in near[a]}
    if reached != set(walks) or len(dual) != len(walks)-1:
        _refusal(tree, "unsupported-dual", "ft1-dual-not-a-tree", dual)
        return
    # Unique paths in a tree. Sorting (depth,path) independently certifies the
    # producer's BFS-with-sorted-neighbours order, including sibling queue order.
    paths: dict[int, tuple[int, ...]] = {root: (root,)}
    for _ in walks:
        for a in sorted(tuple(paths)):
            for b in sorted(near[a]):
                if b not in paths:
                    paths[b] = (*paths[a], b)
    order = tuple(sorted(paths, key=lambda i: (len(paths[i]), paths[i][1:])))
    visited: set[int] = set()
    targets = {frozenset(m.atoms): float(m.target) for m in problem.metrics if m.kind == "bond"}
    expected_faces = []
    try:
        for i in order:
            walk = walks[i]
            parent = None if i == root else paths[i][-2]
            dart: tuple[int, ...] = ()
            if parent is not None:
                shared = next(d.edge for d in dual if set(d.faces) == {i, parent})
                if set(walk) & visited != set(shared):
                    _refusal(tree, "unsupported-alias", "ft1-child-prefix-alias", dual)
                    return
                dart = next((a, walk[(j+1) % len(walk)]) for j, a in enumerate(walk)
                            if {a, walk[(j+1) % len(walk)]} == set(shared))
            lengths = tuple(targets[frozenset((a, walk[(j+1) % len(walk)]))] for j, a in enumerate(walk))
            maximum = max(lengths)
            maximum_index = next(j for j, v in enumerate(lengths) if v == maximum)
            perimeter = math.fsum(lengths)
            others = math.fsum(v for j, v in enumerate(lengths) if j != maximum_index)
            if not math.isfinite(perimeter) or not math.isfinite(others):
                raise OverflowError
            expected_faces.append(FT1Face(i, walk, lengths, parent, dart, tuple(sorted(set(walk)-visited)),
                maximum_index, perimeter, maximum/2, perimeter, maximum < others))
            visited.update(walk)
    except OverflowError:
        _refusal(tree, "work-refused", "ft1-face-scalar-envelope-overflow", dual)
        return
    if visited != set(problem.block.nodes) or set(incidence) != set(problem.block.edges):
        raise ValueError("ft1-saved-complete-block-coverage")
    status = "tree-metadata-only" if all(f.target_polygon for f in expected_faces) else "target-polygon-refused"
    reason = "ft1-tree-scalars-only" if status == "tree-metadata-only" else "ft1-strict-target-polygon-not-tolerance-feasibility"
    if digest_record((tree.status, tree.reason, tree.dual, tree.root, tree.faces)) != digest_record(
            (status, reason, dual, root, tuple(expected_faces))):
        raise ValueError("ft1-saved-tree-order-alias-or-edge-scalar-binding")


def audit_ft1_plan(problem: IntrinsicProblem, plan: FT1FamilyPlan) -> None:
    authenticate_scalar_input(problem)
    if type(plan) is not FT1FamilyPlan:
        raise ValueError("ft1-typed-plan-required")
    plan.__post_init__()
    if (plan.scalar_input_digest != problem.digest or plan.scalar_origin_kind != problem.origin_kind
            or len(plan.trees) != len(problem.embeddings)):
        raise ValueError("ft1-original-scalar-input-binding")
    for tree in plan.trees:
        _audit_tree(problem, tree)


def audit_radius_evaluation(face: FT1Face, record: FT1RadiusEvaluation) -> None:
    """Evaluate ONLY at supplied R. Caller authenticates the face via its plan."""
    if type(face) is not FT1Face or type(record) is not FT1RadiusEvaluation or not face.target_polygon:
        raise ValueError("ft1-positive-target-face-and-provided-evaluation-required")
    arguments = tuple(length/(2*record.radius) for length in face.lengths)
    if any(not 0 < x <= 1 for x in arguments):
        raise ValueError("ft1-invalid-asin-argument-no-clipping")
    expected = tuple(2*math.asin(x) for x in arguments)
    if record.theta != expected or record.total != math.fsum(expected):
        raise ValueError("ft1-recorded-radius-equation")


def audit_radius_trace(face: FT1Face, trace: FT1RadiusTrace) -> Literal[
        "bracket-refused-no-points", "partial-scalar-record-only", "complete-scalar-record-only"]:
    if type(trace) is not FT1RadiusTrace or trace.face != face.index:
        raise ValueError("ft1-radius-trace-face-binding")
    trace.__post_init__()
    if trace.lower.radius != face.lower_radius_bound or trace.upper.radius != face.upper_radius_bound:
        raise ValueError("ft1-recorded-fixed-bracket")
    audit_radius_evaluation(face, trace.lower)
    audit_radius_evaluation(face, trace.upper)
    if not trace.lower.total > 2*math.pi or not trace.upper.total < 2*math.pi:
        if trace.midpoints:
            raise ValueError("ft1-bisection-records-after-refused-bracket")
        return "bracket-refused-no-points"
    # Only verify transitions in PROVIDED records. No missing midpoint is
    # generated, no root search or face construction is performed.
    lo, hi = trace.lower.radius, trace.upper.radius
    for record in trace.midpoints:
        if record.radius != lo+(hi-lo)/2:
            raise ValueError("ft1-recorded-midpoint-transition")
        audit_radius_evaluation(face, record)
        if record.total > 2*math.pi:
            lo = record.radius
        else:
            hi = record.radius
    if len(trace.midpoints) != 64:
        return "partial-scalar-record-only"
    last = trace.midpoints[-1]
    closing = 2*math.pi-math.fsum(last.theta[:-1])
    if (abs(last.total-2*math.pi) > 1e-12 or hi-lo > 1e-12*max(1., last.radius)
            or any(not 0 < x < math.pi for x in (*last.theta, closing))):
        raise ValueError("ft1-recorded-root-closure-or-minor-sweep")
    return "complete-scalar-record-only"


def audit_local_face_points(face: FT1Face, evaluation: FT1RadiusEvaluation, orientation: int,
                            points: tuple[Point2, ...]) -> None:
    """Check supplied circle equations, not proof of a full accepted root trace."""
    if type(orientation) is not int or orientation not in {1, -1} or len(points) != len(face.walk):
        raise ValueError("ft1-local-face-identity-or-orientation")
    audit_radius_evaluation(face, evaluation)
    from .cycle_ft1_contract import _point
    for i, point in enumerate(points):
        _point(point)
        angle = orientation*math.fsum(evaluation.theta[:i])
        # Component comparisons only; no alternate point array is materialized.
        if (abs(point[0]-evaluation.radius*math.cos(angle)) > 1e-10
                or abs(point[1]-evaluation.radius*math.sin(angle)) > 1e-10):
            raise ValueError("ft1-provided-local-circle-equation")


def audit_child_transport(problem: IntrinsicProblem, plan: FT1FamilyPlan, candidate: int,
                          orientation: int, record: FT1Transport) -> None:
    """Local transform/prefix/edge checks, NOT a global assembly or radius proof."""
    audit_ft1_plan(problem, plan)
    if type(candidate) is not int or not 0 <= candidate < len(plan.trees) or type(record) is not FT1Transport:
        raise ValueError("ft1-transport-candidate-or-record")
    if type(orientation) is not int or orientation not in {1, -1}:
        raise ValueError("ft1-transport-orientation")
    tree = plan.trees[candidate]
    if tree.status != "tree-metadata-only":
        raise ValueError("ft1-transport-on-refused-tree")
    record.__post_init__()
    face = next((f for f in tree.faces if f.index == record.face), None)
    if face is None or face.parent is None:
        raise ValueError("ft1-transport-needs-child-face")
    earlier = tree.faces[:tree.faces.index(face)]
    expected_prefix = {a for f in earlier for a in f.walk}
    prefix = {p.node: p.point for p in record.prefix}
    if set(prefix) != expected_prefix or len(record.local_points) != len(face.walk) or len(record.transformed_points) != len(face.walk):
        raise ValueError("ft1-transport-complete-prefix-or-node-count")
    local = dict(zip(face.walk, record.local_points, strict=True))
    result = dict(zip(face.walk, record.transformed_points, strict=True))
    u, v = face.shared_dart
    if result[u] != prefix[u] or result[v] != prefix[v]:
        raise ValueError("ft1-shared-generated-endpoint-overwritten")
    d = local[v][0]-local[u][0], local[v][1]-local[u][1]
    D = prefix[v][0]-prefix[u][0], prefix[v][1]-prefix[u][1]
    norm, target_norm = math.hypot(*d), math.hypot(*D)
    if norm < 1e-12 or target_norm < 1e-12:
        raise ValueError("ft1-degenerate-shared-edge")
    a, b, c, d_matrix = record.rotation
    if (abs(record.scale-1) > 1e-8 or abs(record.scale-target_norm/norm) > 1e-10
            or abs(a*d_matrix-b*c-1) > 1e-10
            or max(abs(a*a+c*c-1), abs(b*b+d_matrix*d_matrix-1), abs(a*b+c*d_matrix)) > 1e-10
            or max(abs((a*d[0]+b*d[1])/norm-D[0]/target_norm),
                   abs((c*d[0]+d_matrix*d[1])/norm-D[1]/target_norm)) > 1e-10):
        raise ValueError("ft1-positive-proper-similarity-equation")
    for node in face.new_nodes:
        x, y = local[node][0]-local[u][0], local[node][1]-local[u][1]
        if (abs(result[node][0]-prefix[u][0]-record.scale*(a*x+b*y)) > 1e-10
                or abs(result[node][1]-prefix[u][1]-record.scale*(c*x+d_matrix*y)) > 1e-10):
            raise ValueError("ft1-provided-child-transport-equation")
    for i, node in enumerate(face.walk):
        distance = math.dist(result[node], result[face.walk[(i+1) % len(face.walk)]])
        if abs(distance-face.lengths[i]) > 1e-8*max(1., face.lengths[i]):
            raise ValueError("ft1-provided-child-edge-quality")
    length = float(median(m.target for m in problem.metrics if m.kind == "bond"))
    parent = next(f for f in earlier if f.index == face.parent)
    for points in (record.transformed_points, tuple(prefix[n] for n in parent.walk)):
        shape = audit_face_geometry(points, (tuple(range(len(points))),), scale=length, orientation=orientation)
        if not shape.passed:
            raise ValueError("ft1-provided-parent-child-face-shape")
    # Opposite shared darts plus proper face orientation prove opposite sides;
    # explicitly verify every nonshared parent/child point for the supplied data.
    def side(p: Point2) -> float:
        return orientation*(D[0]*(p[1]-prefix[u][1])-D[1]*(p[0]-prefix[u][0]))
    if any(side(result[n]) <= 0 for n in face.new_nodes) or any(
            side(prefix[n]) >= 0 for n in parent.walk if n not in {u, v}):
        raise ValueError("ft1-provided-parent-child-not-opposite")


def audit_ft1_records(problem: IntrinsicProblem, plan: FT1FamilyPlan, records: FT1AuditRecords) -> tuple[str, ...]:
    audit_ft1_plan(problem, plan)
    if type(records) is not FT1AuditRecords or records.plan_digest != plan.digest or records.candidate >= len(plan.trees):
        raise ValueError("ft1-provided-records-plan-binding")
    records.__post_init__()
    tree = plan.trees[records.candidate]
    if tree.status != "tree-metadata-only":
        raise ValueError("ft1-provided-records-on-refused-tree")
    results: list[str] = []
    for trace in records.radii:
        face = next((f for f in tree.faces if f.index == trace.face), None)
        if face is None:
            raise ValueError("ft1-provided-radius-foreign-face")
        results.append(audit_radius_trace(face, trace))
    for transport in records.transports:
        audit_child_transport(problem, plan, records.candidate, records.orientation, transport)
        results.append("provided-transport-equations-only")
    return tuple(results)
