"""Independent intrinsic measurements/readback. No constructor, solve or optimizer."""
from __future__ import annotations

import math
from itertools import combinations
from statistics import median

from .contracts import ConstraintKind, digest_record
from .cycle_s1_intrinsic_contract import (
    IntrinsicAudit,
    IntrinsicProblem,
    IntrinsicResult,
    IntrinsicSeed,
    _points,
)
from .cycle_s1_shape import Point2, audit_planar_embedding
from .measurement import _cross, _dot, _sub, _unit, angle_degrees, satisfied


def audit_intrinsic_points(problem: IntrinsicProblem, candidate: int, orientation: int,
                           points: tuple[Point2, ...], *, exact_contact: bool = False) -> IntrinsicAudit:
    _points(points)
    if len(points) != len(problem.block.nodes):
        return IntrinsicAudit(("incomplete-points",), (), None)
    embedding = problem.embeddings[candidate]
    outer = embedding.faces[embedding.outer_face]
    a, b = outer[:2]
    by_node = dict(zip(problem.block.nodes, points, strict=True))
    lengths = [m.target for m in problem.metrics if m.kind == "bond"]
    length, perimeter = float(median(lengths)), sum(lengths)
    gauge_target = next(m.target for m in problem.metrics if m.kind == "bond" and set(m.atoms) == {a,b})
    findings: set[str] = set()
    if by_node[a] != (0.,0.) or by_node[b][1] != 0. or by_node[b][0] <= 0:
        findings.add("intrinsic-gauge")
    if not gauge_target-.1 <= by_node[b][0] <= gauge_target+.1 or any(abs(v) > perimeter for p in points for v in p):
        findings.add("intrinsic-bounds")
    p3 = {i: (p[0],p[1],0.) for i,p in by_node.items()}
    residuals = []
    try:
        for m in problem.metrics:
            p = tuple(p3[i] for i in m.atoms)
            value = math.dist(p[0],p[1]) if m.kind == "bond" else angle_degrees(*p)
            tolerance = .1 if m.kind == "bond" else 12.
            if abs(value-m.target) > tolerance:
                findings.add("metric-violation")
            residuals.append((value-m.target)/tolerance)
        by_identity = dict(zip(problem.identities, (p3[i] for i in problem.block.nodes), strict=bool(problem.identities)))
        for q in problem.constraints:
            p = tuple(by_identity[a] for a in q.atoms)
            if not satisfied(q,p):
                findings.add("constraint-violation")
            assert q.upper is not None
            if q.kind == ConstraintKind.PLANARITY:
                normal = _unit(_cross(_sub(p[1],p[0]),_sub(p[2],p[0])))
                residuals.extend(_dot(_sub(v,p[0]),normal)/q.upper for v in p[3:])
            else:
                assert q.lower is not None
                value = angle_degrees(*p) if q.kind == ConstraintKind.ANGLE else math.dist(p[0],p[1])
                if q.kind == ConstraintKind.EXCLUSION:
                    residuals.append(max(0.,q.lower-value)/q.lower+max(0.,value-q.upper)/q.upper)
                else:
                    residuals.append((value-(q.lower+q.upper)/2)/((q.upper-q.lower)/2))
        neighbours: dict[int, set[int]] = {i: set() for i in problem.block.nodes}
        for first, second in problem.block.edges:
            neighbours[first].add(second)
            neighbours[second].add(first)
        for first, second in combinations(problem.block.nodes,2):
            if second in neighbours[first] or any(second in neighbours[j] for j in neighbours[first]):
                continue
            distance = math.dist(by_node[first],by_node[second])
            if distance < .7:
                findings.add("separation-violation")
            residuals.append(max(0.,.7-distance)/.7)
        shape = audit_planar_embedding(problem.block,embedding,points,scale=length,orientation=orientation,
                                       exact_contact=exact_contact)
        if not shape.passed:
            findings.add("shape-violation")
        objective = math.fsum(v*v for v in residuals)
        if not all(math.isfinite(v) for v in (*residuals,objective)):
            raise ValueError("nonfinite independent measurement")
    except (ValueError, OverflowError, ZeroDivisionError):
        return IntrinsicAudit(tuple(sorted(findings | {"unmeasurable-geometry"})),(),None)
    return IntrinsicAudit(tuple(sorted(findings)),tuple(residuals),objective)


def audit_intrinsic_seed(problem: IntrinsicProblem, candidate: int, orientation: int, seed: IntrinsicSeed) -> None:
    """Check saved scaffold equations and proper gauge, never re-solve or generate."""
    outer = problem.embeddings[candidate].faces[problem.embeddings[candidate].outer_face]
    inner = tuple(i for i in problem.block.nodes if i not in outer)
    if len(seed.boundary) > len(outer) or seed.points and len(seed.boundary) != len(outer):
        raise ValueError("s1-intrinsic-saved-boundary-coverage")
    length = float(median(m.target for m in problem.metrics if m.kind == "bond"))
    radius = length/(2*math.sin(math.pi/len(outer)))
    for j, point in enumerate(seed.boundary):
        angle = -orientation*2*math.pi*j/len(outer)
        if point != (radius*math.cos(angle),radius*math.sin(angle)):
            raise ValueError("s1-intrinsic-saved-polygon-equation")
    if not seed.points:
        # Failed direct solves are telemetry, not proved numerical infeasibility.
        if seed.interior and len(seed.interior) != len(inner):
            raise ValueError("s1-intrinsic-partial-interior-coverage")
        return
    if len(seed.points) != len(problem.block.nodes) or len(seed.interior) != len(inner) or seed.linear_residual is None:
        raise ValueError("s1-intrinsic-saved-scaffold-coverage")
    points = dict(zip(outer,seed.boundary,strict=True))
    points.update(zip(inner,seed.interior,strict=True))
    residual = 0.
    for i in inner:
        near = sorted(b if i == a else a for a,b in problem.block.edges if i in {a,b})
        for k in (0,1):
            value = abs(len(near)*points[i][k]-sum(points[j][k] for j in near))
            residual = max(residual,value)
    # Different summation order from BLAS is deliberate. Require both the saved
    # solver residual and independently measured equations inside the same limit.
    if residual > 1e-10 or seed.linear_residual > 1e-10:
        raise ValueError("s1-intrinsic-saved-Dirichlet-equations")
    a,b = (points[i] for i in outer[:2])
    norm = math.dist(a,b)
    ux,uy = (b[0]-a[0])/norm,(b[1]-a[1])/norm
    for node, measured in zip(problem.block.nodes,seed.points,strict=True):
        p = points[node]
        expected = ((p[0]-a[0])*ux+(p[1]-a[1])*uy,-(p[0]-a[0])*uy+(p[1]-a[1])*ux)
        if node == outer[0]:
            expected = (0.,0.)
        elif node == outer[1]:
            expected = (norm,0.)
        if max(abs(measured[k]-expected[k]) for k in (0,1)) > 1e-10:
            raise ValueError("s1-intrinsic-saved-proper-gauge-transport")


def audit_intrinsic_result(problem: IntrinsicProblem, result: IntrinsicResult) -> None:
    """Independent physical/shape/bounds/rounding audit; counters are telemetry only."""
    if type(result) is not IntrinsicResult or digest_record(result.problem) != digest_record(problem):
        raise ValueError("s1-intrinsic-result-input-binding")
    result.__post_init__()
    for branch in result.branches:
        e = problem.embeddings[branch.candidate]
        if not e.bounded_faces_edge_fused:
            if branch.status != "unsupported-face" or branch.seed is not None or branch.solver_calls or branch.raw:
                raise ValueError("s1-intrinsic-unsupported-face-was-executed")
            continue
        if branch.status == "unsupported-face":
            raise ValueError("s1-intrinsic-supported-label-hidden")
        if branch.solver_calls:
            if branch.seed is None or not branch.seed.points or branch.initial_audit is None:
                raise ValueError("s1-intrinsic-solver-without-scaffold")
            if set(branch.initial_audit.findings)-{"metric-violation","constraint-violation","separation-violation"}:
                raise ValueError("s1-intrinsic-solver-with-refused-scaffold")
        if branch.status in {"unsupported-face","unavailable","seed-refused"}:
            if branch.solver_calls or branch.raw or branch.objective_calls or branch.inequality_calls:
                raise ValueError("s1-intrinsic-refused-label-has-solver-evidence")
        if branch.status == "unavailable" and (branch.seed is not None or branch.external_audits):
            raise ValueError("s1-intrinsic-unavailable-label-has-seed")
        if branch.seed is not None:
            audit_intrinsic_seed(problem,branch.candidate,branch.orientation,branch.seed)
            if branch.seed.points:
                initial = audit_intrinsic_points(problem,branch.candidate,branch.orientation,branch.seed.points)
                if digest_record(initial) != digest_record(branch.initial_audit):
                    raise ValueError("s1-intrinsic-initial-audit-binding")
        if branch.raw:
            if branch.returned_x is None:
                raise ValueError("s1-intrinsic-return-without-variables")
            outer = e.faces[e.outer_face]
            order = tuple((i,k) for i in problem.block.nodes for k in (0,1)
                          if (i,k) not in {(outer[0],0),(outer[0],1),(outer[1],1)})
            saved = dict(zip(order,branch.returned_x,strict=True))
            for node,p in zip(problem.block.nodes,branch.raw,strict=True):
                if p != (saved.get((node,0),0.),saved.get((node,1),0.)):
                    raise ValueError("s1-intrinsic-returned-variable-transport")
            rounded = tuple(tuple(float(format(v,'.3f')) for v in p) for p in branch.raw)
            if rounded != branch.rounded:
                raise ValueError("s1-intrinsic-rounding-binding")
            raw = audit_intrinsic_points(problem,branch.candidate,branch.orientation,branch.raw)
            final = audit_intrinsic_points(problem,branch.candidate,branch.orientation,branch.rounded)
            if digest_record((raw,final)) != digest_record((branch.raw_audit,branch.rounded_audit)):
                raise ValueError("s1-intrinsic-independent-final-audit-binding")
        elif branch.raw_audit is not None or branch.rounded_audit is not None or branch.rounded:
            raise ValueError("s1-intrinsic-audits-without-coordinates")
        if branch.status == "coordinates-returned" and (not branch.raw or branch.solver_calls != 1 or branch.success is None):
            raise ValueError("s1-intrinsic-incomplete-return")
        # Arithmetic trace re-evaluation is separate from the independent physical
        # acceptance above. It calls no seed/solve/optimizer and is not a second
        # independent implementation of optimizer residuals.
        from .cycle_s1_intrinsic_geometry import numerical_vectors
        if branch.final_inequalities is not None:
            if branch.returned_x is None:
                raise ValueError("s1-intrinsic-inequalities-without-return")
            _, expected_hard = numerical_vectors(problem,branch.candidate,branch.orientation,branch.returned_x)
            if branch.final_inequalities != expected_hard:
                raise ValueError("s1-intrinsic-final-vector-binding")
        if branch.last_x is not None:
            residuals, hard = numerical_vectors(problem,branch.candidate,branch.orientation,branch.last_x)
            if branch.last_values != (residuals if branch.last_kind == "objective" else hard):
                raise ValueError("s1-intrinsic-last-finite-vector-binding")
