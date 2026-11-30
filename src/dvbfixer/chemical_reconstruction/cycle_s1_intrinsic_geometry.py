"""Frozen intrinsic scaffold and optimizer vectors; not independent acceptance."""
from __future__ import annotations

import math
from itertools import combinations
from statistics import median

from .contracts import ConstraintKind, _number
from .cycle_s1_intrinsic_contract import IntrinsicNumericalError, IntrinsicProblem, IntrinsicSeed
from .cycle_s1_shape import Point2
from .measurement import _cross, _dot, _sub, _unit, angle_degrees


def scales(problem: IntrinsicProblem) -> tuple[float, float]:
    lengths = [m.target for m in problem.metrics if m.kind == "bond"]
    length, perimeter = float(median(lengths)), sum(lengths)
    if not math.isfinite(length) or not math.isfinite(perimeter):
        raise IntrinsicNumericalError("s1-intrinsic-nonfinite-scalar-domain")
    return length, perimeter


def variable_order(problem: IntrinsicProblem, candidate: int) -> tuple[tuple[int, int], ...]:
    outer = problem.embeddings[candidate].faces[problem.embeddings[candidate].outer_face]
    a, b = outer[:2]
    return tuple((i, k) for i in problem.block.nodes for k in (0, 1) if (i, k) not in {(a, 0), (a, 1), (b, 1)})


def variable_bounds(problem: IntrinsicProblem, candidate: int) -> tuple[tuple[float, float], ...]:
    e = problem.embeddings[candidate]
    a, b = e.faces[e.outer_face][:2]
    target = next(m.target for m in problem.metrics if m.kind == "bond" and set(m.atoms) == {a, b})
    _, perimeter = scales(problem)
    return tuple((target-.1, target+.1) if i == b and k == 0 else (-perimeter, perimeter)
                 for i, k in variable_order(problem, candidate))


def unpack(problem: IntrinsicProblem, candidate: int, x: tuple[float, ...]) -> tuple[Point2, ...]:
    order = variable_order(problem, candidate)
    if type(x) is not tuple or len(x) != len(order) or any(type(v) is not float or not _number(v) for v in x):
        raise IntrinsicNumericalError("s1-intrinsic-variable-shape-or-finiteness")
    values = dict(zip(order, x, strict=True))
    return tuple((values.get((i, 0), 0.), values.get((i, 1), 0.)) for i in problem.block.nodes)


def pack(problem: IntrinsicProblem, candidate: int, points: tuple[Point2, ...]) -> tuple[float, ...]:
    by_node = dict(zip(problem.block.nodes, points, strict=True))
    return tuple(by_node[i][k] for i, k in variable_order(problem, candidate))


class SeedFailure(IntrinsicNumericalError):
    def __init__(self, reason: str, seed: IntrinsicSeed) -> None:
        self.seed = seed
        super().__init__(reason)


class SeedAborted(RuntimeError):
    def __init__(self, reason: str, seed: IntrinsicSeed) -> None:
        self.seed = seed
        super().__init__(reason)


def make_intrinsic_seed(problem: IntrinsicProblem, candidate: int, orientation: int) -> IntrinsicSeed:
    import numpy as np

    e = problem.embeddings[candidate]
    if not e.bounded_faces_edge_fused or type(orientation) is not int or orientation not in {1, -1}:
        raise ValueError("s1-intrinsic-unsupported-seed-label")
    outer = e.faces[e.outer_face]
    inside = tuple(i for i in problem.block.nodes if i not in outer)
    boundary: tuple[Point2, ...] = ()
    interior: tuple[Point2, ...] = ()
    residual = None
    try:
        length, _ = scales(problem)
        radius = length/(2*math.sin(math.pi/len(outer)))
        boundary = tuple((radius*math.cos(-orientation*2*math.pi*j/len(outer)),
                          radius*math.sin(-orientation*2*math.pi*j/len(outer))) for j in range(len(outer)))
        points = dict(zip(outer, boundary, strict=True))
        adjacent = {a: {b if a == x else x for x, b in problem.block.edges if a in {x, b}} for a in problem.block.nodes}
        if inside:
            matrix = np.array([[float(len(adjacent[a])) if a == b else -float(b in adjacent[a]) for b in inside] for a in inside])
            rhs = np.array([[sum(points[b][k] for b in sorted(adjacent[a]) if b in points) for k in (0, 1)] for a in inside])
            solution = np.linalg.solve(matrix, rhs)
            if solution.shape != (len(inside), 2) or not np.isfinite(solution).all():
                raise IntrinsicNumericalError("s1-intrinsic-nonfinite-direct-solve")
            interior = tuple((float(p[0]), float(p[1])) for p in solution)
            residual = float(np.max(np.abs(matrix@solution-rhs)))
            if not math.isfinite(residual) or residual > 1e-10:
                raise IntrinsicNumericalError("s1-intrinsic-Dirichlet-residual")
            points.update(zip(inside, interior, strict=True))
        else:
            residual = 0.
        a, b = (points[i] for i in outer[:2])
        dx, dy = b[0]-a[0], b[1]-a[1]
        norm = math.hypot(dx, dy)
        if norm < 1e-12:
            raise IntrinsicNumericalError("s1-intrinsic-degenerate-scaffold-gauge")
        ux, uy = dx/norm, dy/norm
        gauged = {i: ((p[0]-a[0])*ux+(p[1]-a[1])*uy, -(p[0]-a[0])*uy+(p[1]-a[1])*ux) for i, p in points.items()}
        gauged[outer[0]], gauged[outer[1]] = (0., 0.), (norm, 0.)
        return IntrinsicSeed(boundary, interior, tuple(gauged[i] for i in problem.block.nodes), residual)
    except (IntrinsicNumericalError, np.linalg.LinAlgError, FloatingPointError, OverflowError) as exc:
        safe = residual if residual is not None and math.isfinite(residual) else None
        raise SeedFailure(type(exc).__name__+":"+str(exc), IntrinsicSeed(boundary, interior, (), safe)) from exc
    except (Exception, KeyboardInterrupt) as exc:
        raise SeedAborted(type(exc).__name__+":"+str(exc), IntrinsicSeed(boundary, interior, (), residual)) from exc


def nonbonded_pairs(problem: IntrinsicProblem) -> tuple[tuple[int, int], ...]:
    adjacent = {a: {b if a == x else x for x, b in problem.block.edges if a in {x, b}} for a in problem.block.nodes}
    return tuple((a, b) for a, b in combinations(problem.block.nodes, 2)
                 if b not in adjacent[a] and not adjacent[a] & adjacent[b])


def vector_counts(problem: IntrinsicProblem, candidate: int) -> tuple[int, int]:
    e = problem.embeddings[candidate]
    residuals = len(problem.metrics)+sum(len(q.atoms)-3 if q.kind == ConstraintKind.PLANARITY else 1 for q in problem.constraints)
    physical = 2*residuals+len(nonbonded_pairs(problem))
    residuals += len(nonbonded_pairs(problem))
    shape = sum(len(f)*(len(f)-2) for i, f in enumerate(e.faces) if i != e.outer_face)
    shape += len(problem.block.nodes)*(len(problem.block.nodes)-1)//2
    shape += sum(not set(a) & set(b) for a, b in combinations(problem.block.edges, 2))
    check_vector_sizes(residuals, physical+shape)
    return residuals, physical+shape


def check_vector_sizes(residuals: int, inequalities: int) -> None:
    if any(type(v) is not int or not 0 <= v <= 65536 for v in (residuals, inequalities)):
        raise IntrinsicNumericalError("s1-intrinsic-vector-budget")


def _segment_distance_squared(a: Point2, b: Point2, c: Point2, d: Point2) -> float:
    # Optimizer primitive deliberately separate from the independent shape owner.
    u, v, w = (b[0]-a[0], b[1]-a[1]), (d[0]-c[0], d[1]-c[1]), (c[0]-a[0], c[1]-a[1])
    denominator = u[0]*v[1]-u[1]*v[0]
    if denominator != 0:
        t = (w[0]*v[1]-w[1]*v[0])/denominator
        s = (w[0]*u[1]-w[1]*u[0])/denominator
        if 0 <= t <= 1 and 0 <= s <= 1:
            return 0.
    values = []
    for p, x, y in ((a,c,d),(b,c,d),(c,a,b),(d,a,b)):
        delta = y[0]-x[0], y[1]-x[1]
        length = delta[0]**2+delta[1]**2
        t = max(0., min(1., sum((p[k]-x[k])*delta[k] for k in (0,1))/length)) if length else 0.
        values.append(sum((p[k]-x[k]-t*delta[k])**2 for k in (0,1)))
    return min(values)


def numerical_vectors(problem: IntrinsicProblem, candidate: int, orientation: int,
                      x: tuple[float, ...]) -> tuple[tuple[float, ...], tuple[float, ...]]:
    counts = vector_counts(problem, candidate)
    pts = dict(zip(problem.block.nodes, unpack(problem, candidate, x), strict=True))
    points = {i: (p[0], p[1], 0.) for i, p in pts.items()}
    residuals: list[float] = []
    hard: list[float] = []
    try:
        for m in problem.metrics:
            p = tuple(points[i] for i in m.atoms)
            value = math.dist(p[0], p[1]) if m.kind == "bond" else angle_degrees(*p)
            tolerance = .1 if m.kind == "bond" else 12.
            r = (value-m.target)/tolerance
            residuals.append(r)
            hard.extend((1+r, 1-r))
        identities = dict(zip(problem.identities, problem.block.nodes, strict=bool(problem.identities)))
        for q in problem.constraints:
            p = tuple(points[identities[a]] for a in q.atoms)
            assert q.upper is not None
            if q.kind == ConstraintKind.PLANARITY:
                normal = _unit(_cross(_sub(p[1], p[0]), _sub(p[2], p[0])))
                for point in p[3:]:
                    r = _dot(_sub(point, p[0]), normal)/q.upper
                    residuals.append(r)
                    hard.extend((1-r, 1+r))
            else:
                assert q.lower is not None
                value = angle_degrees(*p) if q.kind == ConstraintKind.ANGLE else math.dist(p[0], p[1])
                if q.kind == ConstraintKind.EXCLUSION:
                    residuals.append(max(0., q.lower-value)/q.lower+max(0., value-q.upper)/q.upper)
                    hard.extend(((value-q.lower)/q.lower, (q.upper-value)/q.upper))
                else:
                    half = (q.upper-q.lower)/2
                    residuals.append((value-(q.lower+q.upper)/2)/half)
                    hard.extend(((value-q.lower)/half, (q.upper-value)/half))
        for a, b in nonbonded_pairs(problem):
            distance = math.dist(pts[a], pts[b])
            residuals.append(max(0., .7-distance)/.7)
            hard.append((distance-.7)/.7)
        length, _ = scales(problem)
        e = problem.embeddings[candidate]
        for i, face in enumerate(e.faces):
            if i != e.outer_face:
                for j, a in enumerate(face):
                    b = face[(j+1) % len(face)]
                    for c in sorted(face):
                        if c not in {a, b}:
                            cross = (pts[b][0]-pts[a][0])*(pts[c][1]-pts[a][1])-(pts[b][1]-pts[a][1])*(pts[c][0]-pts[a][0])
                            hard.append(orientation*cross/length**2-1e-4)
        hard.extend(sum((pts[a][k]-pts[b][k])**2 for k in (0,1))/length**2-1e-12
                    for a, b in combinations(problem.block.nodes, 2))
        hard.extend(_segment_distance_squared(pts[a],pts[b],pts[c],pts[d])/length**2-1e-12
                    for (a,b),(c,d) in combinations(problem.block.edges, 2) if not {a,b} & {c,d})
    except (ValueError, ZeroDivisionError, OverflowError) as exc:
        raise IntrinsicNumericalError("s1-intrinsic-degenerate-vector:"+str(exc)) from exc
    if (len(residuals), len(hard)) != counts or any(not math.isfinite(v) for v in (*residuals, *hard)):
        raise IntrinsicNumericalError("s1-intrinsic-vector-size-or-finiteness")
    return tuple(residuals), tuple(hard)
