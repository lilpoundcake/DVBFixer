"""Independent predicates on supplied 2-D points. Never creates or repairs a pose."""
from __future__ import annotations

import math
from dataclasses import dataclass
from itertools import combinations

from .contracts import _number
from .cycle_topology_graph import Edge, GraphBlock, PlaneEmbedding, graph_edges, verify_embedding

Point2 = tuple[float, float]


def _cross(a: Point2, b: Point2, c: Point2) -> float:
    return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])


def _on(a: Point2, b: Point2, p: Point2) -> bool:
    return _cross(a, b, p) == 0 and all(min(a[k], b[k]) <= p[k] <= max(a[k], b[k]) for k in (0, 1))


def _intersects(a: Point2, b: Point2, c: Point2, d: Point2) -> bool:
    x, y, u, v = _cross(a, b, c), _cross(a, b, d), _cross(c, d, a), _cross(c, d, b)
    return (x*y < 0 and u*v < 0 or _on(a, b, c) or _on(a, b, d) or _on(c, d, a) or _on(c, d, b))


def _point_segment_squared(p: Point2, a: Point2, b: Point2) -> float:
    delta = b[0]-a[0], b[1]-a[1]
    length = delta[0]**2+delta[1]**2
    if length == 0:
        return math.dist(p, a)**2
    t = max(0., min(1., sum((p[k]-a[k])*delta[k] for k in (0, 1))/length))
    return sum((p[k]-a[k]-t*delta[k])**2 for k in (0, 1))


def _segment_squared(a: Point2, b: Point2, c: Point2, d: Point2) -> float:
    if _intersects(a, b, c, d):
        return 0.
    return min(_point_segment_squared(p, x, y) for p, x, y in ((a, c, d), (b, c, d), (c, a, b), (d, a, b)))


def _interior_overlap(first: tuple[Point2, ...], second: tuple[Point2, ...]) -> bool:
    # Strict separating-axis test for convex polygon interiors. Boundary-only
    # contact (including a declared shared fused edge) has zero overlap on an axis.
    for polygon in (first, second):
        for i, a in enumerate(polygon):
            b = polygon[(i+1) % len(polygon)]
            normal = a[1]-b[1], b[0]-a[0]
            if normal == (0., 0.):
                return True
            x = [p[0]*normal[0]+p[1]*normal[1] for p in first]
            y = [p[0]*normal[0]+p[1]*normal[1] for p in second]
            if min(max(x), max(y)) <= max(min(x), min(y)):
                return False
    return True


@dataclass(frozen=True)
class S1ShapeAudit:
    full_face_halfspaces: bool
    all_successive_turns_positive: bool
    nonincident_crossing: bool
    vertex_coincidence: bool
    distinct_vertex_margin: bool
    nonincident_segment_margin: bool
    adjacent_edge_overlap: bool
    strict_face_containment: bool
    disjoint_face_interiors: bool
    exterior_orientation: bool

    @property
    def passed(self) -> bool:
        return (self.full_face_halfspaces and self.distinct_vertex_margin and self.nonincident_segment_margin
                and not self.nonincident_crossing and not self.vertex_coincidence and not self.adjacent_edge_overlap
                and self.disjoint_face_interiors and not self.strict_face_containment and self.exterior_orientation)


def audit_face_geometry(points: tuple[Point2, ...], faces: tuple[tuple[int, ...], ...], *,
                        scale: float, orientation: int = 1, edges: tuple[Edge, ...] | None = None,
                        exterior: tuple[int, ...] | None = None) -> S1ShapeAudit:
    """Bounded-face predicate INPUT adapter; disconnected literal controls allowed.

    This alone authenticates no topology, metric, source, rounded version or L-Ca.
    Source use must go through audit_planar_embedding with an authenticated proof.
    """
    if (type(points) is not tuple or not 3 <= len(points) <= 64
            or any(type(p) is not tuple or len(p) != 2 or any(not _number(v) or abs(v) > 1e5 for v in p) for p in points)
            or not _number(scale) or not .1 < scale <= 1e5
            or type(orientation) is not int or orientation not in {1, -1}
            or type(faces) is not tuple or not 1 <= len(faces) <= 129):
        raise ValueError("s1-bounded-finite-shape-input")
    for face in (*faces, *((exterior,) if exterior is not None else ())):
        if (type(face) is not tuple or not 3 <= len(face) <= len(points) or len(set(face)) != len(face)
                or any(type(i) is not int or not 0 <= i < len(points) for i in face)):
            raise ValueError("s1-simple-face-index-walk")
    face_edges = {(min(a, face[(i+1) % len(face)]), max(a, face[(i+1) % len(face)]))
                  for face in faces for i, a in enumerate(face)}
    if edges is None:
        edges = tuple(sorted(face_edges))
    graph_edges(len(points), edges)
    if not face_edges <= set(edges):
        raise ValueError("s1-face-edge-incidence")
    if (sum(len(f)*(len(f)-2) for f in faces)+len(points)*(len(points)-1)//2
            + sum(not set(a) & set(b) for a, b in combinations(edges, 2)) > 65536):
        raise ValueError("s1-shape-vector-budget")
    halfspaces = all(orientation*_cross(points[a], points[face[(i+1) % len(face)]], points[c])/scale**2 >= 1e-4
                     for face in faces for i, a in enumerate(face) for c in face
                     if c not in {a, face[(i+1) % len(face)]})
    turns = all(orientation*_cross(points[face[i-1]], points[a], points[face[(i+1) % len(face)]]) > 0
                for face in faces for i, a in enumerate(face))
    vertex_distances = [math.dist(a, b) for a, b in combinations(points, 2)]
    crossing = adjacent_overlap = False
    segment_margin = True
    for first, second in combinations(edges, 2):
        a, b = (points[i] for i in first)
        c, d = (points[i] for i in second)
        common = set(first) & set(second)
        if not common:
            crossing |= _intersects(a, b, c, d)
            segment_margin &= _segment_squared(a, b, c, d)/scale**2 >= 1e-12
        else:
            shared = next(iter(common))
            x = points[next(i for i in first if i != shared)]
            y = points[next(i for i in second if i != shared)]
            adjacent_overlap |= _on(points[shared], x, y) or _on(points[shared], y, x)
    containment = overlap = False
    for f, g in combinations(faces, 2):
        # Strict containment detects the no-crossing nested-face counterexample.
        for outer, inner in ((f, g), (g, f)):
            containment |= all(orientation*_cross(points[a], points[outer[(i+1) % len(outer)]], points[c]) > 0
                               for i, a in enumerate(outer) for c in inner)
        # SAT is valid only for convex faces. A nonconvex result has already failed
        # full halfspaces, so do not infer disjointness from that invalid premise.
        overlap |= _interior_overlap(tuple(points[i] for i in f), tuple(points[i] for i in g)) if halfspaces else True
    exterior_ok = True
    if exterior is not None:
        signed_double_area = math.fsum(points[a][0]*points[exterior[(i+1) % len(exterior)]][1]
            - points[a][1]*points[exterior[(i+1) % len(exterior)]][0] for i, a in enumerate(exterior))
        exterior_ok = orientation*signed_double_area < 0
    return S1ShapeAudit(halfspaces, turns, crossing, any(d == 0 for d in vertex_distances),
        all((d/scale)**2 >= 1e-12 for d in vertex_distances), segment_margin, adjacent_overlap,
        containment, not overlap, exterior_ok)


def audit_planar_embedding(block: GraphBlock, embedding: PlaneEmbedding, points: tuple[Point2, ...], *,
                           scale: float, orientation: int, exact_contact: bool = False) -> S1ShapeAudit:
    """Points arrive in exact block.nodes order; no constructor/fit/round/repair."""
    verify_embedding(block, embedding)
    if len(points) != len(block.nodes):
        raise ValueError("s1-shape-block-node-coverage")
    indices = {a: i for i, a in enumerate(block.nodes)}
    faces = tuple(tuple(indices[a] for a in face) for face in embedding.faces)
    audit = audit_face_geometry
    if exact_contact:
        from .cycle_ft1_contact_v2 import audit_face_contact_v2
        audit = audit_face_contact_v2
    return audit(points, tuple(f for i, f in enumerate(faces) if i != embedding.outer_face),
        scale=scale, orientation=orientation, edges=tuple((indices[a], indices[b]) for a, b in block.edges),
        exterior=faces[embedding.outer_face])
