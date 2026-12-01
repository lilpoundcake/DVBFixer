"""FT1 audit of supplied points with exact separating-axis signs (contact v2)."""
from __future__ import annotations

from dataclasses import replace
from itertools import combinations

from .cycle_s1_shape import Point2, S1ShapeAudit, audit_face_geometry
from .cycle_topology_graph import Edge

IntegerPoint = tuple[int, int]


def _integer_points(points: tuple[Point2, ...]) -> tuple[IntegerPoint, ...]:
    # Binary64 denominators are powers of two: the largest is a common
    # denominator. Applying this same positive scale preserves every SAT sign.
    ratios = [(x.as_integer_ratio(), y.as_integer_ratio()) for x, y in points]
    denominator = max(d for point in ratios for _, d in point)
    return tuple((x * (denominator // dx), y * (denominator // dy))
                 for (x, dx), (y, dy) in ratios)


def _interiors_overlap(first: tuple[IntegerPoint, ...], second: tuple[IntegerPoint, ...]) -> bool:
    for polygon in (first, second):
        for i, (x, y) in enumerate(polygon):
            bx, by = polygon[(i + 1) % len(polygon)]
            nx, ny = y - by, bx - x
            left = [px * nx + py * ny for px, py in first]
            right = [px * nx + py * ny for px, py in second]
            if max(left) <= min(right) or max(right) <= min(left):
                return False
    return True


def audit_face_contact_v2(points: tuple[Point2, ...], faces: tuple[tuple[int, ...], ...], *,
                          scale: float, orientation: int = 1, edges: tuple[Edge, ...] | None = None,
                          exterior: tuple[int, ...] | None = None) -> S1ShapeAudit:
    """Audit supplied, point-indexed walks. No construction or solver admission."""
    if len(points) > 16 or len(faces) > 14:
        raise ValueError("ft1-contact-v2-size")
    inherited = audit_face_geometry(points, faces, scale=scale, orientation=orientation,
                                    edges=edges, exterior=exterior)
    if any(type(value) is not float for point in points for value in point):
        raise ValueError("ft1-contact-v2-binary64-required")
    if not inherited.full_face_halfspaces or len(faces) == 1:
        return inherited
    exact = _integer_points(points)
    polygons = [tuple(exact[i] for i in walk) for walk in faces]
    disjoint = not any(_interiors_overlap(a, b) for a, b in combinations(polygons, 2))
    return replace(inherited, disjoint_face_interiors=disjoint)
