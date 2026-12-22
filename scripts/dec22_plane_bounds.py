"""Lower bounds from fixed ARG atoms for the ordered five-point constraint."""

import numpy as np

ANCHORS = ("CZ", "NE", "NH1")
TESTED = ("NH2", "CD")


def bound(points, missing):
    """Best attainable residual ignoring bonds, angles and excluded volume.

    With one free anchor the plane can rotate about a line. Project the
    two fixed test points onto the plane perpendicular to that line. At a
    positive minimax optimum their absolute normal distances must tie:
    a single dominating absolute sinusoid cannot have a positive minimum.
    """
    fixed = [np.asarray(points[n], float) for n in ANCHORS if n not in missing]
    tests = [np.asarray(points[n], float) for n in TESTED if n not in missing]
    if len(fixed) + len(tests) < 4:
        return 0.0
    a, b, *tail = fixed
    axis = b - a
    if tail:
        normal = np.cross(axis, tail[0] - a)
        length = np.linalg.norm(normal)
        if length < 1.0e-10:
            raise ValueError("degenerate fixed plane")
        return max(abs((p - a) @ normal) / length for p in tests)
    if np.linalg.norm(axis) < 1.0e-10:
        raise ValueError("coincident anchors")
    u, v = (p - a for p in tests)
    # |n.u| = |n.v| gives the two bisectors. A vanishing denominator
    # means both projected points lie on one line, hence zero residual.
    denominator = max(np.linalg.norm(np.cross(axis, u + s * v)) for s in (-1, 1))
    return abs(np.cross(axis, u) @ v) / denominator if denominator else 0.0
