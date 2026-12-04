"""Private bounded alternative for a single generated sp3 H on fixed heavy atoms."""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import brentq

from .measurement import Point


def equal_angle_direction(vectors: tuple[Point, Point, Point], angles: tuple[float, float, float],
                          tolerance: float) -> Point | None:
    """Solve for a unit vector with the same signed angular error on all three bonds.

    With fixed unit heavy directions U, U @ h = cos(angles + delta). Accept
    only a bracketed unit-length solution inside the supplied angle tolerance.
    No root in this restricted family is not evidence of general infeasibility.
    """
    axes = np.array(vectors, dtype=float)
    targets = np.array(angles, dtype=float)
    if axes.shape != (3, 3) or targets.shape != (3,) or not np.isfinite(axes).all():
        raise ValueError("three finite bond vectors and angles required")
    if (not math.isfinite(tolerance) or tolerance <= 0 or not np.isfinite(targets).all()
            or np.any(targets <= tolerance) or np.any(targets >= 180 - tolerance)):
        raise ValueError("invalid bounded authority angles")
    lengths = np.linalg.norm(axes, axis=1)
    if np.any(lengths < 1e-12):
        return None
    axes /= lengths[:, None]
    if np.linalg.cond(axes) > 1e8:
        return None

    def direction(delta: float) -> np.ndarray:
        return np.linalg.solve(axes, np.cos(np.radians(targets + delta)))

    def residual(delta: float) -> float:
        h = direction(delta)
        return float(h @ h) - 1

    if residual(-tolerance) * residual(tolerance) > 0:
        return None
    h = direction(brentq(residual, -tolerance, tolerance, xtol=1e-12))
    return float(h[0]), float(h[1]), float(h[2])
