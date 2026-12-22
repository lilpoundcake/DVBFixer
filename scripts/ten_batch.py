"""Private ten-start variant: share chi prefixes only in the initial grid."""

from types import SimpleNamespace

import numpy as np

from scripts import ccd_fast, ten_combined, ten_kernel
from scripts.ccd_fast import _bind, light


def _poses(frame, phase):
    initial = frame | light.place(frame, "ARG")
    _, incidence = _bind(light.kinematics, place=lambda *_: initial)(frame)
    names = light.MOVING + ["CA", "CB"]
    start = np.array([initial[n] for n in names])
    groups = [row.nonzero()[0] for row in incidence]
    chain = [names.index(n) for n in light.AXIS]
    centers = [names.index(n) for n in light.PARENTS]
    cd, ne, cz = map(names.index, ("CD", "NE", "CZ"))
    angles = (-60, 60, 180)
    radians = np.deg2rad(np.array(angles)[:, None] - phase)

    def visit(parent, chi, axes):
        i = len(chi)
        c = parent[chain[i + 1]]
        axis = light.unit(c - parent[chain[i]])
        g = groups[i]
        relative = parent[g] - c
        for angle, delta in zip(angles, radians[:, i], strict=True):
            p = parent.copy()
            p[g] = c + light.Rotation.from_rotvec(axis * delta).apply(relative)
            path = (*chi, angle)
            if i < 3:
                yield from visit(p, path, (*axes, axis))
                continue

            # Preserve the axis checks and subtract/rotate/add roundoff at zero.
            h_axes = list(axes)
            for a, b in zip((cd, ne, ne), centers[3:], strict=True):
                h_axes.append(light.unit(ten_kernel._cross(p[a] - p[b], p[cz] - p[b])))
            for h, origin, direction in zip(groups[4:], p[centers], h_axes, strict=True):
                rot = light.Rotation.from_rotvec(direction * 0.0)
                p[h] = origin + rot.apply(p[h] - origin)
            yield path, p[: len(light.MOVING)]

    yield from visit(start, (), ())


def _score(cuts, fixed):
    n = len(cuts)
    points = np.empty((cuts.shape[1], 3))
    points[n:] = fixed
    distances = np.empty_like(cuts, order="C")
    zero = np.zeros(10)
    penalty = light.WEIGHT @ (zero * zero)

    def value(p):
        points[:n] = p
        light.cdist(p, points, out=distances)
        i, j = np.nonzero(distances < cuts)
        d = distances[i, j]
        if np.any(d < 1e-10):
            raise ValueError("coincident nonbonded pair")
        overlap = cuts[i, j] - d
        excess = np.maximum(0, overlap - 0.30)
        return float(overlap @ overlap + 8 * (excess @ excess) + penalty)

    return value


def _grid(frame, cuts, fixed, target):
    phase = ccd_fast.baseline.angles(frame | {"N": target["N"].position})
    score = _score(cuts, fixed)
    grid = []
    for i, (chi, p) in enumerate(_poses(frame, phase)):
        pose = dict(zip(light.NAMES, p[:6].round(3).tolist(), strict=True))
        grid.append((score(p), i, chi, pose))
    # ten_grid binds sorted locally to screen all rows before this slice.
    return sorted(grid)[:5]


_fast = SimpleNamespace(**vars(ten_combined.search.__globals__["fast"]))
_fast._grid = _grid
search = _bind(ten_combined.search, fast=_fast)
