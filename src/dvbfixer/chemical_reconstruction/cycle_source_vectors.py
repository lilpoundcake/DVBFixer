"""Full S1 scalar objective, dependent inequalities and checked constant rows."""
from __future__ import annotations

import math

import numpy as np

from .contracts import ConstraintKind, Unit
from .measurement import _cross, _dot, _sub, _unit, angle_degrees, ordered_stereo_volume


def placement_objective(residual):
    """Keep the original writer's binary64 exponentiation and summation order."""
    return math.fsum(float(r)**2 for r in residual)


def _constraint(q, p):
    if q.kind in {ConstraintKind.STEREO_FRAME, ConstraintKind.STEREO_LIGANDS}:
        gap = (q.orientation*ordered_stereo_volume(q.kind, p)-q.minimum_volume)/q.minimum_volume
        return [max(0., -gap)], [gap]
    if q.kind == ConstraintKind.PLANARITY:
        normal = _unit(_cross(_sub(p[1], p[0]), _sub(p[2], p[0])))
        scale = q.upper*(10. if q.unit == Unit.NANOMETER else 1.)
        residual = [_dot(_sub(v, p[0]), normal)/scale for v in p[3:]]
        return residual, [v for r in residual for v in (1-r, 1+r)]
    value = angle_degrees(*p) if q.kind == ConstraintKind.ANGLE else math.dist(*p)
    if q.unit == Unit.NANOMETER:
        value /= 10.
    if q.kind == ConstraintKind.EXCLUSION:
        lo, hi = (value-q.lower)/q.lower, (q.upper-value)/q.upper
        return [max(0., -lo)+max(0., -hi)], [lo, hi]
    half = (q.upper-q.lower)/2
    return [(value-(q.upper+q.lower)/2)/half], [(value-q.lower)/half, (q.upper-value)/half]


class SourceVectors:
    def __init__(self, context):
        self.context = c = context
        index = {atom: i for i, atom in enumerate(c.point_order)}
        self.points = np.zeros((len(index), 3))
        for obs in c.observations:
            self.points[index[obs.identity]] = obs.angstrom
        self.generated = [index[a] for a in c.generated]
        self.metrics = [tuple(index[a] for a in m.atoms) for m in c.metrics]
        self.constraints = [tuple(index[a] for a in q.atoms) for q in c.constraints]
        pairs = np.asarray(c.separation_pairs, dtype=int).reshape(-1, 2)
        self.left, self.right = pairs.T
        self.active = np.array([term.placement == "source-dependent" for term in c.coverage
                                for _ in range(term.inequality_count)], dtype=bool)

    def evaluate(self, world, cube):
        c = self.context
        points = self.points
        points[self.generated] = world
        residual, hard = [], []
        for m, atoms in zip(c.metrics, self.metrics, strict=True):
            p = tuple(points[i] for i in atoms)
            value = math.dist(*p) if m.kind == "bond" else angle_degrees(*p)
            residual.append((value-m.target)/m.tolerance)
            hard.extend(((value-(m.target-m.tolerance))/m.tolerance,
                         ((m.target+m.tolerance)-value)/m.tolerance))
        for q, atoms in zip(c.constraints, self.constraints, strict=True):
            r, h = _constraint(q, tuple(points[i] for i in atoms))
            residual.extend(r)
            hard.extend(h)
        gap = (np.linalg.norm(points[self.left]-points[self.right], axis=1)-.7)/.7
        residual = np.concatenate((residual, np.maximum(0., -gap)))
        hard = np.concatenate((hard, gap))
        cube = cube.ravel()
        active = np.concatenate((hard[self.active], np.column_stack((1+cube/8, 1-cube/8)).ravel()))
        if not (np.isfinite(residual).all() and np.isfinite(hard).all() and np.isfinite(active).all()):
            raise ValueError("source-placement-nonfinite-vector")
        return residual, active, hard[~self.active]
