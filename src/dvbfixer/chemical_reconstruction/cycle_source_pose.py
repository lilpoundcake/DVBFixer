"""Private S1 placement coordinates in the immutable observed anchor frame."""
from __future__ import annotations

import math
from statistics import median

import numpy as np

from .contracts import Observation, Unit
from .projection_geometry import observed_frame


def rotation_vector(w):
    x, y, z = w
    cross = np.array([[0., -z, y], [z, 0., -x], [-y, x, 0.]])
    theta = np.linalg.norm(w)
    if theta < 1e-8:
        t2 = theta**2
        a = 1 - t2/6 + t2**2/120 - t2**3/5040
        b = .5 - t2/24 + t2**2/720 - t2**3/40320
    else:
        a, b = math.sin(theta)/theta, (1-math.cos(theta))/theta**2
    return np.eye(3) + a*cross + b*(cross @ cross)


class SourcePose:
    """Numerical view built from one verified intrinsic branch; no prepared bytes."""

    def __init__(self, request, admission, branch, index):
        if type(index) is not int or not 0 <= index < 8:
            raise ValueError("source-placement-label")
        if not (branch.success and branch.raw_audit and branch.raw_audit.passed
                and branch.rounded_audit and branch.rounded_audit.passed):
            raise ValueError("source-placement-unqualified-intrinsic")
        self.context = context = admission.context
        intrinsic = admission.intrinsic
        self.ring = tuple(a.identity for a in intrinsic.atoms)
        self.flex = tuple(a for a in context.generated if a not in self.ring)
        order = self.ring+self.flex
        self.generated_rows = [order.index(a) for a in context.generated]
        self.elements = {a.identity: a.element for a in context.atoms}
        self.scale = median(m.target for m in intrinsic.metrics if m.kind == "bond")
        self.frame = np.array(observed_frame(request, context.anchors)).T
        fixed = {o.identity: o.angstrom for o in context.observations}
        self.origin = np.array(fixed[context.anchors[0]])
        xy = np.array(branch.raw)
        self.q = np.column_stack((xy-xy.mean(axis=0), np.zeros(len(xy))))
        angle = (index % 4)*math.pi/2
        sign = 1 if index < 4 else -1
        rx = rotation_vector([angle, 0., 0.])
        self.rotation = rx if sign == 1 else rx @ np.diag([-1., 1., -1.])
        translation = self.scale*np.array([2., sign*.5*math.cos(angle), sign*.5*math.sin(angle)])
        boundary = {a: (p-self.origin) @ self.frame for a, p in fixed.items()}
        boundary.update(zip(self.ring, self.q @ self.rotation.T + translation, strict=True))
        n = len(self.flex)
        matrix, rhs = np.zeros((n, n)), np.zeros((n, 3))
        offsets = np.zeros((n, 3))
        for i, atom in enumerate(self.flex):
            lengths = []
            for m in context.metrics:
                if m.kind != "bond" or atom not in m.atoms:
                    continue
                left, right = m.atoms
                other = right if atom == left else left
                weight = 1/m.target**2
                lengths.append(m.target)
                matrix[i, i] += weight
                if other in self.flex:
                    matrix[i, self.flex.index(other)] -= weight
                else:
                    rhs[i] += weight*boundary[other]
            theta = math.tau*(i+1)/(n+1)
            offsets[i] = sign*median(lengths)/2*(rx @ [math.cos(theta), math.sin(theta), (-1)**i/2])
        centres = np.linalg.solve(matrix, rhs) if n else rhs.copy()
        self.dirichlet = dict(matrix=matrix.tolist(), rhs=rhs.tolist(), centres=centres.tolist(),
                              offsets=offsets.tolist())
        if n and not np.max(np.abs(matrix @ centres-rhs)) <= 1e-10:
            raise ValueError("source-placement-dirichlet-residual")
        self.start = np.concatenate((translation, np.zeros(3), (centres+offsets).ravel()))
        if not np.all(np.abs(self.local(self.start)) <= 8):
            raise ValueError("source-placement-seed-domain")

    def local(self, x):
        rotation = self.rotation @ rotation_vector(x[3:6])
        return np.vstack((self.q @ rotation.T+x[:3], x[6:].reshape(-1, 3)))

    def additions(self, x):
        coords = self.local(x) @ self.frame.T + self.origin
        world = dict(zip((*self.ring, *self.flex), coords, strict=True))
        return tuple(Observation(a, self.elements[a], tuple(map(float, world[a])), Unit.ANGSTROM)
                     for a in self.context.generated)

    def vectors(self, evaluator, x):
        local = self.local(x)[self.generated_rows]
        return evaluator.evaluate(local @ self.frame.T+self.origin, local)
