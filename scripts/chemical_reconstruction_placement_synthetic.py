"""Frozen geometric ring/linker controls. No PDB input or chemical placement API."""
from __future__ import annotations

import argparse
import hashlib
import math
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation

from dvbfixer.chemical_reconstruction.cycle_ft1_contact_v2 import audit_face_contact_v2
from dvbfixer.chemical_reconstruction.cycle_ft1_evidence import OwnedRun
from dvbfixer.chemical_reconstruction.cycle_ft1_readback import read_ft1_unit
from dvbfixer.chemical_reconstruction.cycle_s1_intrinsic import intrinsic_environment
from dvbfixer.chemical_reconstruction.cycle_s1_intrinsic_contract import (
    IntrinsicMetric,
    geometric_intrinsic_problem,
)
from dvbfixer.chemical_reconstruction.cycle_solve_plan import record_bytes
from dvbfixer.chemical_reconstruction.cycle_topology_graph import GraphBlock
from dvbfixer.chemical_reconstruction.measurement import angle_degrees

INPUT = "cc8485ada5bd7cad72611e8cbea731d12cbbc71a484c5cffefe61992e65e4d36"
MANIFEST = "c7a99f7b144673b9a279031614bb2b61587da7ac0e2f1ad6207d995e5d69aa01"
RING = ((0, 1), (0, 5), (1, 2), (2, 3), (3, 4), (4, 5))
BONDS = (*RING, (0, 6), (6, 7), (6, 8))
NEIGHBOURS = [{b if a == i else a for a, b in BONDS if i in (a, b)} for i in range(11)]
ANGLES = tuple((a, i, b) for i in range(7) for a, b in combinations(sorted(NEIGHBOURS[i]), 2))
TARGETS = np.array([150. if t == (7, 6, 8) else 105. if t[1] == 6 else 120. for t in ANGLES])
PAIRS = tuple((a, b) for a, b in combinations(range(11), 2)
              if a < 7 and b not in NEIGHBOURS[a] and not NEIGHBOURS[a] & NEIGHBOURS[b])
B1, B2 = np.array(BONDS).T
A1, A2, A3 = np.array(ANGLES).T
P1, P2 = np.array(PAIRS).T
MOVING_METRICS = [i for i, t in enumerate((*BONDS, *ANGLES)) if max(t) >= 6]
MOVING_PAIRS = [i for i, t in enumerate(PAIRS) if max(t) >= 6]
BOUNDS = [(-8., 8.)]*3 + [(-math.pi, math.pi)]*3 + [(-8., 8.)]*3


def original_problem():
    block = GraphBlock(tuple(range(6)), RING)
    metrics = [IntrinsicMetric("bond", edge, 1.4) for edge in RING]
    metrics.extend(IntrinsicMetric("angle", t, 120.) for t in ANGLES if max(t) < 6)
    problem = geometric_intrinsic_problem(block, tuple(metrics))
    if hashlib.sha256(record_bytes(problem)).hexdigest() != INPUT:
        raise ValueError("synthetic intrinsic authority mismatch")
    return problem


def exp_rotation(w):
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


class Placement:
    def __init__(self, body, sign, k, case):
        fixed = ((3., -2., 1.), (3., .7, 1.), (3., -2., 5.),
                 (3., -.65, 1.) if case == "blocked" else (10., 5., 8.))
        self.fixed = np.array(fixed)
        self.fixed.setflags(write=False)
        self.origin = self.fixed[0]
        e1 = self.fixed[1] - self.origin
        e1 /= np.linalg.norm(e1)
        e3 = np.cross(e1, self.fixed[2] - self.origin)
        e3 /= np.linalg.norm(e3)
        self.frame = np.column_stack((e1, np.cross(e3, e1), e3))
        self.fixed_local = (self.fixed-self.origin) @ self.frame
        xy = np.array(body)
        self.q = np.column_stack((xy-xy.mean(axis=0), np.zeros(len(xy))))
        angle = k*math.pi/2
        rx = exp_rotation(np.array([angle, 0., 0.]))
        self.rotation = rx @ (np.eye(3) if sign == 1 else np.diag([-1., 1., -1.]))
        translation = np.array([2.8, sign*.7*math.cos(angle), sign*.7*math.sin(angle)])
        ring_zero = translation + self.rotation @ self.q[0]
        # The single free row has three equal-weight boundary neighbours: 0,A,B.
        weight = 1/1.4**2
        rhs = weight*(ring_zero + self.fixed_local[0] + self.fixed_local[1])
        linker = np.linalg.solve([[3*weight]], rhs.reshape(1, 3))[0]
        self.dirichlet_error = float(np.max(np.abs(3*weight*linker-rhs)))
        offset = sign*.7*(rx @ [math.cos(math.pi), math.sin(math.pi), .5])
        self.start = np.concatenate((translation, np.zeros(3), linker+offset))
        self.calls = {"objective": 0, "inequality": 0}

    def local(self, x):
        ring = self.q @ (self.rotation @ exp_rotation(x[3:6])).T + x[:3]
        return np.vstack((ring, x[6:9], self.fixed_local))

    def evaluate(self, x, kind):
        self.calls[kind] += 1
        if sum(self.calls.values()) > 100000:
            raise ArithmeticError("placement-callback-budget")
        points = self.local(x)
        bonds = np.linalg.norm(points[B1]-points[B2], axis=1)
        u, v = points[A1]-points[A2], points[A3]-points[A2]
        norms = np.linalg.norm(u, axis=1)*np.linalg.norm(v, axis=1)
        if np.any(norms == 0):
            raise ArithmeticError("undefined-angle")
        angles = np.degrees(np.arccos(np.clip(np.sum(u*v, axis=1)/norms, -1., 1.)))
        metrics = np.concatenate(((bonds-1.4)/.1, (angles-TARGETS)/12))
        gaps = np.linalg.norm(points[P1]-points[P2], axis=1)/.7-1
        if kind == "objective":
            return math.fsum(float(r)**2 for r in np.concatenate((metrics, np.minimum(gaps, 0))))
        active = metrics[MOVING_METRICS]
        cube = points[:7].ravel()
        return np.concatenate((np.column_stack((1+active, 1-active)).ravel(), gaps[MOVING_PAIRS],
                               np.column_stack((8+cube, 8-cube)).ravel()))

    def audit(self, x, world, rounded, orientation, face):
        # Reconstruct transport with an independent exponential-map implementation.
        rotation = self.frame @ self.rotation @ Rotation.from_rotvec(x[3:6]).as_matrix()
        centre = self.origin + self.frame @ x[:3]
        expected = np.vstack((self.q @ rotation.T + centre, self.origin+self.frame @ x[6:9]))
        findings = set()
        if (np.max(np.abs(rotation.T @ rotation-np.eye(3))) > 1e-10
                or abs(np.linalg.det(rotation)-1) > 1e-10):
            findings.add("rotation")
        if rounded:
            if not np.array_equal(world, round_world(expected)):
                findings.add("transport")
        elif np.max(np.abs(world-expected)) > 1e-10:
            findings.add("transport")
        if np.any(np.abs((world-self.origin) @ self.frame) > 8):
            findings.add("cube")
        points = np.vstack((world, self.fixed))
        for a, b in BONDS:
            if abs(math.dist(points[a], points[b])-1.4) > .1:
                findings.add("bond")
        for triple, target in zip(ANGLES, TARGETS, strict=True):
            if abs(angle_degrees(*(points[i] for i in triple))-target) > 12:
                findings.add("angle")
        separations = [math.dist(points[a], points[b]) for a, b in PAIRS]
        if min(separations) < .7:
            findings.add("separation")
        plane = (world[:6]-centre) @ rotation
        if np.max(np.abs(plane[:, 2])) > .05:
            findings.add("plane")
        xy = tuple((float(p[0]), float(p[1])) for p in plane)
        if not audit_face_contact_v2(xy, (face,), scale=1.4, orientation=orientation).passed:
            findings.add("ring-shape")
        return {"findings": sorted(findings), "minimum_separation": min(separations),
                "linker_to_opaque": math.dist(points[6], points[10])}


def round_world(world):
    return np.array([[float(format(v, ".3f")) for v in point] for point in world])


def run_label(model, orientation, face):
    start = model.start
    local = model.local(start)
    record = dict(start=start.tolist(), fixed=model.fixed.tolist(), start_world=(
        local[:7] @ model.frame.T + model.origin).tolist(), dirichlet_error=model.dirichlet_error,
        calls=model.calls, solver_calls=0, accepted=False)
    if (model.dirichlet_error > 1e-10 or np.any(np.abs(local[:7]) > 8)
            or any(not lo <= v <= hi for v, (lo, hi) in zip(start, BOUNDS, strict=True))):
        return dict(record, reason="seed-domain-or-dirichlet")
    for i, j in PAIRS:
        if j < 6 and math.dist(model.q[i], model.q[j]) < .7:
            return dict(record, reason="rigid-separation")
    record["solver_calls"] = 1
    try:
        res = minimize(lambda x: model.evaluate(x, "objective"), start, method="SLSQP",
                       jac="2-point", bounds=BOUNDS, constraints=({"type": "ineq",
                       "fun": lambda x: model.evaluate(x, "inequality")},),
                       options=dict(maxiter=600, ftol=1e-10, finite_diff_rel_step=1e-6, workers=1, disp=False))
    except ArithmeticError as exc:
        return dict(record, reason=str(exc))
    if not np.all(np.isfinite(res.x)):
        return dict(record, reason="nonfinite-solver-return", status=int(res.status))
    raw = model.local(res.x)[:7] @ model.frame.T + model.origin
    rounded = round_world(raw)
    audits = [model.audit(res.x, pts, phase, orientation, face) for pts, phase in ((raw, False), (rounded, True))]
    variables_ok = all(lo <= v <= hi for v, (lo, hi) in zip(res.x, BOUNDS, strict=True))
    return dict(record, reason="returned", x=res.x.tolist(), status=int(res.status), message=str(res.message),
                iterations=int(res.nit), raw=raw.tolist(), rounded=rounded.tolist(), raw_audit=audits[0],
                rounded_audit=audits[1], variable_bounds_passed=variables_ok,
                accepted=bool(res.success and variables_ok and not any(a["findings"] for a in audits)))


def run(directory, parent):
    problem = original_problem()
    if hashlib.sha256((parent/"manifest.json").read_bytes()).hexdigest() != MANIFEST:
        raise ValueError("wrong parent manifest")
    bodies = read_ft1_unit(problem, parent, exact_contact=True)
    if len(bodies) != 2 or not all(b.solver.intrinsic_passed for b in bodies):
        raise ValueError("expected both accepted synthetic regular-six orientations")
    runtime, unavailable = intrinsic_environment()
    if unavailable:
        raise RuntimeError(unavailable)
    output = OwnedRun(directory)
    output.write("input.json", dict(kind="synthetic-placement-v1", parent_manifest=MANIFEST, input=INPUT,
                 bonds=BONDS, angles=ANGLES, angle_targets=TARGETS.tolist(), separation_pairs=PAIRS, runtime=runtime))
    summary = []
    for case in ("clear", "blocked"):
        for body in bodies:
            solver = body.solver
            embedding = problem.embeddings[solver.candidate]
            face, = (f for i, f in enumerate(embedding.faces) if i != embedding.outer_face)
            for sign in (1, -1):
                for k in range(4):
                    model = Placement(solver.raw, sign, k, case)
                    result = run_label(model, solver.orientation, face)
                    label = dict(case=case, candidate=solver.candidate, orientation=solver.orientation, sign=sign, k=k)
                    filename = f"label-{len(summary):02d}.json"
                    output.write(filename, dict(label=label, result=result))
                    summary.append(dict(label, file=filename, accepted=result["accepted"]))
    output.write("summary.json", summary)
    output.write("manifest.json", dict(kind="synthetic-placement-v1", members=dict(output.members)))
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("parent", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    for row in run(args.output, args.parent):
        print(row)
