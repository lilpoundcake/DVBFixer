"""Recompute source transport from scalar body, anchors and saved pose parameters."""
from __future__ import annotations

import math
from statistics import median

import numpy as np
from scipy.spatial.transform import Rotation

from .cycle_audit import measure_cycle_geometry, round_cycle_additions
from .cycle_s1_shape import audit_planar_embedding
from .projection_geometry import observed_frame


def transport_parameters(source, branch, index, x):
    intrinsic, context = source.admission.intrinsic, source.admission.context
    ring = [a.identity for a in intrinsic.atoms]
    flex = [a for a in context.generated if a not in ring]
    frame = np.array(observed_frame(source.problem.source, context.anchors)).T
    origin = next(o.angstrom for o in context.observations if o.identity == context.anchors[0])
    body = np.column_stack((branch.raw, np.zeros(len(ring))))
    body -= body.mean(axis=0)
    seed = Rotation.from_euler("x", 90*(index % 4), degrees=True).as_matrix()
    if index >= 4:
        seed = seed @ np.diag([-1., 1., -1.])
    rotation = frame @ seed @ Rotation.from_rotvec(x[3:6]).as_matrix()
    centre = origin+frame @ x[:3]
    expected = np.vstack((body @ rotation.T+centre, x[6:].reshape(-1, 3) @ frame.T+origin))
    return ring, flex, frame, origin, rotation, centre, expected


def audit_source_return(source, branch, index, x, raw, rounded):
    intrinsic, context = source.admission.intrinsic, source.admission.context
    ring, flex, frame, origin, rotation, centre, expected = transport_parameters(source, branch, index, x)
    scale = median(m.target for m in intrinsic.metrics if m.kind == "bond")
    findings = set()
    if (np.max(np.abs(rotation.T @ rotation-np.eye(3))) > 1e-10
            or abs(np.linalg.det(rotation)-1) > 1e-10):
        findings.add("improper-rotation")
    if rounded != round_cycle_additions(raw):
        findings.add("rounding")
    geometry = {}
    for phase, additions in (("raw", raw), ("rounded", rounded)):
        audit = measure_cycle_geometry(source.problem, source.prepared, source.metadata, additions, phase=phase)
        geometry[phase] = audit
        if not audit.passed or audit.eligible_pair_count != len(context.separation_pairs):
            findings.add(phase+"-geometry")
        positions = {o.identity: o.angstrom for o in additions}
        if set(positions) != set(context.generated):
            findings.add(phase+"-mask")
            continue
        world = np.array([positions[a] for a in ring+flex])
        if phase == "raw":
            matches = np.max(np.abs(world-expected)) <= 1e-10
        else:
            matches = np.array_equal(world, [[float(format(v, ".3f")) for v in p] for p in expected])
        if not matches:
            findings.add(phase+"-transport")
        if np.max(np.abs((world-origin) @ frame)) > 8:
            findings.add(phase+"-cube")
        plane = (world[:len(ring)]-centre) @ rotation
        xy = tuple((float(p[0]), float(p[1])) for p in plane)
        shape = audit_planar_embedding(intrinsic.block, intrinsic.embeddings[branch.candidate], xy,
                                       scale=scale, orientation=branch.orientation, exact_contact=True)
        if not shape.passed or np.max(np.abs(plane[:, 2])) > .05:
            findings.add(phase+"-ring-shape")
    if np.max(np.abs(x[3:6])) > math.pi or np.max(np.abs(np.r_[x[:3], x[6:]])) > 8:
        findings.add("parameter-bounds")
    return geometry, tuple(sorted(findings))
