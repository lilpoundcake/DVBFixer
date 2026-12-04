"""Bounded search over representable PDB coordinates of one missing heavy atom."""
import heapq
import math
from itertools import combinations, product

import numpy as np
from scripts.chemical_reconstruction_geometry_comparison import (
    HEAVY_POLICY,
    audit,
    authority,
    topology,
)

from dvbfixer.chemical_reconstruction.measurement import angle_degrees
from dvbfixer.diagnose.geometry import VDW_RADII_ANGSTROM


def search_singleton(path, name, state, site, atom, fixed, *, budget=50000):
    """Only proven distance/angle exclusions prune boxes; leaves use the full audit."""
    target = (*site, atom)
    if target in fixed:
        raise ValueError("singleton must not have a fixed coordinate")
    _, elements, adjacency = topology(path)
    if fixed.keys() != elements.keys()-{target}:
        raise ValueError("singleton requires every other atom fixed")
    auth = authority(name, state, *site)
    graph = auth.state.graph
    ideal = {a.name: a.ideal_position for a in graph.atoms if a.element not in {"H", "D"}}
    neighbours = {n: set() for n in ideal}
    anchors, lengths = [], []
    for b in graph.bonds:
        if b.atom1 not in ideal or b.atom2 not in ideal:
            continue
        neighbours[b.atom1].add(b.atom2)
        neighbours[b.atom2].add(b.atom1)
        if atom in (b.atom1, b.atom2):
            partner = b.atom2 if atom == b.atom1 else b.atom1
            anchors.append(fixed[*site, partner])
            lengths.append(b.ideal_length)
    if not anchors:
        return None, dict(status="no-fixed-bond-anchor")
    centers = np.array(anchors)
    lengths = np.array(lengths)
    tol = HEAVY_POLICY.bond_tolerance_angstrom
    # Expand before rounding to include the inclusive bounds used by the audit.
    eps = 1e-8
    radii = (lengths+tol+eps)[:, None]
    lower = tuple(np.maximum(-999999, np.ceil(1000*np.max(centers-radii, axis=0))).astype(int).tolist())
    upper = tuple(np.minimum(9999999, np.floor(1000*np.min(centers+radii, axis=0))).astype(int).tolist())
    angle_terms = []
    for vertex, linked in neighbours.items():
        for a, b in combinations(sorted(linked), 2):
            names = (a, vertex, b)
            if atom in names:
                ideal_angle = angle_degrees(*(ideal[n] for n in names))
                angle_terms.append((names, ideal_angle))
    excluded = {target}
    for _ in range(3):
        excluded |= {b for a in excluded for b in adjacency[a]}
    nearby = sorted(k for k in fixed.keys()-excluded if math.dist(fixed[k], anchors[0]) <
                    lengths[0]+tol+VDW_RADII_ANGSTROM[elements[k]]+VDW_RADII_ANGSTROM[elements[target]])
    other_xyz = np.array([fixed[k] for k in nearby]).reshape(-1, 3)
    limits = np.array([VDW_RADII_ANGSTROM[elements[k]]+VDW_RADII_ANGSTROM[elements[target]]-.9 for k in nearby])

    def examine(lo, hi):
        mid = tuple((a+b)//2 for a, b in zip(lo, hi, strict=True))
        p = np.array(mid)/1000
        radius = math.sqrt(sum(max(m-a, b-m)**2 for m, a, b in zip(mid, lo, hi, strict=True)))/1000
        # A distance involving one mobile endpoint changes by at most radius.
        excess = float(np.max(np.abs(np.linalg.norm(centers-p, axis=1)-lengths)))-tol
        if nearby:
            excess = max(excess, float(np.max(limits-np.linalg.norm(other_xyz-p, axis=1))))
        if excess > radius+eps:
            return None
        penalty = max(0., excess)
        for names, ideal_angle in angle_terms:
            a, v, b = [p if n == atom else np.asarray(fixed[*site, n]) for n in names]
            va, vb = a-v, b-v
            la, lb = np.linalg.norm(va), np.linalg.norm(vb)
            if min(la, lb) < eps:
                continue
            angle = math.degrees(math.acos(float(np.clip(va@vb/(la*lb), -1., 1.))))
            # Each variable ray sweeps at most this cone. If its uncertainty
            # ball contains the ray origin we cannot exclude any direction.
            swing = 0.
            for variable, length in ((atom in names[:2], la), (atom in names[1:], lb)):
                if variable:
                    swing += 180. if length <= radius else math.degrees(math.asin(min(1., radius/length)))
            error = abs(angle-ideal_angle)-HEAVY_POLICY.angle_tolerance_degrees
            if error > swing+eps:
                return None
            penalty = max(penalty, error/100)
        return penalty, mid

    heap = []
    if all(a <= b for a, b in zip(lower, upper, strict=True)):
        heap.append((0, 0., lower, upper))
    boxes = 0
    checked = set()
    while heap and boxes < budget:
        depth, _, lo, hi = heapq.heappop(heap)
        boxes += 1
        result = examine(lo, hi)
        if result is None:
            continue
        penalty, mid = result
        if penalty <= eps and mid not in checked:
            checked.add(mid)
            pts = {atom: tuple(x/1000 for x in mid)}
            try:
                issues = audit(path, name, state, site, pts, fixed_context=fixed)
            except ValueError as exc:
                if "degenerate" not in str(exc):
                    raise
            else:
                if not issues:
                    return pts, dict(status="passed", boxes=boxes, audited=len(checked))
        if lo != hi:
            intervals = [[(a, m), (m+1, b)] if a < b else [(a, b)]
                         for a, m, b in zip(lo, mid, hi, strict=True)]
            for child in product(*intervals):
                left, right = zip(*child, strict=True)
                heapq.heappush(heap, (depth+1, penalty, left, right))
    return None, dict(status="budget-exhausted" if heap else "no-feasible-lattice-point",
                      boxes=boxes, audited=len(checked), pending=len(heap))
